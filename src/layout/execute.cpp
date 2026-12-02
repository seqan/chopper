// ---------------------------------------------------------------------------------------------------
// Copyright (c) 2006-2023, Knut Reinert & Freie Universität Berlin
// Copyright (c) 2016-2023, Knut Reinert & MPI für molekulare Genetik
// This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
// shipped with this file and also available at: https://github.com/seqan/chopper/blob/main/LICENSE.md
// ---------------------------------------------------------------------------------------------------

#include <cinttypes>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#include <chopper/configuration.hpp>
#include <chopper/layout/determine_best_number_of_technical_bins.hpp>
#include <chopper/layout/execute.hpp>
#include <chopper/layout/fast_layout.hpp>
#include <chopper/layout/hibf_statistics.hpp>
#include <chopper/layout/output.hpp>
#include <chopper/layout/partition_user_bins.hpp>
#include <chopper/next_multiple_of_64.hpp>

#include <hibf/layout/compute_layout.hpp>
#include <hibf/misc/iota_vector.hpp>
#include <hibf/sketch/estimate_kmer_counts.hpp> // for estimate_kmer_counts
#include <hibf/sketch/hyperloglog.hpp>

namespace chopper::layout
{

int execute(chopper::configuration & config,
            std::vector<std::vector<std::string>> const & filenames,
            std::vector<seqan::hibf::sketch::hyperloglog> const & sketches,
            std::vector<seqan::hibf::sketch::minhashes> const & minHash_sketches)
{
    if (config.number_of_partitions == 0u)
        throw std::invalid_argument{"The number of partitions must be at least 1."};

    bool const partitioned = config.number_of_partitions >= 2u; // 1 == single HIBF, >= 2 == partitioned HIBF

    if (config.determine_best_tmax && config.fast_layout)
        throw std::invalid_argument{"determine_best_tmax is not supported with fast_layout."};

    if (partitioned && config.determine_best_tmax)
        throw std::invalid_argument{"The partitioned HIBF (number_of_partitions >= 2) is not supported with "
                                    "determine_best_tmax."};

    if (partitioned && config.fast_layout)
        throw std::invalid_argument{"The partitioned HIBF (number_of_partitions >= 2) is not supported with "
                                    "fast_layout."};

    config.hibf_config.validate_and_set_defaults();

    std::vector<size_t> cardinalities;
    seqan::hibf::sketch::estimate_kmer_counts(sketches, cardinalities);
    std::vector<std::vector<size_t>> partitions(config.number_of_partitions);
    std::vector<seqan::hibf::layout::layout> hibf_layouts(config.number_of_partitions);

    // Each partition is laid out with its own configuration, which is also written to the layout file.
    std::vector<chopper::configuration> partition_configs(partitioned ? config.number_of_partitions : 0u, config);
    for (auto & partition_config : partition_configs)
    {
        partition_config.dp_algorithm_timer = {};
        partition_config.union_estimation_timer = {};
        partition_config.rearrangement_timer = {};
    }

    if (partitioned)
        partition_user_bins(config, cardinalities, sketches, minHash_sketches, partitions);
    else
        partitions[0] = seqan::hibf::iota_vector(sketches.size());

    if (config.determine_best_tmax)
    {
        hibf_layouts[0] = determine_best_number_of_technical_bins(config, cardinalities, sketches);
    }
    else
    {
        // A single HIBF is laid out with `config`, such that all timers, including those of the fast layout, are
        // updated. The partitions are laid out in parallel. concurrent_timer::start() and stop() are not thread-safe,
        // so each partition uses a copy of `config` with its own timers, which are added to `config` afterwards.
#pragma omp parallel for schedule(dynamic) num_threads(config.hibf_config.threads)
        for (size_t i = 0; i < config.number_of_partitions; ++i)
        {
            chopper::configuration & layout_config = partitioned ? partition_configs[i] : config;

            // Unless the user set tmax, a partition uses next_multiple_of_64(ceil(sqrt(n))) for its n user bins.
            // A single HIBF uses config.hibf_config.tmax, which validate_and_set_defaults() set if it was 0.
            if (partitioned && !config.tmax_is_set)
            {
                layout_config.hibf_config.tmax =
                    chopper::next_multiple_of_64(static_cast<uint16_t>(std::ceil(std::sqrt(partitions[i].size()))));
            }

            layout_config.dp_algorithm_timer.start();
            if (config.fast_layout)
            {
                fast_layout(layout_config,
                            std::move(partitions[i]),
                            cardinalities,
                            sketches,
                            minHash_sketches,
                            hibf_layouts[i]);
            }
            else
            {
                hibf_layouts[i] = seqan::hibf::layout::compute_layout(layout_config.hibf_config,
                                                                      cardinalities,
                                                                      sketches,
                                                                      std::move(partitions[i]),
                                                                      layout_config.union_estimation_timer,
                                                                      layout_config.rearrangement_timer);
            }
            layout_config.dp_algorithm_timer.stop();
        }

        for (auto const & partition_config : partition_configs)
        {
            config.dp_algorithm_timer += partition_config.dp_algorithm_timer;
            config.union_estimation_timer += partition_config.union_estimation_timer;
            config.rearrangement_timer += partition_config.rearrangement_timer;
        }
    }

    for (size_t i = 0; i < config.number_of_partitions; ++i)
    {
        auto & layout = hibf_layouts[i];
        chopper::configuration & layout_config = partitioned ? partition_configs[i] : config;
        std::vector<size_t> mapping = seqan::hibf::iota_vector(layout.user_bins.size());

        if (partitioned)
        {
            // update global indicies to local ones within the partitionied lauyout
            for (size_t ubx{0}; ubx < layout.user_bins.size(); ++ubx)
            {
                mapping[ubx] = layout.user_bins[ubx].idx; // for current local store its global UB.idx
                layout.user_bins[ubx].idx = ubx;          // overwrite global index with local one
            }

            layout_config.hibf_config.number_of_user_bins = layout.user_bins.size();
        }

        layout.validate(layout_config.hibf_config);

        // With determine_best_tmax, statistics of every tmax have already been written to `<output_filename>.stats`
        if (!config.determine_best_tmax && config.output_verbose_statistics)
        {
            // The user bin indices of a partition's layout are local: `mapping[i]` is the global index of user bin `i`.
            std::vector<seqan::hibf::sketch::hyperloglog> partition_sketches{};
            std::vector<size_t> partition_cardinalities{};
            if (partitioned)
            {
                partition_sketches.reserve(mapping.size());
                partition_cardinalities.reserve(mapping.size());
                for (size_t const global_idx : mapping)
                {
                    partition_sketches.push_back(sketches[global_idx]);
                    partition_cardinalities.push_back(cardinalities[global_idx]);
                }
            }

            size_t dummy{};
            chopper::layout::hibf_statistics global_stats{layout_config,
                                                          partitioned ? partition_sketches : sketches,
                                                          partitioned ? partition_cardinalities : cardinalities};
            global_stats.hibf_layout = layout;
            global_stats.print_header_to(std::cout);
            global_stats.print_summary_to(dummy, std::cout);
        }

        std::ofstream fout{config.output_filename, std::ios_base::app};
        chopper::layout::write_user_bins_to(filenames, mapping, fout);
        layout_config.write_to(fout);
        layout.write_to(fout);
    }

    return 0;
}

} // namespace chopper::layout
