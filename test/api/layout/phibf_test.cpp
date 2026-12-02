// --------------------------------------------------------------------------------------------------
// Copyright (c) 2006-2023, Knut Reinert & Freie Universität Berlin
// Copyright (c) 2016-2023, Knut Reinert & MPI für molekulare Genetik
// This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
// shipped with this file and also available at: https://github.com/seqan/chopper/blob/main/LICENSE.md
// --------------------------------------------------------------------------------------------------

#include <gtest/gtest.h> // for Test, TestInfo, EXPECT_EQ, TEST

#include <algorithm> // for sort
#include <cstddef>   // for size_t
#include <cstdint>   // for uint64_t
#include <fstream>   // for ifstream
#include <numeric>   // for iota
#include <sstream>   // for ostringstream
#include <stdexcept> // for invalid_argument
#include <string>    // for string
#include <vector>    // for vector

#include <chopper/configuration.hpp>
#include <chopper/layout/execute.hpp>
#include <chopper/layout/hibf_statistics.hpp>
#include <chopper/layout/input.hpp>
#include <chopper/layout/partition_user_bins.hpp>

#include <hibf/sketch/compute_sketches.hpp>
#include <hibf/sketch/hyperloglog.hpp>
#include <hibf/sketch/minhashes.hpp>

#include "../api_test.hpp"

// Not declared in the header. Tested directly in phibf_regression_test.find_best_partition_intersection_underflow.
namespace chopper::layout
{
void find_best_partition(chopper::configuration const & config,
                         size_t const cardinality_per_part,
                         std::vector<size_t> const & cluster,
                         std::vector<size_t> const & cardinalities,
                         std::vector<seqan::hibf::sketch::hyperloglog> const & sketches,
                         std::vector<std::vector<size_t>> & positions,
                         std::vector<seqan::hibf::sketch::hyperloglog> & partition_sketches,
                         std::vector<size_t> & partition_cardinality);
} // namespace chopper::layout

namespace
{

// splitmix64 finaliser: turns consecutive integers into well-distributed hashes. HyperLogLog and the MinHash buckets
// (hash & 15, each needs 40 values) both assume uniformly distributed hashes, which plain consecutive integers are not.
uint64_t scramble(uint64_t x)
{
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// `number_of_user_bins` user bins in families of 5 that mostly overlap, with sketches and the configuration for
// partition_user_bins. dist: "uniform" (3'000 to 23'000 hashes), "equal" (5'000 hashes), or "skewed" (two user bins
// with 400'000 hashes, the rest 3'000 to 3'600).
struct phibf_data
{
    std::vector<size_t> kmer_counts{};
    chopper::configuration config{};
    std::vector<seqan::hibf::sketch::hyperloglog> sketches{};
    std::vector<seqan::hibf::sketch::minhashes> minHash_sketches{};
    std::vector<size_t> cardinalities{};

    phibf_data(chopper::partitioning_scheme const partitioning_approach,
               size_t const number_of_user_bins,
               size_t const number_of_partitions,
               std::string const & dist = "uniform")
    {
        for (size_t i = 0; i < number_of_user_bins; ++i)
        {
            if (dist == "equal")
                kmer_counts.push_back(5000);
            else if (dist == "skewed")
                kmer_counts.push_back((i < 2) ? 400'000 : 3000 + 100 * (i % 7));
            else
                kmer_counts.push_back(3000 + (scramble(i) % 20000));
        }

        config.number_of_partitions = number_of_partitions;
        config.partitioning_approach = partitioning_approach;
        config.hibf_config.number_of_user_bins = number_of_user_bins;
        config.hibf_config.tmax = 64;
        config.hibf_config.input_fn = [this](size_t const ub, seqan::hibf::insert_iterator it)
        {
            uint64_t const offset = static_cast<uint64_t>(ub / 5) << 32;
            for (uint64_t i = 0; i < kmer_counts[ub]; ++i)
                it = scramble(offset + i + (ub % 5) * 97);
        };
        config.hibf_config.validate_and_set_defaults();

        seqan::hibf::sketch::compute_sketches(config.hibf_config, sketches, minHash_sketches);

        for (auto const & sketch : sketches)
            cardinalities.push_back(sketch.estimate());
    }

    std::vector<std::vector<size_t>> partition() const
    {
        std::vector<std::vector<size_t>> partitions(config.number_of_partitions);
        chopper::layout::partition_user_bins(config, cardinalities, sketches, minHash_sketches, partitions);
        return partitions;
    }

    std::vector<seqan::hibf::layout::layout> layouts()
    {
        seqan3::test::tmp_directory tmp_dir{};
        config.output_filename = tmp_dir.path() / "dummy.layout";
        std::vector<std::vector<std::string>> filenames(kmer_counts.size(), {"ub.fa"});
        chopper::layout::execute(config, filenames, sketches, minHash_sketches);

        std::vector<seqan::hibf::layout::layout> layouts{};
        std::ifstream layout_stream{config.output_filename};
        while (layout_stream.good())
        {
            layouts.push_back(std::get<2>(chopper::layout::read_layout_file(layout_stream)));
        }
        return layouts;
    }
};

std::vector<chopper::partitioning_scheme> const phibf_approaches{chopper::partitioning_scheme::blocked,
                                                                 chopper::partitioning_scheme::sorted,
                                                                 chopper::partitioning_scheme::folded,
                                                                 chopper::partitioning_scheme::weighted_fold,
                                                                 chopper::partitioning_scheme::similarity,
                                                                 chopper::partitioning_scheme::lsh,
                                                                 chopper::partitioning_scheme::lsh_sim};

// Expects that every user bin in [0, number_of_user_bins) is assigned to exactly one partition.
bool each_user_bin_assigned_once(std::vector<std::vector<size_t>> const & partitions, size_t const number_of_user_bins)
{
    std::vector<size_t> assigned_user_bins{};
    for (auto const & partition : partitions)
        assigned_user_bins.insert(assigned_user_bins.end(), partition.begin(), partition.end());
    std::ranges::sort(assigned_user_bins);

    std::vector<size_t> expected_user_bins(number_of_user_bins);
    std::iota(expected_user_bins.begin(), expected_user_bins.end(), 0u);
    return assigned_user_bins == expected_user_bins;
}

// The number of technical bins of the top-level IBF of a layout.
size_t top_level_technical_bins(seqan::hibf::layout::layout const & layout)
{
    size_t result{};
    for (auto const & user_bin : layout.user_bins)
    {
        if (user_bin.previous_TB_indices.empty()) // single or split bin on the top level
            result = std::max(result, user_bin.storage_TB_id + user_bin.number_of_technical_bins);
        else // merged bin on the top level
            result = std::max(result, user_bin.previous_TB_indices[0] + 1);
    }
    return result;
}

} // namespace

TEST(phibf_partition_test, each_user_bin_is_assigned_to_exactly_one_partition)
{
    size_t const number_of_user_bins{240};
    size_t const number_of_partitions{4};

    for (chopper::partitioning_scheme const approach : phibf_approaches)
    {
        phibf_data data{approach, number_of_user_bins, number_of_partitions};
        auto partitions = data.partition();
        ASSERT_EQ(partitions.size(), number_of_partitions);
        EXPECT_TRUE(each_user_bin_assigned_once(partitions, number_of_user_bins));
    }
}

TEST(phibf_partition_test, deterministic)
{
    // The partitions do not change between runs. Formerly, the similarity approach shuffled the blocks of user bins
    // that seed the partitions with a std::random_device seed. 1000 user bins and 4 partitions give 16 blocks.
    size_t const number_of_user_bins{1000};
    size_t const number_of_partitions{4};

    for (chopper::partitioning_scheme const approach : phibf_approaches)
    {
        phibf_data const data{approach, number_of_user_bins, number_of_partitions};
        auto const first = data.partition();
        for (size_t run = 0; run < 4; ++run)
            EXPECT_EQ(data.partition(), first) << "approach " << approach << ", run " << run;
    }
}

TEST(phibf_partition_test, unknown_partitioning_approach)
{
    phibf_data data{chopper::partitioning_scheme::unknown, 16, 4};
    EXPECT_THROW(data.partition(), std::invalid_argument);
}

TEST(phibf_execute_test, writes_one_layout_per_partition)
{
    seqan3::test::tmp_directory tmp_dir{};
    std::filesystem::path const layout_file{tmp_dir.path() / "phibf.layout"};

    size_t const number_of_user_bins{240};
    size_t const number_of_partitions{3};
    phibf_data data{chopper::partitioning_scheme::lsh_sim, number_of_user_bins, number_of_partitions};
    data.config.output_filename = layout_file;

    std::vector<std::vector<std::string>> filenames{};
    for (size_t ub = 0; ub < number_of_user_bins; ++ub)
        filenames.push_back({"ub" + std::to_string(ub) + ".fa"});

    chopper::layout::execute(data.config, filenames, data.sketches, data.minHash_sketches);

    std::ifstream layout_stream{layout_file};

    size_t total_read_number_of_user_bins{0};
    size_t number_of_layouts{0};
    std::vector<std::vector<std::string>> total_read_filenames{};
    while (layout_stream.good())
    {
        auto [read_filenames, read_config, layout] = chopper::layout::read_layout_file(layout_stream);
        total_read_number_of_user_bins += layout.user_bins.size();
        ++number_of_layouts;
        total_read_filenames.insert(total_read_filenames.end(), read_filenames.begin(), read_filenames.end());

        EXPECT_EQ(read_config.partitioning_approach, chopper::partitioning_scheme::lsh_sim);
        EXPECT_EQ(read_config.number_of_partitions, number_of_partitions);
        EXPECT_EQ(read_config.hibf_config.number_of_user_bins, layout.user_bins.size());

        std::vector<std::vector<size_t>> user_bins_single_parition(1); // enables us to use each_user_bin_assigned_once
        for (auto const & user_bin : layout.user_bins)
            user_bins_single_parition.back().push_back(user_bin.idx);
        EXPECT_TRUE(each_user_bin_assigned_once(user_bins_single_parition, layout.user_bins.size()));
    }
    EXPECT_EQ(total_read_number_of_user_bins, number_of_user_bins);
    EXPECT_EQ(number_of_layouts, number_of_partitions);
    std::ranges::sort(total_read_filenames);
    std::ranges::sort(filenames);
    EXPECT_EQ(total_read_filenames, filenames);
}

TEST(phibf_invalid_input_test, determine_best_tmax_is_set)
{
    phibf_data data{chopper::partitioning_scheme::sorted, 240, 2};
    data.config.determine_best_tmax = true;
    EXPECT_THROW(data.layouts(), std::invalid_argument);
}

TEST(phibf_invalid_input_test, fast_layout_is_set)
{
    phibf_data data{chopper::partitioning_scheme::sorted, 240, 2};
    data.config.fast_layout = true;

    // Formerly, execute laid out each partition with fast_layout, which produced an invalid layout.
    try
    {
        data.layouts();
        FAIL() << "Expected std::invalid_argument";
    }
    catch (std::invalid_argument const & e)
    {
        EXPECT_EQ(std::string{e.what()},
                  "The partitioned HIBF (number_of_partitions >= 2) is not supported with fast_layout.");
    }
}

TEST(phibf_invalid_input_test, zero_partitions)
{
    phibf_data data{chopper::partitioning_scheme::sorted, 240, 1};
    data.config.number_of_partitions = 0;
    EXPECT_THROW(data.layouts(), std::invalid_argument);
}

TEST(phibf_invalid_input_test, fewer_user_bins_than_partitions)
{
    for (chopper::partitioning_scheme const approach : phibf_approaches)
    {
        phibf_data const data{approach, 1 /*UB*/, 2 /*partitions*/, "uniform"};
        EXPECT_THROW(data.partition(), std::invalid_argument) << "approach " << approach;
    }
}

TEST(phibf_regression_test, small_number_of_user_bins_per_part)
{
    // If for small number of user bins the block size could not be optimally chosen (runding errors)
    // The last partition ended up empty. This was fixed.
    phibf_data const data{chopper::partitioning_scheme::blocked, 100, 16, "uniform"};
    EXPECT_TRUE(each_user_bin_assigned_once(data.partition(), 100));
}

TEST(phibf_regression_test, few_user_bins_with_skewed_sizes)
{
    // If few user bins with skewed sizes are the input,
    // then cardinality_per_part is chosen too high and partitions at the end get no user bins.
    // This has beenf fixed.
    phibf_data const data{chopper::partitioning_scheme::sorted, 64, 8, "skewed"};
    EXPECT_TRUE(each_user_bin_assigned_once(data.partition(), 64));
}

TEST(phibf_regression_test, zero_cardinality_user_bins)
{
    using chopper::partitioning_scheme;

    for (chopper::partitioning_scheme const approach : phibf_approaches)
    {
        phibf_data data{approach, 5, 2, "equal"};
        data.cardinalities = {10, 10, 10, 10, 0};

        auto const partitions = data.partition();
        EXPECT_TRUE(each_user_bin_assigned_once(partitions, 5));
    }
}

TEST(phibf_regression_test, folded_with_dominating_user_bin)
{
    // One user bin holds most k-mers. The folded approach fills each partition up to half the cardinality per
    // partition (ceil(110'000 / 8) = 13'750 here), so the user bin fills partition 0 at once, and the remaining 100
    // user bins do not reach 13'750 in partition 1. Formerly, partitions 2 and 3 stayed empty, and
    // partition_user_bins threw.
    phibf_data data{chopper::partitioning_scheme::folded, 101, 4, "equal"};
    data.cardinalities.assign(101, 100);
    data.cardinalities[0] = 100'000;

    auto const partitions = data.partition();
    EXPECT_TRUE(each_user_bin_assigned_once(partitions, 101));
    for (auto const & partition : partitions)
        EXPECT_FALSE(partition.empty());
}

TEST(phibf_regression_test, fewer_clusters_than_partitions)
{
    using chopper::partitioning_scheme;

    for (chopper::partitioning_scheme const approach : {partitioning_scheme::lsh, partitioning_scheme::lsh_sim})
    {
        phibf_data const data{approach, 9, 8, "equal"};
        EXPECT_TRUE(each_user_bin_assigned_once(data.partition(), 9));
    }
}

TEST(phibf_regression_test, user_bin_does_not_fit)
{
    // Those inputs made the respective partitioning approach fail, because one user bin could not be assigned
    // To a partition within find_best_partition. For example single very large user bins or very skewed distributions.
    // find_best_partition now has a fallback approach.
    phibf_data const data_lsh{chopper::partitioning_scheme::lsh, 8, 5, "equal"};
    EXPECT_TRUE(each_user_bin_assigned_once(data_lsh.partition(), 8));

    phibf_data const data_lsh_sim{chopper::partitioning_scheme::lsh_sim, 257, 8, "skewed"};
    EXPECT_TRUE(each_user_bin_assigned_once(data_lsh_sim.partition(), 257));

    phibf_data const data_similarity{chopper::partitioning_scheme::similarity, 4, 3, "equal"};
    EXPECT_TRUE(each_user_bin_assigned_once(data_similarity.partition(), 4));
}

TEST(phibf_regression_test, weighted_fold_threshold)
{
    // About two user bins per partition: some partitions stay empty, which is reported.
    // Formerly, u_bins_per_part was rounded up, causing some partitions to use up to many user bins.
    // Now, it is rounded down and the following edge case passes:
    phibf_data const data3{chopper::partitioning_scheme::weighted_fold, 33, 16, "uniform"};
    EXPECT_TRUE(each_user_bin_assigned_once(data3.partition(), 33));
}

TEST(phibf_regression_test, weighted_fold_score_edge_case)
{
    // 8 user bins, 2 partitions: 125 k-mers and 4 user bins per partition.
    phibf_data data{chopper::partitioning_scheme::weighted_fold, 8, 2, "equal"};
    data.cardinalities = {100, 90, 10, 10, 10, 10, 10, 10};

    // Partition 0 takes the large user bins 100 and 90 (score |1 - 190/125| + |1 - 2/4| = 1.02).
    // Removing 90 and adding small user bins while the score improves: 110/2 (0.62), 120/3 (0.29), 130/4 (0.04);
    // a fourth one would be worse (140/5: 0.37). 0.04 < 1.02, so this is accepted.
    // Removing 100 as well cannot improve on that (at best 30/4: 0.76). The rest goes to partition 1.
    auto const partitions = data.partition();
    ASSERT_EQ(partitions.size(), 2u);

    auto partition_cardinalities = [&data](std::vector<size_t> const & partition)
    {
        std::vector<size_t> result;
        for (size_t const user_bin : partition)
            result.push_back(data.cardinalities[user_bin]);
        std::ranges::sort(result, std::ranges::greater{});
        return result;
    };

    EXPECT_EQ(partition_cardinalities(partitions[0]), (std::vector<size_t>{100, 10, 10, 10}));
    EXPECT_EQ(partition_cardinalities(partitions[1]), (std::vector<size_t>{90, 10, 10, 10}));
    EXPECT_TRUE(each_user_bin_assigned_once(partitions, 8));
}

TEST(phibf_execute_test, tmaxset_or_not_set)
{
    size_t const number_of_partitions{3};

    // tmax not set: about 80 user bins per partition, next_multiple_of_64(ceil(sqrt(80))) = 64.
    {
        phibf_data data{chopper::partitioning_scheme::sorted, 240, number_of_partitions};
        auto const layouts = data.layouts();
        ASSERT_EQ(layouts.size(), number_of_partitions);
        for (auto const & layout : layouts)
            EXPECT_EQ(top_level_technical_bins(layout), 64u);
    }

    // tmax set: every partition uses it.
    {
        phibf_data data{chopper::partitioning_scheme::sorted, 240, number_of_partitions};
        data.config.hibf_config.tmax = 128;
        data.config.tmax_is_set = true;
        auto const layouts = data.layouts();
        ASSERT_EQ(layouts.size(), number_of_partitions);
        for (auto const & layout : layouts)
            EXPECT_EQ(top_level_technical_bins(layout), 128u);
    }
}

TEST(phibf_execute_test, configuration_of_each_partition)
{
    // Each partition's configuration describes how that partition was laid out. Formerly, it contained the tmax of
    // the input configuration (here, 128) instead of the tmax of the partition (64), and execute left the input
    // configuration with the number of user bins of the last partition.
    size_t const number_of_user_bins{240};
    size_t const number_of_partitions{3};
    phibf_data data{chopper::partitioning_scheme::sorted, number_of_user_bins, number_of_partitions};
    data.config.hibf_config.tmax = 128;

    seqan3::test::tmp_directory tmp_dir{};
    data.config.output_filename = tmp_dir.path() / "phibf.layout";
    std::vector<std::vector<std::string>> filenames(number_of_user_bins, {"ub.fa"});
    chopper::layout::execute(data.config, filenames, data.sketches, data.minHash_sketches);

    EXPECT_EQ(data.config.hibf_config.number_of_user_bins, number_of_user_bins);
    EXPECT_EQ(data.config.hibf_config.tmax, 128u);

    std::ifstream layout_stream{data.config.output_filename};
    size_t number_of_layouts{0};
    while (layout_stream.good())
    {
        auto [read_filenames, read_config, layout] = chopper::layout::read_layout_file(layout_stream);
        ++number_of_layouts;
        EXPECT_EQ(read_config.hibf_config.number_of_user_bins, layout.user_bins.size());
        EXPECT_EQ(top_level_technical_bins(layout), 64u);
        EXPECT_EQ(read_config.hibf_config.tmax, 64u);
    }
    EXPECT_EQ(number_of_layouts, number_of_partitions);
}

TEST(phibf_execute_test, verbose_statistics)
{
    // The statistics of a partition are computed from the sketches of its user bins. Formerly, the partition-local user
    // bin indices of the layout were used for the sketches of all user bins, i.e., partition 0 of the sorted
    // approach, which holds the largest user bins, was reported with the sketches of the user bins 0, 1, 2, ....
    size_t const number_of_user_bins{240};
    size_t const number_of_partitions{3};
    phibf_data data{chopper::partitioning_scheme::sorted, number_of_user_bins, number_of_partitions};
    data.config.output_verbose_statistics = true;

    seqan3::test::tmp_directory tmp_dir{};
    data.config.output_filename = tmp_dir.path() / "phibf.layout";
    std::vector<std::vector<std::string>> filenames{};
    for (size_t ub = 0; ub < number_of_user_bins; ++ub)
        filenames.push_back({std::to_string(ub)});

    testing::internal::CaptureStdout();
    chopper::layout::execute(data.config, filenames, data.sketches, data.minHash_sketches);
    std::string const statistics = testing::internal::GetCapturedStdout();

    // Expected: The statistics of each written layout, computed from the sketches of its user bins.
    std::ostringstream expected_statistics{};
    std::ifstream layout_stream{data.config.output_filename};
    while (layout_stream.good())
    {
        auto [read_filenames, read_config, layout] = chopper::layout::read_layout_file(layout_stream);
        read_config.output_verbose_statistics = true;

        std::vector<seqan::hibf::sketch::hyperloglog> sketches{};
        std::vector<size_t> cardinalities{};
        for (auto const & user_bin_filenames : read_filenames)
        {
            size_t const global_user_bin = std::stoul(user_bin_filenames[0]);
            sketches.push_back(data.sketches[global_user_bin]);
            cardinalities.push_back(data.cardinalities[global_user_bin]);
        }

        size_t dummy{};
        chopper::layout::hibf_statistics stats{read_config, sketches, cardinalities};
        stats.hibf_layout = layout;
        stats.print_header_to(expected_statistics);
        stats.print_summary_to(dummy, expected_statistics);
    }

    EXPECT_EQ(statistics, expected_statistics.str());
}

TEST(phibf_execute_test, single_hibf_uses_tmax)
{
    // A single HIBF (number_of_partitions == 1) is laid out with config.hibf_config.tmax, also via the API, where
    // config.tmax_is_set is not set. Formerly, tmax was replaced by next_multiple_of_64(ceil(sqrt(240))) = 64.
    phibf_data data{chopper::partitioning_scheme::sorted, 240, 1};
    data.config.hibf_config.tmax = 128;
    auto const layouts = data.layouts();
    ASSERT_EQ(layouts.size(), 1u);
    EXPECT_EQ(top_level_technical_bins(layouts[0]), 128u);
}

namespace
{

// A HyperLogLog sketch of the hashes scramble(offset), ..., scramble(offset + count - 1).
seqan::hibf::sketch::hyperloglog make_sketch(uint64_t const offset, size_t const count, uint8_t const sketch_bits)
{
    seqan::hibf::sketch::hyperloglog sketch{sketch_bits};
    for (uint64_t i = 0; i < count; ++i)
        sketch.add(scramble(offset + i));
    return sketch;
}

} // namespace

TEST(phibf_regression_test, seeding_spills_past_last_partition)
{
    // lsh and lsh_sim initialise the partitions with the first clusters, which post_process_partition_clusters orders by
    // their number of user bins, not by cardinality. A cluster that exceeds the target cardinality per partition spills
    // over into the next partition. Former bug: `++p` was only guarded by an assertion, so a heavy cluster in the last
    // seeded position moved p past the last partition (assertion in Debug, out-of-bounds write in Release).
    // Now, user bins that would spill past the last partition are assigned by find_best_partition after seeding.
    // Note: phibf_data cannot trigger this (no lsh/lsh_sim input with up to 128 user bins and 16 partitions does).

    // User bins 0-3 (cardinality 1) and 4-6 (cardinality 60) have identical MinHash tables within each group and form
    // the clusters {0, 1, 2, 3} and {4, 5, 6}. The first has more user bins and seeds partition 0, the second seeds
    // partition 1. The target cardinality per partition is ceil(184 / 2) = 92, which {4, 5, 6} exceeds after two of
    // its user bins, so the third one cannot spill over into the next partition.
    size_t const number_of_user_bins{7};
    std::vector<size_t> const cardinalities{1, 1, 1, 1, 60, 60, 60};

    chopper::configuration config{};
    config.number_of_partitions = 2;
    config.hibf_config.number_of_user_bins = number_of_user_bins;
    config.hibf_config.tmax = 64;

    auto minhashes_of_group = [](uint64_t const group)
    {
        using seqan::hibf::sketch::minhashes;
        minhashes result{};
        result.table.resize(minhashes::num_sketches);
        uint64_t value{group << 32};
        for (auto & sketch : result.table)
        {
            sketch.hashes.resize(minhashes::sketch_size);
            for (auto & hash : sketch.hashes)
                hash = scramble(value++);
        }
        EXPECT_TRUE(result.is_valid());
        return result;
    };

    std::vector<seqan::hibf::sketch::hyperloglog> sketches{};
    std::vector<seqan::hibf::sketch::minhashes> minHash_sketches{};
    for (size_t ub = 0; ub < number_of_user_bins; ++ub)
    {
        sketches.push_back(make_sketch(uint64_t{ub} << 32, cardinalities[ub], config.hibf_config.sketch_bits));
        minHash_sketches.push_back(minhashes_of_group(ub < 4 ? 1 : 2));
    }

    using chopper::partitioning_scheme;

    for (chopper::partitioning_scheme const approach : {partitioning_scheme::lsh, partitioning_scheme::lsh_sim})
    {
        config.partitioning_approach = approach;

        std::vector<std::vector<size_t>> partitions(config.number_of_partitions);
        chopper::layout::partition_user_bins(config, cardinalities, sketches, minHash_sketches, partitions);
        EXPECT_TRUE(each_user_bin_assigned_once(partitions, number_of_user_bins)) << "approach " << approach;
    }
}

TEST(phibf_regression_test, find_best_partition_intersection_underflow)
{
    // find_best_partition estimated the intersection of a cluster and a partition as
    // est(cluster) - (est(union) - est(partition)) in size_t. For disjoint sets, HyperLogLog noise makes the difference
    // larger than est(cluster) about half of the time. The subtraction then wrapped around, and the partition got a huge
    // similarity, so user bins went to a partition they share nothing with.

    chopper::configuration config{};
    config.number_of_partitions = 2;
    uint8_t const sketch_bits{config.hibf_config.sketch_bits};

    // Partition 0 holds 200'000 k-mers that no user bin shares. Partition 1 holds 100'000 k-mers, and each user bin is
    // a disjoint subset of 1'000 of them. Each user bin must go to partition 1: there, the union is the partition
    // itself, so the similarity is est(user bin) / est(partition 1). Partition 0 can score at most
    // est(user bin) / est(partition 0), which is smaller.
    uint64_t const offset_1{uint64_t{1} << 40};
    seqan::hibf::sketch::hyperloglog const partition_0 = make_sketch(0, 200'000, sketch_bits);
    seqan::hibf::sketch::hyperloglog const partition_1 = make_sketch(offset_1, 100'000, sketch_bits);

    size_t const number_of_user_bins{50};
    std::vector<seqan::hibf::sketch::hyperloglog> sketches{};
    std::vector<size_t> cardinalities{};
    for (size_t ub = 0; ub < number_of_user_bins; ++ub)
    {
        sketches.push_back(make_sketch(offset_1 + ub * 1'000, 1'000, sketch_bits));
        cardinalities.push_back(sketches.back().estimate());
    }

    size_t wrong_partition{0};
    for (size_t ub = 0; ub < number_of_user_bins; ++ub)
    {
        std::vector<std::vector<size_t>> partitions(config.number_of_partitions);
        std::vector<seqan::hibf::sketch::hyperloglog> partition_sketches{partition_0, partition_1};
        std::vector<size_t> partition_cardinality{0, 0}; // Both partitions have room for the user bin.

        chopper::layout::find_best_partition(config,
                                             /*cardinality_per_part*/ 1'000'000,
                                             {ub},
                                             cardinalities,
                                             sketches,
                                             partitions,
                                             partition_sketches,
                                             partition_cardinality);
        wrong_partition += (partitions[1] != std::vector<size_t>{ub});
    }
    EXPECT_EQ(wrong_partition, 0u) << "of " << number_of_user_bins << " user bins";
}

TEST(phibf_regression_test, find_best_partition_union_estimated_smaller)
{
    // HyperLogLog switches from linear counting to the raw estimate at 2.5 * 4096 = 10'240 (sketch_bits 12). Around
    // there, a superset can be estimated smaller: the first 10'052 hashes of this sequence are estimated as 10'279, the
    // first 10'053 as 10'244. Formerly, find_best_partition asserted that the union of a user bin and a partition is
    // not estimated smaller than the partition, and computed their difference in size_t.
    chopper::configuration config{};
    config.number_of_partitions = 2;
    uint8_t const sketch_bits{config.hibf_config.sketch_bits};

    uint64_t const offset{uint64_t{74} << 40};
    seqan::hibf::sketch::hyperloglog const partition_0 = make_sketch(offset, 10'052, sketch_bits);
    seqan::hibf::sketch::hyperloglog const partition_1 = make_sketch(uint64_t{1} << 40, 20'000, sketch_bits);

    // User bin 0 is the next hash of the sequence.
    std::vector<seqan::hibf::sketch::hyperloglog> const sketches{make_sketch(offset + 10'052, 1, sketch_bits)};
    std::vector<size_t> const cardinalities{1};

    seqan::hibf::sketch::hyperloglog union_sketch = partition_0;
    union_sketch.merge(sketches[0]);
    ASSERT_LT(static_cast<size_t>(union_sketch.estimate()), static_cast<size_t>(partition_0.estimate()));

    std::vector<std::vector<size_t>> partitions(config.number_of_partitions);
    std::vector<seqan::hibf::sketch::hyperloglog> partition_sketches{partition_0, partition_1};
    std::vector<size_t> partition_cardinality{0, 0};

    chopper::layout::find_best_partition(config,
                                         /*cardinality_per_part*/ 1'000'000,
                                         {0},
                                         cardinalities,
                                         sketches,
                                         partitions,
                                         partition_sketches,
                                         partition_cardinality);

    // The union with partition 0 is not larger than partition 0, so the user bin counts as contained in it.
    EXPECT_EQ(partitions[0], std::vector<size_t>{0});
    EXPECT_TRUE(partitions[1].empty());
}

TEST(phibf_regression_test, unassigned_number_of_user_bins)
{
    size_t const number_of_user_bins{50};
    phibf_data data{chopper::partitioning_scheme::lsh, number_of_user_bins, 2, "uniform"};
    data.config.hibf_config.number_of_user_bins = 0; // should not be used, instead use data sizes like cardinalities

    EXPECT_TRUE(each_user_bin_assigned_once(data.partition(), number_of_user_bins));
}
