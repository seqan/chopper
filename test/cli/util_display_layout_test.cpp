// ---------------------------------------------------------------------------------------------------
// Copyright (c) 2006-2023, Knut Reinert & Freie Universität Berlin
// Copyright (c) 2016-2023, Knut Reinert & MPI für molekulare Genetik
// This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
// shipped with this file and also available at: https://github.com/seqan/chopper/blob/main/LICENSE.md
// ---------------------------------------------------------------------------------------------------

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <string>

#include "../api/api_test.hpp"
#include "cli_test.hpp"

// display_layout validates the layout. The layout below has tmax 4; the build rounds each IBF up to 64 technical bins,
// so each IBF ends with 60 empty technical bins instead of none (unexpected_empty_bins).
std::string const expected_validation_warnings{
    "[HIBF LAYOUT WARNING] The Root-IBF ends with 60 empty technical bins, but 0 are expected. There is a total of 64 "
    "technical bins and the empty_bin_fraction is 0.\n"
    "[HIBF LAYOUT WARNING] IBF 0 ends with 60 empty technical bins, but 0 are expected. There is a total of 64 "
    "technical bins and the empty_bin_fraction is 0.\n"};

std::string get_layout_with_correct_filenames(std::string_view const seq1_filename,
                                              std::string_view const seq2_filename,
                                              std::string_view const seq3_filename,
                                              std::string_view const small_filename,
                                              std::string_view const output_filename)
{
    return {"@CHOPPER_USER_BINS\n"
            "@0 "
            + std::string{seq1_filename}
            + "\n" //
              "@1 "
            + seq2_filename.data() + " " + seq2_filename.data() + // ensure that multi filename works
            +"\n"                                                 //
             "@2 "
            + seq3_filename.data()
            + "\n" //
              "@3 "
            + small_filename.data()
            + "\n" //
              "@CHOPPER_USER_BINS_END\n"
              "@CHOPPER_CONFIG\n"
              "@{\n"
              "@    \"chopper_config\": {\n"
              "@        \"version\": 3,\n"
              "@        \"data_file\": {\n"
              "@            \"value0\": \"foo.txt\"\n"
              "@        },\n"
              "@        \"debug\": false,\n"
              "@        \"sketch_directory\": {\n"
              "@            \"value0\": \"\"\n"
              "@        },\n"
              "@        \"k\": 15,\n"
              "@        \"window_size\": 15,\n"
              "@        \"disable_sketch_output\": true,\n"
              "@        \"precomputed_files\": false,\n"
              "@        \"number_of_partitions\": 1,\n"
              "@        \"partitioning_approach\": 0,\n"
              "@        \"output_filename\": {\n"
              "@            \"value0\": \""
            + output_filename.data()
            + "\"\n"
              "@        },\n"
              "@        \"determine_best_tmax\": false,\n"
              "@        \"force_all_binnings\": false,\n"
              "@        \"fast_layout\": false\n"
              "@    }\n"
              "@}\n"
              "@CHOPPER_CONFIG_END\n"
              "@HIBF_CONFIG\n"
              "@{\n"
              "@    \"hibf_config\": {\n"
              "@        \"version\": 3,\n"
              "@        \"number_of_user_bins\": 4,\n"
              "@        \"number_of_hash_functions\": 2,\n"
              "@        \"maximum_fpr\": 0.05,\n"
              "@        \"relaxed_fpr\": 0.3,\n"
              "@        \"threads\": 2,\n"
              "@        \"sketch_bits\": 12,\n"
              "@        \"tmax\": 4,\n"
              "@        \"empty_bin_fraction\": 0.0,\n"
              "@        \"track_occupancy\": false,\n"
              "@        \"alpha\": 1.2,\n"
              "@        \"max_rearrangement_ratio\": 0.5,\n"
              "@        \"disable_estimate_union\": false,\n"
              "@        \"disable_rearrangement\": false\n"
              "@    }\n"
              "@}\n"
              "@HIBF_CONFIG_END\n"
              "#TOP_LEVEL_IBF fullest_technical_bin_idx:0\n"
              "#LOWER_LEVEL_IBF_0 fullest_technical_bin_idx:0\n"
              "#USER_BIN_IDX\tTECHNICAL_BIN_INDICES\tNUMBER_OF_TECHNICAL_BINS\n"
              "0\t0;0\t2\n"
              "1\t0;2\t2\n"
              "2\t1\t1\n"
              "3\t2\t2\n"};
}

TEST_F(cli_test, display_layout_general)
{
    std::string const seq1_filename = data("seq1.fa");
    std::string const seq2_filename = data("seq2.fa");
    std::string const seq3_filename = data("seq3.fa");
    std::string const small_filename = data("small.fa");
    seqan3::test::tmp_directory tmp_dir{};
    std::filesystem::path const layout_filename{tmp_dir.path() / "small.layout"};
    std::filesystem::path const general_filename{tmp_dir.path() / "small.layout.general"};

    {
        std::ofstream fout{layout_filename};
        fout << get_layout_with_correct_filenames(seq1_filename,
                                                  seq2_filename,
                                                  seq3_filename,
                                                  small_filename,
                                                  layout_filename.string());
    }

    ASSERT_TRUE(std::filesystem::exists(layout_filename));

    cli_test_result result = execute_app("display_layout",
                                         "general",
                                         "--input",
                                         layout_filename.c_str(),
                                         "--output",
                                         general_filename.c_str());

    ASSERT_EQ(result.exit_code, 0) << "PWD: " << result.pwd << "\nCMD: " << result.command;
    EXPECT_EQ(result.out, std::string{});
    // std err will have a progress bar after the validation warnings
    EXPECT_TRUE(result.err.starts_with(expected_validation_warnings)) << result.err;

    ASSERT_TRUE(std::filesystem::exists(general_filename));

    std::string expected_general_file{
        "# Layout: " + layout_filename.string() + "\n" +
        R"(tb_index	exact_size	estimated_size	fpr_corrected_size	shared_size	ub_count	kind	splits
0	32291	32795	10301	0	2	merged	1
1	15984	15884	15984	0	1	split	1
2	17745	17971	25914	0	1	split	2
3	17745	17971	25914	0	1	split	0
)"};

    std::string const actual_file{string_from_file(general_filename)};
    EXPECT_EQ(expected_general_file, actual_file);
}

TEST_F(cli_test, display_layout_general_throw_invalid_layout)
{
    std::string const seq1_filename = data("seq1.fa");
    std::string const seq2_filename = data("seq2.fa");
    std::string const seq3_filename = data("seq3.fa");
    std::string const small_filename = data("small.fa");
    seqan3::test::tmp_directory tmp_dir{};
    std::filesystem::path const layout_filename{tmp_dir.path() / "small.layout"};
    std::filesystem::path const general_filename{tmp_dir.path() / "small.layout.general"};

    {
        std::ofstream fout{layout_filename};
        std::string content = get_layout_with_correct_filenames(seq1_filename,
                                                                seq2_filename,
                                                                seq3_filename,
                                                                small_filename,
                                                                layout_filename.string());
        size_t const last_header_line_start = content.rfind('#');
        size_t const last_header_line_end = content.find('\n', last_header_line_start);
        ASSERT_GT(content.size(), last_header_line_end);
        content.erase(last_header_line_end + 1u);
        content += "0\t0\t1\n"
                   "1\t1;0\t1;64\n"
                   "2\t2\t1\n"
                   "3\t3\t2\n";
        fout << content;
    }

    ASSERT_TRUE(std::filesystem::exists(layout_filename));

    cli_test_result result = execute_app("display_layout",
                                         "general",
                                         "--input",
                                         layout_filename.c_str(),
                                         "--output",
                                         general_filename.c_str());

    ASSERT_NE(result.exit_code, 0) << "PWD: " << result.pwd << "\nCMD: " << result.command;
    EXPECT_EQ(result.out, std::string{});
    EXPECT_TRUE(result.err.find("Invalid Layout: There is a merged bin that only consists of a single user bin.")
                != std::string::npos)
        << result.err;
}

TEST_F(cli_test, display_layout_general_with_shared_kmers)
{
    std::string const seq1_filename = data("seq1.fa");
    std::string const seq2_filename = data("seq2.fa");
    std::string const seq3_filename = data("seq3.fa");
    std::string const small_filename = data("small.fa");
    std::filesystem::path const layout_filename{"small.layout"};
    std::filesystem::path const general_filename{"small.layout.general"};

    {
        std::ofstream fout{layout_filename};
        fout << get_layout_with_correct_filenames(seq1_filename,
                                                  seq2_filename,
                                                  seq3_filename,
                                                  small_filename,
                                                  layout_filename.string());
    }

    cli_test_result result = execute_app("display_layout",
                                         "general",
                                         "--output-shared-kmers",
                                         "--input",
                                         layout_filename.c_str(),
                                         "--output",
                                         general_filename.c_str());

    ASSERT_EQ(result.exit_code, 0) << "PWD: " << result.pwd << "\nCMD: " << result.command;
    EXPECT_EQ(result.out, std::string{});
    // std err will have a progress bar after the validation warnings
    EXPECT_TRUE(result.err.starts_with(expected_validation_warnings)) << result.err;

    ASSERT_TRUE(std::filesystem::exists(general_filename));

    std::string expected_general_file{
        "# Layout: " + layout_filename.string() + "\n" +
        R"(tb_index	exact_size	estimated_size	fpr_corrected_size	shared_size	ub_count	kind	splits
0	32291	32795	10301	0	2	merged	1
1	15984	15884	15984	0	1	split	1
2	17745	17971	25914	0	1	split	2
3	17745	17971	25914	0	1	split	0
)"};

    std::string const actual_file{string_from_file(general_filename)};
    EXPECT_EQ(expected_general_file, actual_file);
}

TEST_F(cli_test, display_layout_sizes)
{
    std::string const seq1_filename = data("seq1.fa");
    std::string const seq2_filename = data("seq2.fa");
    std::string const seq3_filename = data("seq3.fa");
    std::string const small_filename = data("small.fa");
    seqan3::test::tmp_directory tmp_dir{};
    std::filesystem::path const layout_filename{tmp_dir.path() / "small.layout"};
    std::filesystem::path const sizes_filename{tmp_dir.path() / "small.layout.sizes"};

    {
        std::ofstream fout{layout_filename};
        fout << get_layout_with_correct_filenames(seq1_filename,
                                                  seq2_filename,
                                                  seq3_filename,
                                                  small_filename,
                                                  layout_filename.string());
    }

    ASSERT_TRUE(std::filesystem::exists(layout_filename));

    cli_test_result result =
        execute_app("display_layout", "sizes", "--input", layout_filename.c_str(), "--output", sizes_filename.c_str());

    ASSERT_EQ(result.exit_code, 0) << "PWD: " << result.pwd << "\nCMD: " << result.command;
    EXPECT_EQ(result.out, std::string{});
    // std err will have a progress bar after the validation warnings
    EXPECT_TRUE(result.err.starts_with(expected_validation_warnings)) << result.err;

    ASSERT_TRUE(std::filesystem::exists(sizes_filename));

    std::string expected_general_file{R"(# Levels: 2
# User bins: 4
LEVEL	BIT_SIZE	IBFS	AVG_LOAD_FACTOR	TBS_TOO_BIG	AVG_TBS_TOO_BIG_ELEMENTS	AVG_MAX_ELEMENTS
0	325572	1	64.85	0	0	32291
1	354192	1	77.61	0	0	15345
)"};

    std::string const actual_file{string_from_file(sizes_filename)};
    EXPECT_EQ(expected_general_file, actual_file);
}

TEST_F(cli_test, display_layout_invalid_layout)
{
    std::string const seq1_filename = data("seq1.fa");
    std::string const seq2_filename = data("seq2.fa");
    std::string const seq3_filename = data("seq3.fa");
    std::string const small_filename = data("small.fa");
    seqan3::test::tmp_directory tmp_dir{};
    std::filesystem::path const layout_filename{tmp_dir.path() / "invalid.layout"};
    std::filesystem::path const output_filename{tmp_dir.path() / "invalid.layout.out"};

    {
        std::string layout = get_layout_with_correct_filenames(seq1_filename,
                                                               seq2_filename,
                                                               seq3_filename,
                                                               small_filename,
                                                               layout_filename.string());
        // Remove user bin 3. It is the last line of the layout.
        size_t const user_bin_3 = layout.rfind("3\t2\t2\n");
        ASSERT_NE(user_bin_3, std::string::npos);
        layout.erase(user_bin_3);

        std::ofstream fout{layout_filename};
        fout << layout;
    }

    for (char const * const subcommand : {"general", "sizes"})
    {
        cli_test_result result = execute_app("display_layout",
                                             subcommand,
                                             "--input",
                                             layout_filename.c_str(),
                                             "--output",
                                             output_filename.c_str());

        EXPECT_NE(result.exit_code, 0) << subcommand;
        EXPECT_EQ(result.out, std::string{}) << subcommand;
        EXPECT_EQ(result.err, std::string{"[ERROR] [HIBF LAYOUT ERROR] User bin 3 is missing from the layout.\n"})
            << subcommand;
    }
}
