#pragma once

#include "global_var.hpp"

#include <cstdint>
#include <map>
#include <string>
#include <vector>

struct LshParams {
    u64 n = 0;
    u64 dimension = 0;
    u64 tables = 0;
    u64 hashes_per_table = 0;
    i64 bucket_width = 0;
    u64 seed = 0;
    u32 coord_bits = 8;
    u32 projection_bits = 8;
    u32 shift_bits = 0;
    i64 coord_min = 0;
    i64 coord_max = 0;
    i64 projection_min = 0;
    i64 projection_max = 0;
    std::string protocol_version = "lsh-farness-v1";
};

struct LshEncodingBounds {
    std::string inner_product_min;
    std::string inner_product_max;
    std::string bucket_min;
    std::string bucket_max;
    std::string bucket_offset;
    std::string packing_base;
    std::string max_encoded_label;
    u32 bucket_bits = 0;
    bool valid = false;
};

struct LshRunResult {
    bool ok = false;
    std::string message;
    std::string json_log;
};

struct SetupOptions {
    std::string database_path;
    std::string output_dir;
    std::string json_log_path;
    LshParams params;
    std::string distribution = "uniform";
};

struct QueryOptions {
    std::string snapshot_dir;
    std::string query_path;
    std::string proof_out;
    std::string json_log_path;
};

struct VerifySetupOptions {
    std::string snapshot_dir;
    std::string proof_path;
};

struct VerifyQueryOptions {
    std::string snapshot_dir;
    std::string query_path;
    std::string proof_path;
};

struct BenchOptions {
    std::string config_path;
    std::string output_path;
};

LshRunResult lsh_setup_run(const SetupOptions &opts);
LshRunResult lsh_query_run(const QueryOptions &opts);
LshRunResult lsh_query_parallel_run(const QueryOptions &opts);
LshRunResult lsh_verify_setup_run(const VerifySetupOptions &opts);
LshRunResult lsh_verify_query_run(const VerifyQueryOptions &opts);
LshRunResult lsh_bench_run(const BenchOptions &opts);
int lsh_tests_run();

bool lsh_parse_setup_args(int argc, char **argv, SetupOptions &opts, std::string &err);
bool lsh_parse_query_args(int argc, char **argv, QueryOptions &opts, std::string &err);
bool lsh_parse_verify_setup_args(int argc, char **argv, VerifySetupOptions &opts, std::string &err);
bool lsh_parse_verify_query_args(int argc, char **argv, VerifyQueryOptions &opts, std::string &err);
bool lsh_parse_bench_args(int argc, char **argv, BenchOptions &opts, std::string &err);

std::string lsh_usage_setup(const char *argv0);
std::string lsh_usage_query(const char *argv0);
std::string lsh_usage_verify_setup(const char *argv0);
std::string lsh_usage_verify_query(const char *argv0);
std::string lsh_usage_bench(const char *argv0);
