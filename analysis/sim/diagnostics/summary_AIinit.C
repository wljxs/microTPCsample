// 汇总 verify_AIinit.C 输出，窗外比例以绝对电荷合计为分母。
// 用法（管道或指定校验输出文件）：
//   root -l -b -q '../analysis/sim/diagnostics/verify_AIinit.C("DIR","tracks")' 2>DIR/tracks_diagnostics.txt | root -l -b -q '../analysis/sim/diagnostics/summary_AIinit.C("DIR","tracks")' >DIR/tracks_summary.txt
//   root -l -b -q '../analysis/sim/diagnostics/summary_AIinit.C("DIR","tracks","DIR/tracks_verify.txt")' >DIR/tracks_summary.txt

#include <TString.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

inline void check(bool cond, const std::string& msg) {
    if (!cond)
        throw std::runtime_error("Summary failed: " + msg);
}

std::vector<std::string> split_whitespace(const std::string& line) {
    std::istringstream stream_line(line);
    std::vector<std::string> vec_tokens;
    std::string token;
    while (stream_line >> token)
        vec_tokens.push_back(token);
    return vec_tokens;
}

} // namespace

void summary_AIinit(const char* out_dir, const char* stage_str, const char* verify_out_path = "") {
    const TString dir_out(out_dir);
    const std::string stage(stage_str);

    std::ifstream file_in;
    std::istream* stream_in = &std::cin;
    if (verify_out_path && verify_out_path[0] != '\0') {
        file_in.open(verify_out_path);
        check(static_cast<bool>(file_in), std::string("Cannot open verify output: ") + verify_out_path);
        stream_in = &file_in;
    }

    // 保留组出现顺序，自动跳过 ROOT 启动横幅及表头行（以 "group " 开头）。
    std::vector<std::string> vec_group_order;
    std::map<std::string, std::vector<std::vector<double>>> map_rows;

    std::string line;
    bool has_header = false;
    while (std::getline(*stream_in, line)) {
        if (!has_header) {
            if (line.rfind("group ", 0) == 0)
                has_header = true;
            continue;
        }
        auto vec_tokens = split_whitespace(line);
        if (vec_tokens.size() < 18)
            continue;
        const std::string& name = vec_tokens[0];
        std::vector<double> vec_fields;
        vec_fields.reserve(vec_tokens.size() - 1);
        bool is_numeric = true;
        for (size_t i_token = 1; i_token < vec_tokens.size(); ++i_token) {
            try {
                vec_fields.push_back(std::stod(vec_tokens[i_token]));
            } catch (...) {
                is_numeric = false;
                break;
            }
        }
        if (!is_numeric)
            continue;
        if (map_rows.find(name) == map_rows.end())
            vec_group_order.push_back(name);
        map_rows[name].push_back(std::move(vec_fields));
    }

    // 读取诊断文件，按组和失败类别计数。
    std::map<std::string, std::map<std::string, long long>> map_failures;
    const TString diag_path = TString::Format("%s/%s_diagnostics.txt", dir_out.Data(), stage.c_str());
    std::ifstream file_diag(diag_path.Data());
    check(static_cast<bool>(file_diag), "Cannot open diagnostics file: " + std::string(diag_path.Data()));
    bool has_skipped_diag_header = false;
    while (std::getline(file_diag, line)) {
        if (!has_skipped_diag_header) {
            has_skipped_diag_header = true;
            continue;
        }
        auto vec_tokens = split_whitespace(line);
        if (vec_tokens.size() < 4)
            continue;
        const std::string& name = vec_tokens[0];
        std::string kind = vec_tokens[3];
        if (kind == "template_status" && vec_tokens.size() >= 6) {
            kind += "_" + vec_tokens[4] + "_" + vec_tokens[5];
        } else if (kind == "drift_or_readout" && vec_tokens.size() >= 5) {
            kind += "_" + vec_tokens[4];
        }
        map_failures[name][kind] += 1;
    }

    check(map_rows.size() == 5, "Expected 5 groups, got " + std::to_string(map_rows.size()));
    const size_t n_parts_expected = (stage == "templates") ? 5 : 10;

    std::cout << "group attempts valid primary drift readout sampled bytes wall_sum_s "
                 "lost_percent Garfield_max float_max failures\n";

    for (const auto& name : vec_group_order) {
        const auto& vec_parts = map_rows.at(name);
        check(vec_parts.size() == n_parts_expected,
              "Unexpected part count for " + name + ": " + std::to_string(vec_parts.size()));

        const size_t n_cols = vec_parts.front().size();
        check(n_cols >= 18, "Too few columns for " + name);

        // 核对各分片种子唯一（倒数第 3 列）。
        std::set<long long> set_seeds;
        for (const auto& part_row : vec_parts) {
            check(part_row.size() == n_cols, "Inconsistent column count in " + name);
            set_seeds.insert(static_cast<long long>(std::llround(part_row[n_cols - 3])));
        }
        check(set_seeds.size() == vec_parts.size(), "Duplicate seed detected in " + name);

        long long sum_status[6] = {};
        long long sum_bytes = 0;
        double sum_wall = 0.0;
        double sum_lost = 0.0;
        double sum_total = 0.0;
        double max_garfield = vec_parts[0][13];
        double max_float = vec_parts[0][14];

        for (const auto& part_row : vec_parts) {
            for (int i_status = 0; i_status < 6; ++i_status)
                sum_status[i_status] += static_cast<long long>(std::llround(part_row[i_status]));
            sum_bytes += static_cast<long long>(std::llround(part_row[7]));
            sum_wall += part_row[9];
            sum_lost += part_row[n_cols - 2];
            sum_total += part_row[n_cols - 1];
            if (part_row[13] > max_garfield) max_garfield = part_row[13];
            if (part_row[14] > max_float) max_float = part_row[14];
        }

        const double wall_rounded = std::round(sum_wall * 100.0) / 100.0;
        const double lost_percent = std::round((100.0 * sum_lost / sum_total) * 1.e6) / 1.e6;

        std::cout << name;
        for (int i_status = 0; i_status < 6; ++i_status)
            std::cout << ' ' << sum_status[i_status];
        std::cout << ' ' << sum_bytes
                  << ' ' << std::setprecision(16) << wall_rounded
                  << ' ' << lost_percent
                  << ' ' << max_garfield
                  << ' ' << max_float << ' ';

        // 按与 Python dict 一致的格式打印失败统计。
        std::cout << '{';
        auto it_failure = map_failures.find(name);
        if (it_failure != map_failures.end()) {
            bool is_first = true;
            for (const auto& failure_entry : it_failure->second) {
                if (!is_first)
                    std::cout << ", ";
                std::cout << '\'' << failure_entry.first << "': " << failure_entry.second;
                is_first = false;
            }
        }
        std::cout << "}\n";
    }
}
