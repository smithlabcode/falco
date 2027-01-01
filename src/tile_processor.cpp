// SPDX-License-Identifier: MIT; Copyright 2026 Andrew D Smith

#include "tile_processor.hpp"

#include "base_groups.hpp"
#include "falco_file_format.hpp"
#include "falco_grade.hpp"
#include "falco_utils.hpp"
#include "file_info.hpp"
#include "quality_score.hpp"

#include "boost/boost_unordered.hpp"

#include <htslib/bgzf.h>
#include <htslib/sam.h>

#include <algorithm>
#include <cassert>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <memory>
#include <numeric>
#include <ranges>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

auto
tile_processor::init(const file_info &info) -> void {
  tile_id_position = info.tile_id_position;
}

[[nodiscard]] static auto
get_names_fastq(const std::string &filename) -> std::vector<std::string> {
  static constexpr auto n_records = 100;
  static constexpr auto n_lines_per_record = 4;
  static constexpr auto n_total_lines = n_records * n_lines_per_record;
  static constexpr auto name_line = 0;
  const std::unique_ptr<BGZF, int (*)(BGZF *)> in(
    bgzf_open(std::data(filename), "r"), &bgzf_close);
  if (!in)
    throw std::runtime_error("failed to open gz file: " + filename);
  std::vector<std::string> names;
  std::uint32_t line_count{};
  for (auto i = 0; i < n_total_lines; ++i) {
    kstring_t str = KS_INITIALIZE;
    const auto r = bgzf_getline(in.get(), '\n', &str);
    if (r == -1)  // EOF (htslib/bgzf.h)
      break;
    if (r < -1)  // ERROR (htslib/bgzf.h)
      throw std::runtime_error("failed to read line from: " + filename);
    if (line_count % n_lines_per_record == name_line)
      names.emplace_back(str.s, str.l);
    ks_free(&str);
    ++line_count;
  }
  return names;
}

[[nodiscard]] static auto
get_names_bam(const std::string &filename) -> std::vector<std::string> {
  static constexpr auto n_records = 100;
  const std::unique_ptr<samFile, int (*)(samFile *)> in(
    hts_open(std::data(filename), "r"), &hts_close);
  if (!in)
    throw std::runtime_error("failed to open BAM/SAM file: " + filename);
  const std::unique_ptr<sam_hdr_t, void (*)(sam_hdr_t *)> h(
    sam_hdr_read(in.get()), &sam_hdr_destroy);
  if (!h)
    throw std::system_error(std::make_error_code(std::errc(errno)),
                            "failed to read header: " + filename);
  std::vector<std::string> names;
  for (auto i = 0; i < n_records; ++i) {
    std::unique_ptr<bam1_t, void (*)(bam1_t *)> b(bam_init1(), &bam_destroy1);
    const auto r = sam_read1(in.get(), h.get(), b.get());  // -1 on EOF
    if (r == -1)  // EOF (htslib/bgzf.h)
      break;
    if (r < -1)  // ERROR (htslib/bgzf.h)
      throw std::runtime_error("failed reading BAM/SAM record: " + filename);
    names.emplace_back(bam_get_qname(b));
  }
  return names;
}

[[nodiscard]] auto
tile_processor::get_centered() -> tile_processor::tiles_centered_t {
  if (quals.empty())  // ADS: if tiles weren't found or tile analysis not done
    return {};
  const auto current_max_len = get_max_size(quals);
  std::vector<double> means(current_max_len);
  std::vector<double> n_tiles_for_size(current_max_len);
  for (const auto &tile_quals : quals | std::views::values) {
    for (const auto [i, q] : falco::views::enumerate(tile_quals))
      means[i] += as_frac(q.first, q.second);
    if (!tile_quals.empty())
      ++n_tiles_for_size[std::size(tile_quals) - 1ul];
  }
  std::partial_sum(std::crbegin(n_tiles_for_size), std::crend(n_tiles_for_size),
                   std::rbegin(n_tiles_for_size));

  std::ranges::transform(
    means, n_tiles_for_size, std::begin(means),
    [&](const auto m, const auto l) { return as_frac(m, l); });

  // using map to get sorted order by tile id
  const auto get_cent = [](const auto &a, const auto mean) {
    const auto [qual_sum, n_obs] = a;
    return as_frac(qual_sum, n_obs) - mean;
  };

  tile_processor::tiles_centered_t centered;
  for (const auto &[id, vals] : quals) {
#if __cpp_lib_ranges_zip
    const auto cent_vals = std::views::zip_transform(get_cent, vals, means);
#else
    std::vector<double> cent_vals;
    for (const auto [val, mean] : std::views::zip(vals, means))
      cent_vals.push_back(get_cent(val, mean));
#endif
    centered.emplace(id, cent_vals | std::ranges::to<std::vector>());
  }
  return centered;
};

auto
tile_processor::adjust_fastq_qual_encoding(const file_info &info) -> void {
  if (is_bam(info.format))  // BAM needs no adjusting
    return;
  const falco::encoding enc = info.encoding;
  const auto qual_offset = get_quality_score_offset(enc);
  for (auto &tile_quals : quals | std::views::values)
    for (auto &q : tile_quals)
      q.first -= q.second * qual_offset;
}

auto
tile_processor::trim() -> void {
  // ADS: all tiles are assumed to have the same max read length during
  // analysis, so we trim each tile to its own max read length post-analysis
  for (auto &tile_quals : quals | std::views::values) {
    auto first_trailing_zero = 0L;
    for (const auto [i, q] : falco::views::enumerate(tile_quals))
      first_trailing_zero = q.second > 0 ? i + 1 : first_trailing_zero;
    tile_quals.resize(first_trailing_zero);
  }
}

auto
tile_processor::finalize(const file_info &info) -> void {
  trim();
  adjust_fastq_qual_encoding(info);
}

auto
tile_processor::apply_groups(const base_group_vec &groups) -> void {
  assert(max_read_len == get_max_size(quals));
  for (auto &quals_for_tile : std::views::values(quals))
    apply_base_groups(groups, quals_for_tile, [](auto &a, const auto &b) {
      a.first += b.first;
      a.second += b.second;
    });
}

auto
tile_processor::operator+=(const tile_processor &rhs)
  -> const tile_processor & {
  const auto pair_plus = [](const auto &a, const auto &b) {
    return std::pair{a.first + b.first, a.second + b.second};
  };
  for (const auto &[i, q] : rhs.quals) {
    if (quals.contains(i)) {
      quals[i].resize(std::max(std::size(quals[i]), std::size(q)));
      std::ranges::transform(quals[i], q, std::begin(quals[i]), pair_plus);
    }
    else
      quals.emplace(i, q);
  }
  return *this;
}

auto
tile_processor::add_and_consume(
  tile_processor &&rhs  // NOLINT(*-rvalue-reference-param-not-moved)
  ) -> void {
  // ADS: partial move from rhs actually happens via rhs_qual
  const auto pair_plus = [](const auto &a, const auto &b) {
    return std::pair{a.first + b.first, a.second + b.second};
  };
  for (auto &&[rhs_tile_id, rhs_qual] : rhs.quals) {
    const auto quals_itr = quals.find(rhs_tile_id);
    if (quals_itr != std::end(quals)) {
      auto &curr_qual = quals_itr->second;
      if (std::size(rhs_qual) > std::size(curr_qual))
        std::swap(rhs_qual, curr_qual);
      std::ranges::transform(curr_qual, rhs_qual, std::begin(curr_qual),
                             pair_plus);
      rhs_qual.clear();
      rhs_qual.shrink_to_fit();
    }
    else
      quals.emplace(rhs_tile_id, std::move(rhs_qual));
  }
  max_read_len = std::max(max_read_len, rhs.max_read_len);
  rhs.release();
}

auto
get_tile_info(const std::string &filename) -> std::uint32_t {
  // colon cutoffs taken from FastQC
  static constexpr auto colon_cutoff_1 = 6;
  static constexpr auto colon_cutoff_1_val = 4;
  static constexpr auto colon_cutoff_2 = 4;
  static constexpr auto colon_cutoff_2_val = 2;

  const std::unique_ptr<htsFile, int (*)(htsFile *)> fp(
    hts_open(std::data(filename), "r"), &hts_close);
  if (!fp)
    throw std::runtime_error("failed to open file: " + filename);

  const auto hts_fmt = hts_get_format(fp.get());
  if (hts_fmt->format != fastq_format &&  //
      hts_fmt->format != bam &&           //
      hts_fmt->format != sam)
    return 0;

  const auto names = (hts_fmt->format == bam || hts_fmt->format == sam)
                       ? get_names_bam(filename)
                       : get_names_fastq(filename);
  if (names.empty())
    return 0;

  const auto n_colons =
    std::ranges::min(names | std::views::transform([](const auto &x) {
                       return std::ranges::count(x, ':');
                     }));

  const auto colon_cutoff_val =
    (n_colons >= colon_cutoff_1)
      ? colon_cutoff_1_val
      : (n_colons >= colon_cutoff_2 ? colon_cutoff_2_val : 0);
  // now verify that they are all valid
  if (colon_cutoff_val > 0)
    for (const auto &name : names) {
      auto tile_itr = std::cbegin(name);
      auto colon_count = 0;
      while (colon_count < colon_cutoff_val && tile_itr != std::cend(name))
        colon_count += (*tile_itr++ == ':');
      std::uint32_t curr_tile_id{};
      const auto [_, ec] =
        std::from_chars(std::to_address(tile_itr),
                        std::to_address(std::cend(name)), curr_tile_id);
      if (ec != std::errc{})
        throw std::system_error(
          std::make_error_code(ec),
          "error identifying numerical tile id; rerun with --no-tiles");
    }
  return colon_cutoff_val;
}

[[nodiscard]] auto
get_grade_tile(const tile_processor::tiles_centered_t &centered)
  -> std::string {
  static constexpr auto label = "tile";
  assert(!centered.empty());
  const auto max_deviation = std::ranges::max(
    centered | std::views::values | std::views::join |
    std::views::transform([](const auto &x) { return std::abs(x); }));
  return grader_set::get_grade(label, max_deviation);
}
