// SPDX-License-Identifier: MIT; Copyright 2026 Andrew D Smith

#ifndef SRC_TILE_PROCESSOR_HPP_
#define SRC_TILE_PROCESSOR_HPP_

#include "base_groups.hpp"
#include "quality_score.hpp"

#include "boost/boost_unordered.hpp"

#include <charconv>
#include <cstdint>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <ranges>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

struct file_info;

/// Get the tile id that follows the given number of colons in a read name. As
/// in FastQC, the id must be numeric and fill the whole colon-delimited field.
[[nodiscard]] inline auto
parse_tile_id(std::string_view name, const std::uint32_t tile_id_position)
  -> std::optional<std::uint32_t> {
  for (auto i = 0U; i < tile_id_position; ++i) {
    const auto colon = name.find(':');
    if (colon == std::string_view::npos)
      return std::nullopt;
    name.remove_prefix(colon + 1);
  }
  const auto field = name.substr(0, name.find(':'));
  const auto field_end = std::to_address(std::cend(field));
  std::uint32_t tile_id{};
  const auto [ptr, ec] =
    std::from_chars(std::to_address(std::cbegin(field)), field_end, tile_id);
  if (ec != std::errc{} || ptr != field_end)
    return std::nullopt;
  return tile_id;
}

// Notes
//
// - The number of tiles should not exceed 2500
// - Among the first 10k reads, all should contribute to tiles?

class tile_processor {
public:
  using tiles_centered_t = std::map<std::uint32_t, std::vector<double>>;
  // ADS: needs to count roughly ~1M reads each contributing up to 128
  using qual_vec = std::vector<std::pair<std::uint64_t, std::uint64_t>>;
  using tile_qual_map_t = boost::unordered_flat_map<std::uint32_t, qual_vec>;
  static constexpr auto read_skip = 10 - 1;
  static constexpr auto max_allowed_tiles = 2500;  // from FastQC

  std::uint32_t tile_id_position{};
  std::int32_t read_idx{};
  std::uint32_t max_read_len{};
  std::uint32_t tile_id{};
  bool gave_up{};  // as in FastQC, one unusable name drops the analysis
  qual_vec::iterator qual{};  // because we often don't change tile id
  tile_qual_map_t quals;

  auto
  init(const file_info &info) -> void;

  /// finalize does 3 things:
  /// (1) drops all tile data if the tile ids were not usable
  /// (2) trims tile data that's too long for the given tile
  /// (3) adjust the quality scores based on the encoding
  auto
  finalize(const file_info &info) -> void;

  [[nodiscard]] auto
  empty() const -> bool {
    return quals.empty();
  }

  [[nodiscard]] auto
  get_centered() -> tile_processor::tiles_centered_t;

  auto
  apply_groups(const base_group_vec &groups) -> void;

  auto
  operator()(const auto &rec) {
    if (read_idx-- == 0) [[unlikely]] {
      read_idx = read_skip;
      if (gave_up || !update_tile_id({get_name(rec), get_name_end(rec)}))
        return;
      if (const auto curr_len = static_cast<std::uint32_t>(get_seq_size(rec));
          curr_len > max_read_len)
        resize(curr_len);
      count_quals_itr(get_qual(rec), get_qual_end(rec), qual);
    }
  }

  auto
  operator+=(const tile_processor &rhs) -> const tile_processor &;

  auto
  add_and_consume(tile_processor &&rhs) -> void;

private:
  auto
  trim() -> void;

  auto
  adjust_fastq_qual_encoding(const file_info &info) -> void;

  auto
  resize(const std::uint32_t updated_length) -> void {
    max_read_len = updated_length;
    for (auto &q : quals | std::views::values)
      q.resize(max_read_len);
    const auto tile_id_itr = quals.find(tile_id);
    if (tile_id_itr != std::cend(quals))
      qual = std::begin(quals[tile_id]);  // resize invalidates iterators
  }

  auto
  release() -> void {
    quals.clear();
    tile_qual_map_t().swap(quals);
  }

  [[nodiscard]] auto
  update_tile_id(const std::string_view name) -> bool {
    const auto curr_tile_id = parse_tile_id(name, tile_id_position);
    if (!curr_tile_id) {
      gave_up = true;
      return false;
    }
    if (quals.empty() || *curr_tile_id != tile_id) {
      tile_id = *curr_tile_id;
      auto id_itr = quals.find(tile_id);
      if (id_itr == std::cend(quals)) {
        id_itr = quals.emplace(tile_id, qual_vec(max_read_len, {0, 0})).first;
        if (std::size(quals) > max_allowed_tiles) {
          gave_up = true;
          return false;
        }
      }
      qual = std::begin(id_itr->second);
    }
    return true;
  }
};

auto
get_tile_info(const std::string &fastq_filename) -> std::uint32_t;

[[nodiscard]] auto
get_grade_tile(const tile_processor::tiles_centered_t &centered) -> std::string;

#endif  // SRC_TILE_PROCESSOR_HPP_
