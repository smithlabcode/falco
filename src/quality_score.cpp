// SPDX-License-Identifier: MIT; Copyright 2026 Andrew D Smith

#include "quality_score.hpp"

#include "bamrec.hpp"
#include "falco_file_format.hpp"
#include "file_info.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <cassert>  // IWYU pragma: keep
#include <cerrno>
#include <iterator>
#include <memory>
#include <ranges>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

[[nodiscard]] static inline auto
identify_encoding_impl(const auto &qual_counts,
                       const std::int32_t qual_offset) {
  const auto gt0 = [](const auto c) { return c > 0; };
  const auto first_non_zero = [&](const auto &v) {
    return std::distance(std::cbegin(v), std::ranges::find_if(v, gt0));
  };
  if (qual_counts.empty())  // no reads: same default as FastQC
    return falco::encoding::sanger;
  const auto min_qual_observed =
    std::ranges::min(qual_counts | std::views::transform(first_non_zero));
  if (min_qual_observed == std::ssize(qual_counts.front()))
    return falco::encoding::unknown;
  const auto min_qual = min_qual_observed + qual_offset;
  if (min_qual > falco::max_qual_val)
    throw std::runtime_error("invalid qual score: " + std::to_string(min_qual));
  if (min_qual < falco::sanger_min_qual)
    return falco::encoding::unknown;
  if (min_qual < falco::solexa_min_qual)
    return falco::encoding::sanger;
  return falco::encoding::solexa;
}

[[nodiscard]] auto
identify_encoding(const std::vector<falco::qual_array> &qual_counts,
                  const file_info &info) -> falco::encoding {
  const auto shift = is_bam(info.format) ? falco::bam_qual_offset : 0;
  return identify_encoding_impl(qual_counts, shift);
}

[[nodiscard]] auto
get_quality_score_offset(const falco::encoding e) -> std::int64_t {
  return falco::min_qual_offsets[std::to_underlying(e)];
}

[[nodiscard]] auto
get_quality_score_label(const falco::encoding e) -> std::string {
  return falco::format_labels[std::to_underlying(e)];
}

auto
adjust_fastq_qual_encoding(std::vector<falco::qual_array> &qual_by_pos,
                           falco::qual_array &qual_by_read,
                           const falco::encoding enc) -> void {
  const auto qual_offset = get_quality_score_offset(enc);
  // cppcheck-suppress constParameterReference
  const auto shift_and_fill = [&](auto &x) {
    const auto itr = std::shift_left(std::begin(x), std::end(x), qual_offset);
    std::ranges::fill_n(itr, qual_offset, 0);
  };
  std::ranges::for_each(qual_by_pos, shift_and_fill);
  shift_and_fill(qual_by_read);
}

[[nodiscard]] auto
encoding_to_string(const falco::encoding e) -> std::string {
  const auto u = std::to_underlying(e);
  assert(u < std::size(falco::format_labels));
  return falco::format_labels[u];
}

[[nodiscard]] auto
bam_has_quals(const std::string &filename) -> bool {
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
  for (auto i = 0; i < n_records; ++i) {
    std::unique_ptr<bam1_t, void (*)(bam1_t *)> b(bam_init1(), &bam_destroy1);
    const auto r = sam_read1(in.get(), h.get(), b.get());  // -1 on EOF
    if (r == -1)  // EOF (htslib/bgzf.h)
      break;
    if (r < -1)  // ERROR (htslib/bgzf.h)
      throw std::runtime_error("failed reading BAM/SAM record: " + filename);
    if (static_cast<char>(*bam_get_qual(b)) ==
        bamrec::get_qual_missing_code())  // (htslib/sam.h)
      return false;
  }
  return true;
}
