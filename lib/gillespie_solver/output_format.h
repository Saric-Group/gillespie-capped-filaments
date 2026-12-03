# pragma once

// On-disk format of every binary output file (format version 2).
//
// All binary files are flat little-endian streams of one fixed-width type each, so they have the same size and meaning on
// every machine. The Python readers (capped_filaments.io) take the dtypes from output_format.json, which write_output_format()
// puts next to the output. Run directories without that file are format version 1 (before 2026-12), see
// capped_filaments.io.LEGACY_FORMAT.
//
// When adding an output file: add its type here, write it with write_binary(), list it in write_output_format() and in
// docs/interface.md.

# include <cstdint>
# include <cstring>
# include <fstream>
# include <limits>
# include <string>
# include <type_traits>
# include <vector>

namespace output_format {

constexpr int version = 2;

using count_t = std::uint64_t;       // filament counts, lengths, indices (lengths, cappers, sequestered files)
using reaction_t = std::uint32_t;    // reaction id per step
using fluorescence_t = std::uint32_t;// fluorescent monomer counts (FRAP files)
using real_t = double;               // times, time steps, lifetimes

static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559, "float must be IEEE 754 binary32");
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559, "double must be IEEE 754 binary64");

// NumPy dtype string of an on-disk type
template <typename T> const char* dtype();
template <> inline const char* dtype<std::uint32_t>() { return "<u4"; }
template <> inline const char* dtype<std::uint64_t>() { return "<u8"; }
template <> inline const char* dtype<double>() { return "<f8"; }

// The files are little endian; refuse to run on a big-endian machine instead of writing unreadable output
// (C++14 has no std::endian, so check at run time).
inline bool host_is_little_endian() {
    const std::uint32_t probe = 1;
    unsigned char first_byte = 0;
    std::memcpy(&first_byte, &probe, 1);
    return first_byte == 1;
}

// Writes one value as the on-disk type T. The explicit template argument makes the stored type visible at the call site.
template <typename T, typename V>
inline void write_binary(std::ofstream& file, V value) {
    static_assert(std::is_same<T, count_t>::value || std::is_same<T, reaction_t>::value || std::is_same<T, real_t>::value,
                  "write_binary: T must be one of the output_format types");
    const T stored = static_cast<T>(value);
    file.write(reinterpret_cast<const char*>(&stored), sizeof stored);
}

// Writes output_format.json into the working directory: format version, byte order and the dtype of every binary file the
// run can produce. fluorescence_limits adds one gillespie_frap_limit<L>.bin entry per limit.
void write_output_format(const std::string& lifetime_filename, const std::vector<unsigned int>& fluorescence_limits);

}  // namespace output_format
