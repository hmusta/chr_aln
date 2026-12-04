#pragma once

#include <limits>
#include <type_traits>

#include <cstddef>
#include <cstdint>

using Offset = uint64_t;
using SOffset = std::make_signed_t<Offset>;

static constexpr SOffset max_offset = std::numeric_limits<SOffset>::max() / 4;

// this needs to be -1 for the max operations in wfa_extend and wfa_next to work
static constexpr Offset npos = -1;

using Penalty = uint64_t;
using Score = std::make_signed_t<Penalty>;

// ensure that the asserts for positiveness below work
static_assert(static_cast<Score>(static_cast<Penalty>(SOffset(-1))) == SOffset(-1));

using Diag = int32_t;
constexpr Diag min_diag = std::numeric_limits<Diag>::min() / 4;
constexpr Diag max_diag = std::numeric_limits<Diag>::max() / 4;
constexpr Diag max_diag_width = max_diag - min_diag;

using UDiag = std::make_unsigned_t<Diag>;

static constexpr size_t nidx = std::numeric_limits<size_t>::max() / 2;