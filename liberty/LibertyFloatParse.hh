// OpenSTA, Static Timing Analyzer
// Copyright (c) 2026, Parallax Software, Inc.
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program. If not, see <https://www.gnu.org/licenses/>.
//
// The origin of this software must not be misrepresented; you must not
// claim that you wrote the original software.
//
// Altered source versions must be plainly marked as such, and must not
// misrepresented as being the original software.
//
// This notice may not be removed or altered from any source distribution.

#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string_view>
#include <vector>

#include "StringUtil.hh"

namespace sta {

inline constexpr bool
isFloatListDelim(char c) noexcept
{
  return c == ' ' || c == ',' || c == '{' || c == '}';
}

// Guarded Double-Clinger decimal-to-float fast path (0-ULP bit-exact IEEE-754
// float): requires <= 15 significant digits, |exp10| <= 22, and rejects
// binary32 midpoints in binary64 so callers fall back to stringFloat/strtof.
template <bool StopAtDelim>
#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
inline bool
parseFloatClinger(const char *&p,
                  const char *end,
                  float &out_val) noexcept
{
  static_assert(sizeof(double) == sizeof(uint64_t));
  if constexpr (!std::numeric_limits<double>::is_iec559
                || !std::numeric_limits<float>::is_iec559)
    return false;
  if (p >= end)
    return false;

  auto digitVal = [](char c) noexcept -> unsigned {
    return static_cast<unsigned>(static_cast<unsigned char>(c)) - '0';
  };

  const bool neg = (*p == '-');
  if (neg)
    ++p;

  uint64_t m = 0;
  ptrdiff_t sig = 0;
  auto scanDigits = [&]() noexcept -> ptrdiff_t {
    const char *start = p;
    if (sig == 0) {
      while (p < end && *p == '0')
        ++p;
    }
    const char *sig_start = p;
    for (unsigned d = 0; p < end && (d = digitVal(*p)) <= 9U; ++p)
      m = m * 10 + d;
    sig += p - sig_start;
    return p - start;
  };

  const ptrdiff_t int_len = scanDigits();
  ptrdiff_t frac_len = 0;
  if (p < end && *p == '.') {
    ++p;
    frac_len = scanDigits();
  }
  if (int_len == 0 && frac_len == 0)
    return false;

  int64_t exp10 = -static_cast<int64_t>(frac_len);
  if (p < end && (*p == 'e' || *p == 'E')) {
    ++p;
    bool exp_neg = false;
    if (p < end && (*p == '-' || *p == '+'))
      exp_neg = (*p++ == '-');
    const char *exp_start = p;
    constexpr int kMaxExp = 300;
    int exp_val = 0;
    for (unsigned d = 0; p < end && (d = digitVal(*p)) <= 9U; ++p) {
      if (exp_val <= kMaxExp)
        exp_val = exp_val * 10 + static_cast<int>(d);
    }
    if (p == exp_start || exp_val > kMaxExp)
      return false;
    exp10 += exp_neg ? -exp_val : exp_val;
  }

  if (p < end) {
    if constexpr (!StopAtDelim)
      return false;
    else if (!isFloatListDelim(*p))
      return false;
  }
  if (sig == 0) {
    out_val = neg ? -0.0f : 0.0f;
    return true;
  }
  if (sig > 15 || exp10 < -22 || exp10 > 22)
    return false;

  static constexpr double kPow10d[23] = {
    1e0,  1e1,  1e2,  1e3,  1e4,  1e5,  1e6,  1e7,
    1e8,  1e9,  1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
    1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22
  };
  const double dv = exp10 >= 0
    ? static_cast<double>(m) * kPow10d[exp10]
    : static_cast<double>(m) / kPow10d[-exp10];
  if ((std::bit_cast<uint64_t>(dv) & 0x1fffffffULL) == 0x10000000ULL)
    return false;
  out_val = static_cast<float>(neg ? -dv : dv);
  return true;
}

// Parse a comma/space/brace-delimited float list directly into `out`.
// On invalid tokens calls `on_invalid(token)`; returning false rolls back `out`.
template <typename OnInvalid>
inline bool
appendFloatList(std::string_view sv,
                std::vector<float> &out,
                OnInvalid &&on_invalid)
{
  const size_t start_off = out.size();
  const char *p = sv.data();
  const char *end = p + sv.size();
  while (p < end) {
    while (p < end && isFloatListDelim(*p))
      ++p;
    if (p >= end)
      break;
    const char *tok = p;
    float val = 0.0f;
    if (parseFloatClinger<true>(p, end, val))
      out.push_back(val);
    else {
      while (p < end && !isFloatListDelim(*p))
        ++p;
      std::string_view token(tok, static_cast<size_t>(p - tok));
      if (auto [value, ok] = stringFloat(token); ok)
        out.push_back(value);
      else if (!on_invalid(token)) {
        out.resize(start_off);
        return false;
      }
    }
  }
  return out.size() > start_off;
}

inline bool
appendFloatList(std::string_view sv,
                std::vector<float> &out)
{
  return appendFloatList(sv, out, [](std::string_view) noexcept {
    return false;
  });
}

} // namespace sta
