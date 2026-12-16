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
// Altered source versions must be plainly marked as such, and must not be
// misrepresented as being the original software.
// 
// This notice may not be removed or altered from any source distribution.

#include "StringUtil.hh"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <charconv>
#include <cstdlib>
#include <system_error>

namespace sta {

bool
isDigits(const char *str)
{
  for (const char *s = str; *s; s++) {
    if (!isdigit(*s))
      return false;
  }
  return true;
}

bool
isDigits(std::string_view str)
{
  for (char ch : str) {
    if (!isdigit(ch))
      return false;
  }
  return true;
}

// Wrapper for the absurdly named std::from_chars.
template <typename Float>
static std::pair<Float, bool>
stringFloatImpl(std::string_view str)
{
  if constexpr (requires(const char *p, Float &v) { std::from_chars(p, p, v); }) {
    Float value = 0;
    const char *end = str.data() + str.size();
    const auto [ptr, ec] = std::from_chars(str.data(), end, value);
    if (ec == std::errc() && ptr == end)
      return {value, true};
  }
  else if (!str.empty()) {
    // macOS 15.xx and earlier clang lack float std::from_chars.
    const std::string tmp(str);
    char *ptr = nullptr;
    errno = 0;
    const Float value = strtof(tmp.c_str(), &ptr);
    if (errno == 0 && ptr == tmp.c_str() + tmp.size())
      return {value, true};
  }
  return {Float(0), false};
}

std::pair<float, bool>
stringFloat(std::string_view str)
{
  return stringFloatImpl<float>(str);
}

std::pair<int64_t, bool>
stringLong(std::string_view str,
           int base)
{
  int64_t value = 0;
  const char *end = str.data() + str.size();
  auto [ptr, ec] = std::from_chars(str.data(), end, value, base);
  if (ec == std::errc() && ptr == end)
    return {value, true};
  else
    return {0LL, false};
}

void
trimRight(std::string &str)
{
  str.erase(str.find_last_not_of(' ') + 1);
}

void
trimLeft(std::string &str)
{
  str.erase(0, str.find_first_not_of(' '));
}

void
trim(std::string &str)
{
  trimLeft(str);
  trimRight(str);
}

StringSeq
parseTokens(std::string_view text,
            std::string_view delims)
{
  StringSeq tokens;
  size_t start = text.find_first_not_of(delims);
  while (start != std::string_view::npos) {
    size_t end = std::min(text.find_first_of(delims, start), text.size());
    tokens.emplace_back(text.substr(start, end - start));
    start = text.find_first_not_of(delims, end);
  }
  return tokens;
}

} // namespace sta
