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

#include "LibExprReader.hh"

#include <cstdlib>
#include <memory>
#include <string_view>
#include <utility>

#include "FuncExpr.hh"
#include "Report.hh"

namespace sta {

// Defined in LibertyReader.cc.
LibertyPort *
libertyReaderFindPort(const LibertyCell *cell,
                      std::string_view port_name);

static constexpr bool
isPortStart(unsigned char c) noexcept
{
  return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
}

static constexpr bool
isPortCont(unsigned char c) noexcept
{
  return isPortStart(c) || (c >= '0' && c <= '9')
    || c == '.' || c == '[' || c == ']';
}

using LibExprPtr = std::unique_ptr<FuncExpr>;

struct LibExprParser
{
  // Raw ASCII byte values represent themselves; sentinels sit outside [0, 255].
  static constexpr int kEof = -1;
  static constexpr int kPort = 256;
  static constexpr int kInvalid = 257;

  static std::pair<int, FuncExpr::Op> binaryOp(int tok)
  {
    switch (tok) {
    case '+': case '|': return {1, FuncExpr::Op::or_};
    case '*': case '&': return {2, FuncExpr::Op::and_};
    case '^':           return {3, FuncExpr::Op::xor_};
    case kPort: case '0': case '1': case '(': case '!':
      return {4, FuncExpr::Op::and_};
    default:            return {0, FuncExpr::Op::and_};
    }
  }

  LibExprPtr makeNode(FuncExpr::Op op,
                      FuncExpr *left = nullptr,
                      FuncExpr *right = nullptr,
                      LibertyPort *port = nullptr)
  {
    return LibExprPtr(new FuncExpr(op, left, right, port));
  }

  [[noreturn]] void syntaxError() const
  {
    report_->error(1131, "{} line {}, {} syntax error.",
                   filename_, line_, attr_name_);
    std::abort();
  }

  void advance()
  {
    const char *p = p_;
    while (p < end_) {
      if (*p == ' ' || *p == '\t' || *p == '\r')
        ++p;
      else if (*p == '\\' && end_ - p >= 2 && p[1] == '\n')
        p += 2;
      else if (*p == '\\' && end_ - p >= 3 && p[1] == '\r' && p[2] == '\n')
        p += 3;
      else
        break;
    }

    if (p == end_)
      tok_ = kEof;
    else if (isPortStart(static_cast<unsigned char>(*p))) {
      const char *start = p++;
      while (p < end_ && isPortCont(static_cast<unsigned char>(*p)))
        ++p;
      tok_text_ = {start, static_cast<size_t>(p - start)};
      tok_ = kPort;
    }
    else if (*p == '\\' && end_ - p >= 2 && p[1] == '"') {
      p += 2;
      std::string_view rest(p, static_cast<size_t>(end_ - p));
      if (size_t close = rest.find("\\\""); close != std::string_view::npos) {
        tok_text_ = rest.substr(0, close);
        p += close + 2;
        tok_ = kPort;
      }
      else {
        p = end_;
        tok_ = kInvalid;
      }
    }
    else
      tok_ = static_cast<unsigned char>(*p++);
    p_ = p;
  }

  // Precedence-climbing parser (lowest to highest):
  //   1: + |   2: * &   3: ^   4: implicit AND   5: !term / term'   6: terminal
  LibExprPtr parseExpr(int min_prec = 1)
  {
    LibExprPtr lhs = parseTerminalExpr();
    for (auto bin = binaryOp(tok_); bin.first >= min_prec; bin = binaryOp(tok_)) {
      if (bin.first < 4)
        advance();
      LibExprPtr rhs = parseExpr(bin.first + 1);
      lhs = (lhs && rhs) ? makeNode(bin.second, lhs.release(), rhs.release()) : nullptr;
    }
    return lhs;
  }

  LibExprPtr parseTerminalExpr()
  {
    bool neg = (tok_ == '!');
    if (neg)
      advance();
    LibExprPtr term = parseTerminal();
    if (!neg && tok_ == '\'') {
      advance();
      neg = true;
    }
    return (neg && term) ? makeNode(FuncExpr::Op::not_, term.release()) : std::move(term);
  }

  LibExprPtr parseTerminal()
  {
    if (tok_ == kPort) {
      std::string_view port_name = tok_text_;
      advance();
      if (LibertyPort *port = libertyReaderFindPort(cell_, port_name))
        return makeNode(FuncExpr::Op::port, nullptr, nullptr, port);
      report_->warn(1130, "{} line {}, {} references unknown port {}.",
                    filename_, line_, attr_name_, port_name);
      return nullptr;
    }
    if (tok_ == '0' || tok_ == '1') {
      FuncExpr::Op op = (tok_ == '1') ? FuncExpr::Op::one : FuncExpr::Op::zero;
      advance();
      return makeNode(op);
    }
    if (tok_ == '(') {
      advance();
      LibExprPtr inner = parseExpr();
      if (tok_ != ')')
        syntaxError();
      advance();
      return inner;
    }
    syntaxError();
  }

  FuncExpr *parse()
  {
    if (p_ == end_)
      return nullptr;
    advance();
    LibExprPtr expr = parseExpr();
    if (tok_ == ';')
      advance();
    if (tok_ != kEof)
      syntaxError();
    return expr.release();
  }

  const char *p_;
  const char *end_;
  const LibertyCell *cell_;
  Report *report_;
  std::string_view filename_;
  int line_;
  std::string_view attr_name_;
  int tok_{kEof};
  std::string_view tok_text_{};
};

FuncExpr *
parseFuncExpr(std::string_view func,
              const LibertyCell *cell,
              std::string_view filename,
              int line,
              std::string_view attr_name,
              Report *report)
{
  LibExprParser parser{func.data(), func.data() + func.size(),
                       cell, report, filename, line, attr_name};
  return parser.parse();
}

} // namespace sta
