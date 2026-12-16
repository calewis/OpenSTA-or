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

#include "LibertyParser.hh"

#include <algorithm>
#include <array>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <memory>
#include <mutex>
#include <string>
#include <string_view>
#include <thread>
#include <utility>
#include <vector>
#include <zlib.h>

#include "ContainerHelpers.hh"
#include "Error.hh"
#include "Format.hh"
#include "LibertyAst.hh"
#include "LibertyBinaryCommon.hh"
#include "LibertyBinaryReader.hh"
#include "LibertyFloatParse.hh"
#include "Report.hh"
#include "StringUtil.hh"

namespace sta {

namespace {

void
warnDefineArgCount(Report *report,
                   std::string_view filename,
                   int line)
{
  report->fileWarn(24, filename, line,
                   "define does not have three arguments.");
}

enum LibertyCharMask : uint8_t {
  kCharAlpha = 1 << 0,      // A-Z, a-z
  kCharDigit = 1 << 1,      // 0-9
  kCharIdentCont = 1 << 2,  // A-Z, a-z, 0-9, '_'
  kCharTokenEnd = 1 << 3,   // punct | ws | '\n' | '\0'
  kCharQuoteStop = 1 << 4,  // '"', '\\', '\n', '\r', '\0'
  kCharTokenCont = 1 << 5,  // A-Z, a-z, 0-9, '_', '.', '-', '$'
  kCharSkipStop = 1 << 6,   // '\0', '\n', '"', '/', '{', '}', '(', ')'
};

constexpr std::array<uint8_t, 256> kLibertyCharLut = []() constexpr {
  std::array<uint8_t, 256> lut{};
  lut[0] = kCharTokenEnd | kCharQuoteStop | kCharSkipStop;
  for (unsigned char c : std::string_view(" \t,:;|(){}+*&!'="))
    lut[c] |= kCharTokenEnd;
  for (unsigned char c : std::string_view("\r\n"))
    lut[c] |= kCharTokenEnd | kCharQuoteStop;
  lut['"'] |= kCharQuoteStop;
  lut['\\'] |= kCharQuoteStop;
  for (int c = 'A'; c <= 'Z'; ++c)
    lut[c] |= kCharAlpha | kCharIdentCont | kCharTokenCont;
  for (int c = 'a'; c <= 'z'; ++c)
    lut[c] |= kCharAlpha | kCharIdentCont | kCharTokenCont;
  for (int c = '0'; c <= '9'; ++c)
    lut[c] |= kCharDigit | kCharIdentCont | kCharTokenCont;
  lut['_'] |= kCharIdentCont | kCharTokenCont;
  for (unsigned char c : std::string_view(".-$"))
    lut[c] |= kCharTokenCont;
  for (unsigned char c : std::string_view("\n\"/{}()"))
    lut[c] |= kCharSkipStop;
  return lut;
}();

constexpr size_t kLibertyChunkSize = 262144;

struct LibertyFileCloser
{
  void operator()(FILE *f) const noexcept
  {
    if (f)
      std::fclose(f);
  }
};

// Streaming zlib inflate with lazy 2-slot ping-pong background producer
// (started after primeFirstChunk so <256 KiB files pay zero thread overhead).
struct LibertyGzState
{
  std::unique_ptr<FILE, LibertyFileCloser> fp;
  z_stream zs{};
  bool raw_eof{false};
  bool gz_eof{false};
  bool gz_io_error{false};
  unsigned char in_buf[kLibertyChunkSize];

  std::vector<char> slot_buf[2];
  size_t slot_len[2]{0, 0};
  bool slot_ready[2]{false, false};
  size_t read_idx{0};
  size_t write_idx{0};
  std::mutex mu;
  std::condition_variable cv;
  bool stop{false};
  bool done{false};
  bool io_error{false};
  std::thread worker;

  ~LibertyGzState()
  {
    if (worker.joinable()) {
      {
        std::lock_guard<std::mutex> lk(mu);
        stop = true;
      }
      cv.notify_all();
      worker.join();
    }
    if (zs.state)
      inflateEnd(&zs);
  }

  void refillInput(uInt min_bytes)
  {
    while (zs.avail_in < min_bytes && !raw_eof) {
      if (zs.avail_in > 0 && zs.next_in != in_buf)
        std::memmove(in_buf, zs.next_in, zs.avail_in);
      zs.next_in = in_buf;
      const size_t got = std::fread(in_buf + zs.avail_in, 1,
                                    kLibertyChunkSize - zs.avail_in, fp.get());
      if (got == 0) {
        raw_eof = true;
        if (std::ferror(fp.get()))
          gz_io_error = true;
      }
      else
        zs.avail_in += static_cast<uInt>(got);
    }
  }

  size_t inflateInto(char *dst, size_t max_bytes)
  {
    size_t total = 0;
    while (total < max_bytes && !gz_eof) {
      refillInput(1);
      const uInt prev_in = zs.avail_in;
      const uInt out_avail = static_cast<uInt>(max_bytes - total);
      zs.next_out = reinterpret_cast<Bytef *>(dst + total);
      zs.avail_out = out_avail;
      const int ret = inflate(&zs, Z_NO_FLUSH);
      total += out_avail - zs.avail_out;

      const bool progressed = zs.avail_out != out_avail || zs.avail_in != prev_in;
      if ((ret == Z_OK || ret == Z_BUF_ERROR) && progressed)
        continue;

      if (ret == Z_STREAM_END) {
        // Handle concatenated RFC 1952 gzip members across chunk boundaries.
        refillInput(2);
        const bool has_next_member = zs.avail_in >= 2
          && zs.next_in[0] == 0x1f && zs.next_in[1] == 0x8b;
        if (!has_next_member) {
          gz_eof = true;
          break;
        }
        if (inflateReset(&zs) == Z_OK)
          continue;
      }

      gz_eof = true;
      gz_io_error = true;
    }
    return total;
  }

  void producerLoop()
  {
    do {
      {
        std::unique_lock<std::mutex> lk(mu);
        cv.wait(lk, [&] { return !slot_ready[write_idx] || stop; });
        if (stop)
          return;
      }
      const size_t n = inflateInto(slot_buf[write_idx].data(), kLibertyChunkSize);
      {
        std::lock_guard<std::mutex> lk(mu);
        if (n > 0) {
          slot_len[write_idx] = n;
          slot_ready[write_idx] = true;
          write_idx ^= 1;
        }
        if (gz_eof) {
          io_error = gz_io_error;
          done = true;
        }
      }
      cv.notify_one();
    } while (!gz_eof);
  }

  void ensureStarted()
  {
    if (!worker.joinable()) {
      slot_buf[0].resize(kLibertyChunkSize + 1);
      slot_buf[1].resize(kLibertyChunkSize + 1);
      worker = std::thread(&LibertyGzState::producerLoop, this);
    }
  }

  void readChunk(std::vector<char> &dst, size_t &dst_end,
                 bool &out_eof, bool &out_err)
  {
    ensureStarted();
    {
      std::unique_lock<std::mutex> lk(mu);
      cv.wait(lk, [&] { return slot_ready[read_idx] || done; });
      if (!slot_ready[read_idx]) {
        out_eof = true;
        out_err = out_err || io_error;
        return;
      }
    }
    const size_t n = slot_len[read_idx];
    if (dst_end == 0 && dst.size() == kLibertyChunkSize + 1) {
      dst.swap(slot_buf[read_idx]);
      dst_end = n;
    }
    else {
      if (dst.size() < dst_end + n + 1)
        dst.resize(dst_end + kLibertyChunkSize + 257);
      std::memcpy(dst.data() + dst_end, slot_buf[read_idx].data(), n);
      dst_end += n;
    }
    {
      std::lock_guard<std::mutex> lk(mu);
      slot_ready[read_idx] = false;
      read_idx ^= 1;
    }
    cv.notify_one();
  }
};

// Single-open buffered 256 KiB source supporting plain/gzip files and FIFOs.
struct LibertyByteSource
{
  std::unique_ptr<FILE, LibertyFileCloser> fp;
  std::unique_ptr<LibertyGzState> gz;
  std::vector<char> buf;
  size_t pos{0};
  size_t end{0};
  bool eof{false};
  bool io_error{false};

  void close()
  {
    gz.reset();
    fp.reset();
  }

  bool hasMagic(const char *magic, size_t len) const noexcept
  {
    return (end - pos) >= len && std::memcmp(buf.data() + pos, magic, len) == 0;
  }

  bool openFile(std::string_view path)
  {
    close();
    fp.reset(std::fopen(std::string(path).c_str(), "rb"));
    if (!fp)
      return false;

    buf.resize(kLibertyChunkSize + 1);
    const size_t n = std::fread(buf.data(), 1, kLibertyChunkSize, fp.get());
    const bool raw_eof = (n == 0)
      || (n < kLibertyChunkSize && (std::feof(fp.get()) || std::ferror(fp.get())));
    pos = 0;
    end = n;
    buf[end] = '\0';
    eof = raw_eof;
    io_error = std::ferror(fp.get()) != 0;
    if (!hasMagic("\x1f\x8b", 2))
      return true;

    auto st = std::make_unique<LibertyGzState>();
    if (inflateInit2(&st->zs, 16 + MAX_WBITS) != Z_OK) {
      st->zs.state = nullptr;
      close();
      return false;
    }
    st->fp = std::move(fp);
    std::memcpy(st->in_buf, buf.data(), n);
    st->raw_eof = raw_eof;
    st->zs.next_in = st->in_buf;
    st->zs.avail_in = static_cast<uInt>(n);
    gz = std::move(st);
    end = gz->inflateInto(buf.data(), kLibertyChunkSize);
    buf[end] = '\0';
    eof = gz->gz_eof;
    io_error = gz->gz_io_error;
    return true;
  }

  bool refill()
  {
    const size_t unread = end - pos;
    if (pos > 0 && unread > 0)
      std::memmove(buf.data(), buf.data() + pos, unread);
    pos = 0;
    end = unread;
    if (!eof) {
      if (gz)
        gz->readChunk(buf, end, eof, io_error);
      else {
        if (buf.size() - end - 1 < kLibertyChunkSize / 2)
          buf.resize(end + kLibertyChunkSize + 1);
        const size_t n = std::fread(buf.data() + end, 1,
                                    buf.size() - end - 1, fp.get());
        if (n == 0)
          eof = true;
        if (std::ferror(fp.get()))
          io_error = true;
        end += n;
      }
    }
    buf[end] = '\0';
    return end > unread;
  }

  std::vector<char> drainAndClose(std::string_view path)
  {
    std::vector<char> out;
    if (!io_error && eof) {
      buf.resize(end);
      out = std::move(buf);
    }
    else if (!io_error) {
      std::error_code ec;
      if (!gz && std::filesystem::is_regular_file(path, ec)) {
        const auto fsz = std::filesystem::file_size(path, ec);
        if (!ec && fsz > end && fsz <= out.max_size())
          out.reserve(static_cast<size_t>(fsz));
      }
      out.assign(buf.data(), buf.data() + end);
      while (!eof && !io_error) {
        size_t got = 0;
        if (gz) {
          got = gz->inflateInto(buf.data(), kLibertyChunkSize);
          eof = gz->gz_eof;
          io_error = gz->gz_io_error;
        }
        else {
          got = std::fread(buf.data(), 1, kLibertyChunkSize, fp.get());
          io_error = std::ferror(fp.get()) != 0;
          eof = got == 0 || std::feof(fp.get()) != 0;
        }
        if (got > 0 && !io_error)
          out.insert(out.end(), buf.data(), buf.data() + got);
      }
      if (io_error)
        std::vector<char>().swap(out);
    }
    close();
    std::vector<char>().swap(buf);
    return out;
  }
};

enum class LibertyTok : uint8_t { eof, keyword, string, float_val, punct };

using LibertyFilenameCallback = void (*)(void *, std::string_view);

class LibertyLexer
{
public:
  LibertyLexer(LibertyByteSource &&source, std::string_view filename,
               Report *report, void *cb_ctx,
               LibertyFilenameCallback on_filename_change) :
    src_(std::move(source)),
    filename_(filename),
    report_(report),
    cb_ctx_(cb_ctx),
    on_filename_change_(on_filename_change)
  {
    if (src_.gz && !src_.eof)
      src_.gz->ensureStarted();
    nextToken();
  }

  LibertyTok tok() const noexcept { return tok_; }
  int tokLine() const noexcept { return tok_line_; }
  char tokPunct() const noexcept { return tok_punct_; }
  float tokFloat() const noexcept { return tok_float_; }
  std::string_view tokSv() const noexcept { return tok_sv_; }
  const std::string &filename() const noexcept { return filename_; }

  [[noreturn]] void syntaxError(int err_line = -1) const
  {
    report_->fileError(164, filename_, err_line < 0 ? tok_line_ : err_line,
                       "syntax error");
    std::abort();
  }

  [[noreturn]] void scanError(const char *msg) const
  {
    report_->fileError(1866, filename_, line_, "{}", msg);
    std::abort();
  }

  void skipSemiOpt()
  {
    while (tok_ == LibertyTok::punct && tok_punct_ == ';')
      nextToken();
  }

  // Zero-refill check: true only when the next non-ws byte in src_.buf is
  // ',', ')', or '"', guaranteeing the next token is not '\'' or an expr op.
  bool nextNonWsInBufferIsSafeTableDelim() const noexcept
  {
    const char *base = src_.buf.data();
    for (size_t p = src_.pos; p < src_.end; ) {
      const char c = base[p];
      if (c == ' ' || c == '\t' || c == '\r' || c == '\n')
        ++p;
      else if (const size_t clen = lineContLen(base, p, src_.end); clen > 0)
        p += clen;
      else
        return c == ',' || c == ')' || c == '"';
    }
    return false;
  }

  // Raw byte-level skip for unsupported groups (ECSM/CCSN/compact-CCS/etc.).
  void skipBalancedGroupAfterOpenParen()
  {
    skipBalanced<'(', ')'>();
    skipTrivia();
    if (src_.pos < src_.end && src_.buf[src_.pos] == '{') {
      ++src_.pos;
      skipBalanced<'{', '}'>();
    }
    nextToken();
    skipSemiOpt();
  }

  void nextToken()
  {
    do {
      skipTrivia();
      tok_line_ = line_;
      if (src_.pos >= src_.end) {
        tok_ = LibertyTok::eof;
        tok_punct_ = 0;
        tok_sv_ = {};
        return;
      }
    } while (src_.buf[src_.pos] == 'i' && tryHandleIncludeFile());

    const unsigned char c = static_cast<unsigned char>(src_.buf[src_.pos]);
    if (c == '"') {
      scanQuotedString();
      return;
    }
    if (src_.end - src_.pos < 256 && !src_.eof)
      src_.refill();

    const uint8_t mask = kLibertyCharLut[c];
    if (mask & kCharAlpha) {
      const size_t off = scanWhileMask(1, kCharIdentCont);
      if (const size_t idx = src_.pos + off; idx < src_.end) {
        const unsigned char next = static_cast<unsigned char>(src_.buf[idx]);
        if ((kLibertyCharLut[next] & kCharTokenEnd)
            && next != '!' && next != ':') {
          setTokSv(LibertyTok::keyword, off);
          return;
        }
      }
      const size_t kw_len = isTokenEndAtOff(off) ? off : 0;
      const size_t str_len = std::max(matchPinBusHnameOff(), matchTokenOff());
      if (str_len > kw_len) {
        setTokSv(LibertyTok::string, str_len);
        return;
      }
      if (kw_len > 0) {
        setTokSv(LibertyTok::keyword, kw_len);
        return;
      }
    }
    else if ((mask & kCharDigit) || c == '.' || c == '+' || c == '-') {
      const size_t flen = matchFloatOff();
      if ((mask & kCharDigit) && (flen == 0 || peekByte(flen) == ':')) {
        if (const size_t tlen = matchTokenOff(); tlen > flen) {
          setTokSv(LibertyTok::string, tlen);
          return;
        }
      }
      if (flen > 0) {
        tok_float_ = parseFloatExact(src_.buf.data() + src_.pos, flen);
        src_.pos += flen;
        tok_ = LibertyTok::float_val;
        return;
      }
    }
    else if (c == '_' || c == '$') {
      const size_t pin_len = (c == '_') ? matchPinBusHnameOff() : 0;
      const size_t str_len = std::max(matchTokenOff(), pin_len);
      if (str_len > 0) {
        setTokSv(LibertyTok::string, str_len);
        return;
      }
    }
    else if (c == '%') {
      // BUS_STYLE: %s[%d] or %s<%d>.
      ensureFromTokenStart(0, 9);
      const char *base = src_.buf.data() + src_.pos;
      if (src_.end - src_.pos >= 6 && base[1] == 's'
          && (base[2] == '[' || base[2] == '<')
          && base[3] == '%' && base[4] == 'd'
          && (base[5] == ']' || base[5] == '>')
          && isTokenEndAtOff(6)) {
        setTokSv(LibertyTok::string, 6);
        return;
      }
    }

    tok_punct_ = static_cast<char>(c);
    ++src_.pos;
    tok_ = LibertyTok::punct;
  }

private:
  static size_t lineContLen(const char *base, size_t pos, size_t end) noexcept
  {
    if (pos < end && base[pos] == '\\') {
      if (pos + 1 < end && base[pos + 1] == '\n')
        return 2;
      if (pos + 2 < end && base[pos + 1] == '\r' && base[pos + 2] == '\n')
        return 3;
    }
    return 0;
  }

  template <uint8_t StopMask>
  static const char *scanUntilStop(const char *p, const char * /*end*/) noexcept
  {
    while (!(kLibertyCharLut[static_cast<unsigned char>(*p)] & StopMask))
      ++p;
    return p;
  }

  static float parseFloatExact(const char *start, size_t len) noexcept
  {
    std::string_view sv(start, len);
    if (sv.size() >= 2 && sv[0] == '+' && sv[1] != '+' && sv[1] != '-')
      sv.remove_prefix(1);
    const char *p = sv.data();
    float fast_val = 0.0f;
    if (parseFloatClinger<false>(p, p + sv.size(), fast_val))
      return fast_val;
    if (auto [value, ok] = stringFloat(sv); ok)
      return value;
    return std::strtof(std::string(start, len).c_str(), nullptr);
  }

  void setTokSv(LibertyTok t, size_t len) noexcept
  {
    tok_sv_ = {src_.buf.data() + src_.pos, len};
    src_.pos += len;
    tok_ = t;
  }

  bool popInclude()
  {
    if (!has_prev_)
      return false;
    src_.close();
    src_ = std::move(prev_src_);
    has_prev_ = false;
    filename_ = std::move(prev_filename_);
    if (on_filename_change_)
      on_filename_change_(cb_ctx_, filename_);
    return true;
  }

  bool refillOrPop(bool *popped = nullptr)
  {
    while (src_.pos >= src_.end) {
      if (!src_.eof && src_.refill())
        return true;
      if (src_.io_error)
        scanError("corrupt gzip stream");
      if (!popInclude())
        return false;
      if (popped)
        *popped = true;
    }
    return true;
  }

  bool ensureFromTokenStart(size_t off, size_t need = 1)
  {
    while (src_.end - src_.pos < off + need && !src_.eof && src_.refill()) {
    }
    return src_.end - src_.pos >= off + need;
  }

  int peekByte(size_t off)
  {
    if (src_.pos + off >= src_.end
        && (src_.eof || !ensureFromTokenStart(off, 1)))
      return -1;
    return static_cast<unsigned char>(src_.buf[src_.pos + off]);
  }

  size_t scanWhileMask(size_t off, uint8_t mask)
  {
    for (;;) {
      const char *base = src_.buf.data();
      size_t p = src_.pos + off;
      while (p < src_.end
             && (kLibertyCharLut[static_cast<unsigned char>(base[p])] & mask))
        ++p;
      off = p - src_.pos;
      if (p < src_.end || !ensureFromTokenStart(off, 1))
        return off;
    }
  }

  bool skipDigits(size_t &off, int &next_c)
  {
    const size_t start = off;
    off = scanWhileMask(off, kCharDigit);
    next_c = peekByte(off);
    return off > start;
  }

  bool isTokenEndAtOff(size_t off)
  {
    if (src_.pos + off + 3 > src_.end && !src_.eof)
      ensureFromTokenStart(off, 3);
    const size_t idx = src_.pos + off;
    if (idx >= src_.end)
      return true;
    const char *buf = src_.buf.data();
    return (kLibertyCharLut[static_cast<unsigned char>(buf[idx])]
            & kCharTokenEnd) != 0
      || lineContLen(buf, idx, src_.end) > 0;
  }

  template <char Open, char Close>
  void skipBalanced()
  {
    int depth = 1;
    while (depth > 0) {
      if (src_.pos >= src_.end && !refillOrPop())
        syntaxError(line_);
      const char *base = src_.buf.data();
      const char *p = base + src_.pos;
      const char *end = base + src_.end;
      for (;;) {
        p = scanUntilStop<kCharSkipStop>(p, end);
        if (p >= end) {
          src_.pos = src_.end;
          break;
        }
        const char c = *p++;
        if (c == '"') {
          p = scanUntilStop<kCharQuoteStop>(p, end);
          if (*p == '"')
            ++p;
          else {
            src_.pos = static_cast<size_t>(p - base);
            scanQuotedBody<false>();
            break;
          }
        }
        else if (c == '\n')
          ++line_;
        else if (c == Open)
          ++depth;
        else if (c == Close) {
          if (--depth == 0) {
            src_.pos = static_cast<size_t>(p - base);
            return;
          }
        }
        else if (c == '/' && (p == end || *p == '*')) {
          src_.pos = static_cast<size_t>(p - base);
          if (ensureFromTokenStart(0, 1) && src_.buf[src_.pos] == '*') {
            ++src_.pos;
            skipBlockComment();
          }
          break;
        }
      }
    }
  }

  void skipTrivia()
  {
    for (;;) {
      if (src_.pos >= src_.end && !refillOrPop())
        return;
      const char *base = src_.buf.data();
      const char *p = base + src_.pos;
      for (;; ++p) {
        while (*p == ' ' || *p == '\t')
          ++p;
        if (*p == '\n')
          ++line_;
        else if (*p != '\r')
          break;
      }
      src_.pos = static_cast<size_t>(p - base);
      if (src_.pos >= src_.end)
        continue;
      if (*p == '\\') {
        ensureFromTokenStart(0, 3);
        if (const size_t clen = lineContLen(src_.buf.data(), src_.pos, src_.end);
            clen > 0) {
          src_.pos += clen;
          ++line_;
          continue;
        }
      }
      else if (*p == '/' && ensureFromTokenStart(0, 2)
               && src_.buf[src_.pos + 1] == '*') {
        src_.pos += 2;
        skipBlockComment();
        continue;
      }
      return;
    }
  }

  void skipBlockComment()
  {
    bool trailing_star = false;
    for (;;) {
      bool popped = false;
      if (!refillOrPop(&popped))
        return;
      // Never pair '*' across an include_file boundary.
      if (popped)
        trailing_star = false;
      const std::string_view chunk(src_.buf.data() + src_.pos,
                                   src_.end - src_.pos);
      for (size_t i = chunk.find('/'); i != std::string_view::npos;
           i = chunk.find('/', i + 1)) {
        if ((i == 0) ? trailing_star : (chunk[i - 1] == '*')) {
          line_ += static_cast<int>(
              std::count(chunk.data(), chunk.data() + i, '\n'));
          src_.pos += i + 1;
          return;
        }
      }
      line_ += static_cast<int>(std::count(chunk.begin(), chunk.end(), '\n'));
      trailing_star = chunk.ends_with('*');
      src_.pos = src_.end;
    }
  }

  bool tryHandleIncludeFile()
  {
    auto unread = [&]() -> std::string_view {
      return {src_.buf.data() + src_.pos, src_.end - src_.pos};
    };
    constexpr std::string_view kInclude = "include_file";
    if (!ensureFromTokenStart(0, kInclude.size() + 1)
        || !unread().starts_with(kInclude))
      return false;

    size_t off = kInclude.size();
    int ch = peekByte(off);
    while (ch == ' ' || ch == '\t')
      ch = peekByte(++off);
    if (ch != '(')
      return false;

    const size_t arg_off = off + 1;
    for (size_t scan = arg_off;
         !src_.eof && unread().find('\n', scan) == std::string_view::npos;) {
      scan = unread().size();
      if (!src_.refill())
        break;
    }

    const std::string_view rest = unread().substr(arg_off);
    const std::string_view line = rest.substr(0, rest.find_first_of("\r\n"));
    const size_t close = line.rfind(')');
    if (close == std::string_view::npos || close == 0)
      return false;

    size_t after = std::min(line.find_first_not_of(" \t", close + 1),
                            line.size());
    if (after < line.size() && line[after] == ';')
      ++after;
    src_.pos += arg_off + after;

    std::string_view inc_file = line.substr(0, close);
    while (inc_file.starts_with(' '))
      inc_file.remove_prefix(1);
    while (inc_file.ends_with(' '))
      inc_file.remove_suffix(1);

    if (has_prev_)
      scanError("nested include_file's are not supported");

    LibertyByteSource inc_src;
    if (!inc_src.openFile(inc_file)) {
      report_->fileWarn(25, filename_, line_, "cannot open include file {}.",
                        inc_file);
      return true;
    }
    prev_filename_ = std::exchange(filename_, std::string(inc_file));
    prev_src_ = std::exchange(src_, std::move(inc_src));
    has_prev_ = true;
    if (on_filename_change_)
      on_filename_change_(cb_ctx_, filename_);
    return true;
  }

  size_t matchFloatOff()
  {
    size_t off = 0;
    int c = peekByte(off);
    if (c == '+' || c == '-')
      ++off;
    bool has_digits = skipDigits(off, c);
    if (c == '.') {
      ++off;
      has_digits |= skipDigits(off, c);
    }
    if (!has_digits)
      return 0;
    if (c == 'e' || c == 'E') {
      ++off;
      c = peekByte(off);
      if (c == '+' || c == '-')
        ++off;
      if (!skipDigits(off, c))
        return 0;
    }
    return isTokenEndAtOff(off) ? off : 0;
  }

  size_t matchIdentOff(size_t off)
  {
    const int c = peekByte(off);
    if (c < 0 || !((kLibertyCharLut[c] & kCharAlpha) || c == '_'))
      return 0;
    return scanWhileMask(off + 1, kCharIdentCont);
  }

  size_t matchBusSubOrRangeOff(size_t off, bool &is_range)
  {
    is_range = false;
    int c = peekByte(off);
    if (c != '[' && c != '<')
      return 0;
    size_t cur = off + 1;
    if (!skipDigits(cur, c))
      return 0;
    if (c == ':') {
      is_range = true;
      ++cur;
      if (!skipDigits(cur, c))
        return 0;
    }
    return (c == ']' || c == '>') ? cur + 1 : 0;
  }

  size_t matchPinBusHnameOff()
  {
    size_t best = 0;
    size_t off = 0;
    bool allow_bus = true;
    for (;;) {
      size_t end = matchIdentOff(off);
      if (end == 0)
        return best;
      if (peekByte(end) == '!') {
        // '!' is in TOKEN_END, so stopping before '!' is always valid.
        best = end;
        ++end;
      }
      if (isTokenEndAtOff(end))
        return end;  // TOKEN_END is disjoint from '[', '_', '/', and '.'.

      bool is_range = false;
      const size_t b = allow_bus ? matchBusSubOrRangeOff(end, is_range) : 0;
      if (b != 0) {
        if (isTokenEndAtOff(b))
          return b;
        if (peekByte(b) == '_') {
          off = b + 1;
          allow_bus = false;
          continue;
        }
        if (off == 0 && !is_range) {
          // 2D bus (e.g. a[0][1]) is standalone and top-level only.
          bool is_range2 = false;
          if (const size_t b2 = matchBusSubOrRangeOff(b, is_range2); b2 != 0)
            return isTokenEndAtOff(b2) ? b2 : best;
        }
        end = b;
      }

      const int sep = peekByte(end);
      if (sep != '/' && sep != '.')
        return best;
      off = end + 1;
      allow_bus = true;
    }
  }

  size_t matchTokenOff()
  {
    const size_t cur = scanWhileMask(1, kCharTokenCont);
    if (peekByte(cur) == ':') {
      const size_t q = scanWhileMask(cur + 1, kCharIdentCont);
      if (q > cur + 1 && isTokenEndAtOff(q))
        return q;
    }
    return isTokenEndAtOff(cur) ? cur : 0;
  }

  template <bool Capture>
  void scanQuotedBody()
  {
    auto emitAndAdvance = [&](size_t n) {
      const size_t start = src_.pos;
      src_.pos = start + n;
      if constexpr (Capture)
        tok_scratch_.append(src_.buf.data() + start, n);
    };
    for (;;) {
      if (src_.pos >= src_.end && (src_.eof || !src_.refill()))
        scanError(src_.io_error ? "corrupt gzip stream"
                                : "unterminated string constant");
      const char *run = src_.buf.data() + src_.pos;
      const char *end = src_.buf.data() + src_.end;
      const char *q = scanUntilStop<kCharQuoteStop>(run, end);
      if (q > run)
        emitAndAdvance(static_cast<size_t>(q - run));
      if (q >= end)
        continue;
      const char c = *q;
      if (c == '"') {
        ++src_.pos;
        return;
      }
      if (c == '\\') {
        ensureFromTokenStart(0, 3);
        if (src_.pos + 1 >= src_.end)
          scanError("unterminated string constant");
        const size_t clen = lineContLen(src_.buf.data(), src_.pos, src_.end);
        if (clen > 0) {
          src_.pos += clen;
          ++line_;
        }
        else
          emitAndAdvance(2);  // Preserve \. escapes verbatim.
      }
      else if (c == '\n' || c == '\r')
        scanError("unterminated string constant");
      else
        emitAndAdvance(1);  // Embedded '\0' stopped scanUntilStop before end.
    }
  }

  void scanQuotedString()
  {
    ++src_.pos;
    const char *base = src_.buf.data();
    const char *start = base + src_.pos;
    const char *p = scanUntilStop<kCharQuoteStop>(start, base + src_.end);
    const size_t len = static_cast<size_t>(p - start);
    src_.pos += len;
    if (*p == '"') {
      ++src_.pos;
      tok_sv_ = {start, len};
    }
    else {
      tok_scratch_.assign(start, len);
      scanQuotedBody<true>();
      tok_sv_ = tok_scratch_;
    }
    tok_ = LibertyTok::string;
  }

  LibertyByteSource src_;
  LibertyByteSource prev_src_;
  bool has_prev_{false};
  std::string filename_;
  std::string prev_filename_;
  Report *report_;
  void *cb_ctx_{nullptr};
  LibertyFilenameCallback on_filename_change_{nullptr};
  int line_{1};
  LibertyTok tok_{LibertyTok::eof};
  int tok_line_{1};
  char tok_punct_{0};
  float tok_float_{0.0f};
  std::string_view tok_sv_;
  std::string tok_scratch_;
};

struct LibertyValSeqDeleter
{
  void operator()(LibertyAttrValueSeq *seq) const noexcept
  {
    if (seq) {
      deleteContents(*seq);
      delete seq;
    }
  }
};

using LibertyValListPtr =
  std::unique_ptr<LibertyAttrValueSeq, LibertyValSeqDeleter>;

enum class TableFloatKind : uint8_t { none, table, index };

// Recursive-descent Liberty parser parameterized by non-virtual AST Sink.
template <typename Sink>
class LibertyRdParser
{
public:
  using GroupId = typename Sink::GroupId;
  using NameTok = typename Sink::NameTok;
  using ValList = typename Sink::ValList;

  LibertyRdParser(LibertyByteSource &&source, std::string_view filename,
                  Sink &&sink, Report *report) :
    sink_(std::move(sink)),
    lexer_(std::move(source), filename, report, &sink_,
           [](void *ctx, std::string_view fn) {
             static_cast<Sink *>(ctx)->onFilenameChange(fn);
           })
  {
  }

  void parse()
  {
    parseRootGroup();
    if (lexer_.tok() != LibertyTok::eof)
      lexer_.syntaxError();
  }

  LibertyLexer &lexer() noexcept { return lexer_; }

  static bool isExprOp(char c) noexcept
  {
    return c == '+' || c == '|' || c == '*' || c == '&'
      || c == '^' || c == '-' || c == '/';
  }

  bool isPunct(char c) const noexcept
  {
    return lexer_.tok() == LibertyTok::punct && lexer_.tokPunct() == c;
  }

  bool isExprCont() const noexcept
  {
    return lexer_.tok() == LibertyTok::punct
      && (lexer_.tokPunct() == '\'' || isExprOp(lexer_.tokPunct()));
  }

  void appendExprOps(std::string &out)
  {
    while (lexer_.tok() == LibertyTok::punct && isExprOp(lexer_.tokPunct())) {
      out.push_back(lexer_.tokPunct());
      lexer_.nextToken();
      appendExprTerm1(out);
    }
  }

  void appendExprTail(std::string &out)
  {
    if (isPunct('\'')) {
      out.push_back('\'');
      lexer_.nextToken();
    }
    appendExprOps(out);
  }

  void appendExpr(std::string &out)
  {
    appendExprTerm1(out);
    appendExprOps(out);
  }

private:
  void expectPunct(char c)
  {
    if (!isPunct(c))
      lexer_.syntaxError();
    lexer_.nextToken();
  }

  bool isAttrValueStart() const noexcept
  {
    const LibertyTok t = lexer_.tok();
    if (t == LibertyTok::string || t == LibertyTok::keyword
        || t == LibertyTok::float_val)
      return true;
    if (t == LibertyTok::punct) {
      const char p = lexer_.tokPunct();
      return p == '!' || p == '(' || p == '0' || p == '1';
    }
    return false;
  }

  void appendExprTerm(std::string &out)
  {
    const LibertyTok t = lexer_.tok();
    if (t == LibertyTok::string || t == LibertyTok::keyword) {
      out.append(lexer_.tokSv());
      lexer_.nextToken();
    }
    else if (t == LibertyTok::float_val) {
      out.append(sta::format("{}", lexer_.tokFloat()));
      lexer_.nextToken();
    }
    else if (t == LibertyTok::punct
             && (lexer_.tokPunct() == '0' || lexer_.tokPunct() == '1')) {
      out.push_back(lexer_.tokPunct());
      lexer_.nextToken();
    }
    else if (t == LibertyTok::punct && lexer_.tokPunct() == '(') {
      out.push_back('(');
      lexer_.nextToken();
      appendExpr(out);
      expectPunct(')');
      out.push_back(')');
    }
    else
      lexer_.syntaxError();
  }

  void appendExprTerm1(std::string &out)
  {
    if (isPunct('!')) {
      out.push_back('!');
      lexer_.nextToken();
      appendExprTerm(out);
    }
    else {
      appendExprTerm(out);
      if (isPunct('\'')) {
        out.push_back('\'');
        lexer_.nextToken();
      }
    }
  }

  ValList parseParenValues(TableFloatKind float_kind)
  {
    expectPunct('(');
    ValList vals{};
    if (!isPunct(')')) {
      for (;;) {
        sink_.appendVal(vals, sink_.parseAttrVal(*this, float_kind));
        if (isPunct(','))
          lexer_.nextToken();
        else if (!isAttrValueStart())
          break;
      }
    }
    expectPunct(')');
    return vals;
  }

  void parseGroupBody(GroupId gid, GroupId parent_id)
  {
    if (++group_depth_ > 256)
      lexer_.syntaxError();
    lexer_.nextToken();
    while (!isPunct('}'))
      parseStatement(gid);
    --group_depth_;
    sink_.endGroup(gid, parent_id);
    lexer_.nextToken();
    lexer_.skipSemiOpt();
  }

  void parseVariableTail(std::string_view var, int stmt_line)
  {
    expectPunct('=');
    if (lexer_.tok() != LibertyTok::float_val)
      lexer_.syntaxError();
    const float val = lexer_.tokFloat();
    lexer_.nextToken();
    lexer_.skipSemiOpt();
    sink_.onVariable(var, val, stmt_line);
  }

  void parseRootGroup()
  {
    if (lexer_.tok() != LibertyTok::keyword)
      lexer_.syntaxError();
    const int stmt_line = lexer_.tokLine();
    NameTok name = sink_.captureName(lexer_.tokSv(), false);
    lexer_.nextToken();
    ValList params = parseParenValues(TableFloatKind::none);
    if (!isPunct('{'))
      lexer_.syntaxError();
    GroupId gid = sink_.beginGroup(Sink::kNoGroup, std::move(name),
                                   std::move(params), stmt_line);
    parseGroupBody(gid, Sink::kNoGroup);
  }

  void parseStatement(GroupId parent_id)
  {
    const int stmt_line = lexer_.tokLine();
    if (lexer_.tok() == LibertyTok::string) {
      std::string var(lexer_.tokSv());
      lexer_.nextToken();
      parseVariableTail(var, stmt_line);
      return;
    }
    if (lexer_.tok() != LibertyTok::keyword)
      lexer_.syntaxError();

    NameTok name = sink_.captureName(lexer_.tokSv(), true);
    lexer_.nextToken();
    if (isPunct(':')) {
      lexer_.nextToken();
      auto val = sink_.parseAttrVal(*this, TableFloatKind::none);
      lexer_.skipSemiOpt();
      sink_.onSimpleAttr(parent_id, std::move(name), std::move(val), stmt_line);
    }
    else if (isPunct('(')) {
      if (sink_.shouldSkip(name))
        lexer_.skipBalancedGroupAfterOpenParen();
      else {
        ValList vals = parseParenValues(sink_.tableFloatKind(name));
        if (isPunct('{')) {
          GroupId gid = sink_.beginGroup(parent_id, std::move(name),
                                         std::move(vals), stmt_line);
          parseGroupBody(gid, parent_id);
        }
        else {
          lexer_.skipSemiOpt();
          sink_.onComplexAttr(parent_id, std::move(name), std::move(vals),
                              stmt_line, lexer_.filename());
        }
      }
    }
    else if (isPunct('='))
      parseVariableTail(sink_.nameAsSv(name), stmt_line);
    else
      lexer_.syntaxError();
  }

  // sink_ precedes lexer_ because lexer_'s ctor may fire onFilenameChange.
  Sink sink_;
  LibertyLexer lexer_;
  int group_depth_{0};
};

// Policy sink for classic LibertyGroup / LibertyGroupVisitor.
struct GroupAstSink
{
  using GroupId = int;
  using NameTok = std::string;
  using ValList = LibertyValListPtr;
  static constexpr GroupId kNoGroup = 0;

  LibertyParser *reader_;

  void onFilenameChange(std::string_view fn) { reader_->setFilename(fn); }
  NameTok captureName(std::string_view sv, bool) { return std::string(sv); }
  static constexpr bool shouldSkip(const NameTok &) noexcept { return false; }
  static constexpr TableFloatKind tableFloatKind(const NameTok &) noexcept
  {
    return TableFloatKind::none;
  }
  std::string_view nameAsSv(const NameTok &n) const noexcept { return n; }

  void appendVal(ValList &list, std::unique_ptr<LibertyAttrValue> v)
  {
    if (!list)
      list.reset(new LibertyAttrValueSeq);
    list->push_back(v.release());
  }

  template <typename Parser>
  std::unique_ptr<LibertyAttrValue> parseAttrVal(Parser &p, TableFloatKind)
  {
    std::string expr;
    p.appendExpr(expr);
    return std::unique_ptr<LibertyAttrValue>(
      reader_->makeAttrValueString(std::move(expr)));
  }

  GroupId beginGroup(GroupId, NameTok name, ValList params, int line)
  {
    reader_->groupBegin(std::move(name), params.release(), line);
    return kNoGroup;
  }
  void endGroup(GroupId, GroupId) { reader_->groupEnd(); }
  void onSimpleAttr(GroupId, NameTok name,
                    std::unique_ptr<LibertyAttrValue> val, int line)
  {
    reader_->makeSimpleAttr(std::move(name), val.release(), line);
  }
  void onComplexAttr(GroupId, NameTok name, ValList vals, int line,
                     std::string_view)
  {
    reader_->makeComplexAttr(std::move(name), vals.release(), line);
  }
  void onVariable(std::string_view var, float val, int line)
  {
    reader_->makeVariable(std::string(var), val, line);
  }
};

struct FlatAstNameTok
{
  LibertyKw kw{LibertyKw::unknown};
  AstStrSpan span;
  bool maybe_skip{false};
};

struct FlatAstIndexCacheSlot
{
  std::string raw;
  std::vector<float> vals;
};

// Direct-to-flat-arena sink (zero heap allocs per cell, direct float tables).
struct FlatAstSink
{
  using GroupId = uint32_t;
  using NameTok = FlatAstNameTok;
  using ValList = AstStrSpan;
  static constexpr GroupId kNoGroup = kAstNoIdx;

  LibertyAstArena &arena_;
  LibertyAstVisitor *visitor_;
  Report *report_;
  std::string skip_name_buf_;
  std::string expr_buf_;
  FlatAstIndexCacheSlot index_cache_[4];
  uint8_t index_order_[4]{0, 1, 2, 3};
  size_t index_cache_count_{0};

  FlatAstSink(LibertyAstArena &arena, LibertyAstVisitor *visitor,
              Report *report) :
    arena_(arena),
    visitor_(visitor),
    report_(report)
  {
    arena_.clearAll();
  }

  void onFilenameChange(std::string_view fn) { visitor_->setCurrentFilename(fn); }

  NameTok captureName(std::string_view sv, bool allow_skip)
  {
    const LibertyKw kw = lookupLibertyKw(sv);
    if (allow_skip && kw == LibertyKw::unknown && visitor_->shouldSkipGroup(sv)) {
      skip_name_buf_.assign(sv);
      return {kw, {}, true};
    }
    return {kw, arena_.pushString(sv), false};
  }

  bool shouldSkip(const NameTok &n) const noexcept { return n.maybe_skip; }

  static TableFloatKind tableFloatKind(const NameTok &n) noexcept
  {
    if (n.kw == LibertyKw::index_1 || n.kw == LibertyKw::index_2)
      return TableFloatKind::index;
    if (n.kw == LibertyKw::values || n.kw == LibertyKw::index_3)
      return TableFloatKind::table;
    return TableFloatKind::none;
  }

  std::string_view nameAsSv(const NameTok &n) const noexcept
  {
    return n.maybe_skip ? std::string_view(skip_name_buf_) : arena_.str(n.span);
  }

  bool appendIndexFloatList(std::string_view raw, std::vector<float> &fbuf)
  {
    auto promote = [&](size_t pos) noexcept -> uint8_t {
      const uint8_t slot = index_order_[pos];
      for (size_t j = pos; j > 0; --j)
        index_order_[j] = index_order_[j - 1];
      index_order_[0] = slot;
      return slot;
    };
    for (size_t pos = 0; pos < index_cache_count_; ++pos) {
      const FlatAstIndexCacheSlot &e = index_cache_[index_order_[pos]];
      if (e.raw == raw) {
        if (pos > 0)
          promote(pos);
        fbuf.insert(fbuf.end(), e.vals.data(), e.vals.data() + e.vals.size());
        return true;
      }
    }
    const size_t foff = fbuf.size();
    if (!appendFloatList(raw, fbuf))
      return false;
    if (raw.size() <= 4096) {
      const size_t pos = index_cache_count_ < 4 ? index_cache_count_++ : 3;
      FlatAstIndexCacheSlot &e = index_cache_[promote(pos)];
      e.raw.assign(raw);
      e.vals.assign(fbuf.data() + foff, fbuf.data() + fbuf.size());
    }
    return true;
  }

  void appendVal(ValList &list, AstVal v)
  {
    if (list.len == 0)
      list.off = static_cast<uint32_t>(arena_.vals().size());
    arena_.pushVal(v);
    ++list.len;
  }

  AstVal pushStrVal(std::string_view sv)
  {
    const AstStrSpan sp = arena_.pushString(sv);
    return {sp.off, sp.len, 0.0F, AstValKind::str};
  }

  template <typename Parser>
  AstVal parseAttrVal(Parser &p, TableFloatKind float_kind)
  {
    LibertyLexer &lex = p.lexer();
    if (lex.tok() == LibertyTok::float_val) {
      const float f = lex.tokFloat();
      lex.nextToken();
      if (!p.isExprCont())
        return {0, 0, f, AstValKind::f32};
      expr_buf_ = sta::format("{}", f);
      p.appendExprTail(expr_buf_);
      return pushStrVal(expr_buf_);
    }
    if (lex.tok() == LibertyTok::string || lex.tok() == LibertyTok::keyword) {
      if (float_kind != TableFloatKind::none && lex.tok() == LibertyTok::string) {
        const std::string_view raw = lex.tokSv();
        auto &fbuf = arena_.floatBuf();
        const uint32_t foff = static_cast<uint32_t>(fbuf.size());
        const bool ok = float_kind == TableFloatKind::index
          ? appendIndexFloatList(raw, fbuf)
          : appendFloatList(raw, fbuf);
        if (ok) {
          const uint32_t flen = static_cast<uint32_t>(fbuf.size()) - foff;
          if (!lex.nextNonWsInBufferIsSafeTableDelim())
            expr_buf_.assign(raw);
          lex.nextToken();
          if (!p.isExprCont())
            return {foff, flen, 0.0F, AstValKind::f32_seq};
          fbuf.resize(foff);
          p.appendExprTail(expr_buf_);
          return pushStrVal(expr_buf_);
        }
      }
      const AstStrSpan sp = arena_.pushString(lex.tokSv());
      lex.nextToken();
      if (!p.isExprCont()) {
        return sp.len == 0
          ? AstVal{0, 0, 0.0F, AstValKind::blib_f32}
          : AstVal{sp.off, sp.len, 0.0F, AstValKind::str};
      }
      expr_buf_.assign(arena_.str(sp));
      p.appendExprTail(expr_buf_);
      return pushStrVal(expr_buf_);
    }
    expr_buf_.clear();
    p.appendExpr(expr_buf_);
    return pushStrVal(expr_buf_);
  }

  GroupId beginGroup(GroupId parent_id, NameTok name, ValList params, int line)
  {
    const uint32_t gid = arena_.beginGroup(name.kw, name.span,
                                           params.off, params.len, line);
    if (parent_id == kAstNoIdx) {
      arena_.markLibraryHeader();
      visitor_->beginGroup(gid, parent_id);
    }
    return gid;
  }

  void endGroup(GroupId gid, GroupId parent_id)
  {
    if (parent_id != kAstNoIdx)
      arena_.attachChild(parent_id, gid);
    if (parent_id == 0 || parent_id == kAstNoIdx)
      visitor_->endGroup(gid, parent_id);
  }

  void onSimpleAttr(GroupId parent_id, NameTok name, AstVal val, int line)
  {
    const AstStrSpan span = name.maybe_skip ? arena_.pushString(skip_name_buf_)
                                            : name.span;
    arena_.addSimpleAttr(parent_id, name.kw, span, val, line);
  }

  void onComplexAttr(GroupId parent_id, NameTok name, ValList vals, int line,
                     std::string_view filename)
  {
    if (name.kw == LibertyKw::unknown && arena_.str(name.span) == "define") {
      if (vals.len != 3)
        warnDefineArgCount(report_, filename, line);
    }
    else
      arena_.addComplexAttr(parent_id, name.kw, name.span,
                            vals.off, vals.len, line);
  }

  void onVariable(std::string_view var, float val, int line)
  {
    visitor_->visitVariable(var, val, line);
  }
};

template <typename OnBinary, typename OnText>
void
parseLibertyDispatch(std::string_view filename,
                     OnBinary &&on_binary,
                     OnText &&on_text)
{
  LibertyByteSource src;
  if (!src.openFile(filename))
    throw FileNotReadable(filename);
  if (src.hasMagic(liberty_binary_magic, liberty_binary_magic_size)) {
    std::vector<char> buffer = src.drainAndClose(filename);
    on_binary(buffer.data(), buffer.size());
  }
  else
    on_text(std::move(src));
}

} // namespace

void
parseLibertyFile(std::string_view filename,
                 LibertyGroupVisitor *library_visitor,
                 Report *report)
{
  parseLibertyDispatch(
    filename,
    [&](const char *data, size_t size) {
      LibertyBinaryReader bin_reader(library_visitor, filename, report);
      bin_reader.read(data, size);
    },
    [&](LibertyByteSource &&src) {
      LibertyParser reader(filename, library_visitor, report);
      LibertyRdParser<GroupAstSink> parser(
        std::move(src), filename, GroupAstSink{&reader}, report);
      parser.parse();
    });
}

void
parseLibertyFileFlat(std::string_view filename,
                     LibertyAstArena &arena,
                     LibertyAstVisitor *visitor,
                     Report *report)
{
  parseLibertyDispatch(
    filename,
    [&](const char *data, size_t size) {
      LibertyBinaryReader::readIntoArena(data, size, filename, arena, visitor, report);
    },
    [&](LibertyByteSource &&src) {
      LibertyRdParser<FlatAstSink> parser(
        std::move(src), filename, FlatAstSink(arena, visitor, report), report);
      parser.parse();
    });
}

LibertyParser::LibertyParser(std::string_view filename,
                             LibertyGroupVisitor *library_visitor,
                             Report *report) :
  filename_(filename),
  group_visitor_(library_visitor),
  report_(report)
{
}

LibertyParser::~LibertyParser()
{
  deleteGroups();
}

void
LibertyParser::setFilename(std::string_view filename)
{
  filename_ = filename;
}

LibertyDefine *
LibertyParser::makeDefine(const LibertyAttrValueSeq *values,
                          int line)
{
  LibertyDefine *define = nullptr;
  if (values && values->size() == 3) {
    std::string &define_name = (*values)[0]->stringValue();
    const LibertyGroupType group_type = groupType((*values)[1]->stringValue());
    const LibertyAttrType value_type = attrValueType((*values)[2]->stringValue());
    define = new LibertyDefine(std::move(define_name), group_type, value_type, line);
    group()->addDefine(define);
  }
  else {
    warnDefineArgCount(report_, filename_, line);
  }

  if (values) {
    for (auto value : *values)
      delete value;
    delete values;
  }
  return define;
}

// The Liberty User Guide Version 2001.08 fails to define the strings
// used to define valid attribute types.  Beyond "string" these are
// guesses.
LibertyAttrType
LibertyParser::attrValueType(const std::string &value_type_name)
{
  if (value_type_name == "string")
    return LibertyAttrType::attr_string;
  else if (value_type_name == "integer")
    return LibertyAttrType::attr_int;
  else if (value_type_name == "float")
    return LibertyAttrType::attr_double;
  else if (value_type_name == "boolean")
    return LibertyAttrType::attr_boolean;
  else
    return LibertyAttrType::attr_unknown;
}

LibertyGroupType
LibertyParser::groupType(const std::string &group_type_name)
{
  if (group_type_name == "library")
    return LibertyGroupType::library;
  else if (group_type_name == "cell")
    return LibertyGroupType::cell;
  else if (group_type_name == "pin")
    return LibertyGroupType::pin;
  else if (group_type_name == "timing")
    return LibertyGroupType::timing;
  else
    return LibertyGroupType::unknown;
}

void
LibertyParser::groupBegin(std::string &&type,
                          LibertyAttrValueSeq *params,
                          int line)
{
  LibertyGroup *group = new LibertyGroup(std::move(type),
                                         params
                                         ? std::move(*params)
                                         : LibertyAttrValueSeq(),
                                         line);
  delete params;
  LibertyGroup *parent_group = group_stack_.empty() ? nullptr : group_stack_.back();
  group_visitor_->begin(group, parent_group);
  group_stack_.push_back(group);
}

LibertyGroup *
LibertyParser::groupEnd()
{
  LibertyGroup *group = this->group();
  group_stack_.pop_back();
  LibertyGroup *parent = group_stack_.empty() ? nullptr : group_stack_.back();
  if (parent)
    parent->addSubgroup(group);
  group_visitor_->end(group, parent);
  return group;
}

LibertyGroup *
LibertyParser::group()
{
  return group_stack_.back();
}

void
LibertyParser::deleteGroups()
{
  deleteContents(group_stack_);
}

// OpenROAD fork: binary liberty support.
LibertySimpleAttr *
LibertyParser::makeSimpleAttr(std::string &&name,
                              LibertyAttrValue *value,
                              int line)
{
  LibertySimpleAttr *attr = new LibertySimpleAttr(std::move(name),
                                                  std::move(*value), line);
  delete value;
  LibertyGroup *group = this->group();
  group->addAttr(attr);
  group_visitor_->visitAttr(attr);
  return attr;
}

// OpenROAD fork: binary liberty support.
LibertyComplexAttr *
LibertyParser::makeComplexAttr(std::string &&name,
                               LibertyAttrValueSeq *values,
                               int line)
{
  // "define" shares complex-attribute syntax; makeDefine adds it to the group.
  if (name == "define") {
    makeDefine(values, line);
    return nullptr;
  }

  auto *attr = new LibertyComplexAttr(
      std::move(name),
      values ? std::move(*values) : LibertyAttrValueSeq{},
      line);
  delete values;
  group()->addAttr(attr);
  group_visitor_->visitAttr(attr);
  return attr;
}

LibertyVariable *
LibertyParser::makeVariable(std::string &&var,
                            float value,
                            int line)
{
  LibertyVariable *variable = new LibertyVariable(std::move(var), value, line);
  LibertyGroup *group = this->group();
  group->addVariable(variable);
  group_visitor_->visitVariable(variable);
  return variable;
}

LibertyAttrValue *
LibertyParser::makeAttrValueString(std::string &&value)
{
  return new LibertyAttrValue(std::move(value));
}

LibertyAttrValue *
LibertyParser::makeAttrValueFloat(float value)
{
  return new LibertyAttrValue(value);
}

// ---- OpenROAD fork: binary liberty support (begin) ----
LibertyAttrValue *
LibertyParser::makeAttrValueFloatSeq(std::vector<float> &&values)
{
  return new LibertyAttrValue(std::move(values));
}
// ---- OpenROAD fork: binary liberty support (end) ----

////////////////////////////////////////////////////////////////

LibertyGroup::LibertyGroup(std::string type,
                           LibertyAttrValueSeq params,
                           int line) :
  type_(std::move(type)),
  params_(std::move(params)),
  line_(line)
{
}

LibertyGroup::~LibertyGroup() { clear(); }

void
LibertyGroup::clear()
{
  deleteContents(params_);
  deleteContents(simple_attr_map_);
  for (auto &attr : complex_attr_map_)
    deleteContents(attr.second);
  complex_attr_map_.clear();
  deleteContents(subgroups_);
  subgroup_map_.clear();
  deleteContents(define_map_);
  deleteContents(variables_);
}

bool
LibertyGroup::empty() const
{
  return subgroups_.empty() && simple_attr_map_.empty() && complex_attr_map_.empty()
      && define_map_.empty();
}

bool
LibertyGroup::oneGroupOnly() const
{
  return subgroups_.size() == 1 && simple_attr_map_.empty()
      && complex_attr_map_.empty() && define_map_.empty();
}

void
LibertyGroup::addSubgroup(LibertyGroup *subgroup)
{
  subgroups_.push_back(subgroup);
  subgroup_map_[subgroup->type()].push_back(subgroup);
}

void
LibertyGroup::deleteSubgroup(const LibertyGroup *subgroup)
{
  if (subgroup == subgroups_.back()) {
    subgroups_.pop_back();
    subgroup_map_[subgroup->type()].pop_back();
    delete subgroup;
  }
  else
    criticalError(1128, "LibertyAttrValue::floatValue() called on string");
}

void
LibertyGroup::addDefine(LibertyDefine *define)
{
  const std::string &define_name = define->name();
  LibertyDefine *prev_define = findKey(define_map_, define_name);
  if (prev_define) {
    define_map_.erase(define_name);
    delete prev_define;
  }
  define_map_[define_name] = define;
}

void
LibertyGroup::addAttr(LibertySimpleAttr *attr)
{
  // Only keep the most recent simple attribute value.
  const auto &it = simple_attr_map_.find(attr->name());
  if (it != simple_attr_map_.end())
    delete it->second;
  simple_attr_map_[attr->name()] = attr;
}

void
LibertyGroup::addAttr(LibertyComplexAttr *attr)
{
  complex_attr_map_[attr->name()].push_back(attr);
}

void
LibertyGroup::addVariable(LibertyVariable *var)
{
  variables_.push_back(var);
}

bool
LibertyGroup::hasFirstParam() const
{
  return !params_.empty();
}

const std::string &
LibertyGroup::firstParam() const
{
  LibertyAttrValue *value = params_[0];
  return value->stringValue();
}

bool
LibertyGroup::hasSecondParam() const
{
  return params_.size() >= 2;
}

const std::string &
LibertyGroup::secondParam() const
{
  LibertyAttrValue *value = params_[1];
  return value->stringValue();
}

const LibertyGroupSeq &
LibertyGroup::findSubgroups(std::string_view type) const
{
  auto it = subgroup_map_.find(type);
  if (it != subgroup_map_.end())
    return it->second;
  static const LibertyGroupSeq empty;
  return empty;
}

const LibertyGroup *
LibertyGroup::findSubgroup(std::string_view type) const
{
  const LibertyGroupSeq &groups = findSubgroups(type);
  if (!groups.empty())
    return groups[0];
  else
    return nullptr;
}

const LibertySimpleAttr *
LibertyGroup::findSimpleAttr(std::string_view attr_name) const
{
  return findStringKey(simple_attr_map_, attr_name);
}

const LibertyComplexAttrSeq &
LibertyGroup::findComplexAttrs(std::string_view attr_name) const
{
  auto it = complex_attr_map_.find(attr_name);
  if (it != complex_attr_map_.end())
    return it->second;
  static const LibertyComplexAttrSeq empty;
  return empty;
}

const LibertyComplexAttr *
LibertyGroup::findComplexAttr(std::string_view attr_name) const
{
  const LibertyComplexAttrSeq &attrs = findComplexAttrs(attr_name);
  if (!attrs.empty())
    return attrs[0];
  else
    return nullptr;
}

const std::string &
LibertyGroup::findAttrString(std::string_view attr_name) const
{
  const LibertySimpleAttr *attr = findSimpleAttr(attr_name);
  if (attr)
    return attr->value().stringValue();
  static const std::string null_string;
  return null_string;
}

void
LibertyGroup::findAttrFloat(std::string_view attr_name,
                            // Return values.
                            float &value,
                            bool &exists) const
{
  const LibertySimpleAttr *attr = findSimpleAttr(attr_name);
  if (attr) {
    const LibertyAttrValue &attr_value = attr->value();
    if (attr_value.isFloat()) {
      auto [value1, exists1] = attr_value.floatValue();
      value = value1;
      exists = exists1;
      return;
    }
    else {
      // Possibly quoted string float.
      const std::string &float_str = attr_value.stringValue();
      auto [value1, valid1] = stringFloat(float_str);
      value = value1;
      exists = valid1;
      return;
    }
  }
  exists = false;
}

void
LibertyGroup::findAttrInt(std::string_view attr_name,
                          // Return values.
                          int &value,
                          bool &exists) const
{
  const LibertySimpleAttr *attr = findSimpleAttr(attr_name);
  if (attr) {
    const LibertyAttrValue &attr_value = attr->value();
    if (attr_value.isFloat()) {
      auto [value1, exists1] = attr_value.floatValue();
      value = static_cast<int>(value1);
      exists = exists1;
      return;
    }
    else {
      const std::string &int_str = attr_value.stringValue();
      auto [value1, valid1] = stringLong(int_str);
      value = value1;
      exists = valid1;
      return;
    }
  }
  exists = false;
}

////////////////////////////////////////////////////////////////

LibertySimpleAttr::LibertySimpleAttr(std::string &&name,
                                     LibertyAttrValue value,
                                     int line) :
  name_(std::move(name)),
  line_(line),
  value_(std::move(value))
{
}

////////////////////////////////////////////////////////////////

LibertyComplexAttr::LibertyComplexAttr(std::string &&name,
                                       LibertyAttrValueSeq values,
                                       int line) :
  name_(std::move(name)),
  values_(std::move(values)),
  line_(line)
{
}

LibertyComplexAttr::~LibertyComplexAttr() { deleteContents(values_); }

const LibertyAttrValue *
LibertyComplexAttr::firstValue() const
{
  if (!values_.empty())
    return values_[0];
  else
    return nullptr;
}

////////////////////////////////////////////////////////////////

LibertyAttrValue::LibertyAttrValue(std::string &&value) :
  string_value_(std::move(value))
{
}

LibertyAttrValue::LibertyAttrValue(float value) :
  float_value_(value)
{
}

// ---- OpenROAD fork: binary liberty support (begin) ----
LibertyAttrValue::LibertyAttrValue(std::vector<float> &&values) :
  float_seq_(std::move(values))
{
}
// ---- OpenROAD fork: binary liberty support (end) ----

bool
LibertyAttrValue::isFloat() const
{
  // OpenROAD fork: binary liberty support.
  return string_value_.empty() && float_seq_.empty();
}

bool
LibertyAttrValue::isString() const
{
  return !string_value_.empty();
}

// ---- OpenROAD fork: binary liberty support (begin) ----
bool
LibertyAttrValue::isFloatSeq() const
{
  return !float_seq_.empty();
}
// ---- OpenROAD fork: binary liberty support (end) ----

std::pair<float, bool>
LibertyAttrValue::floatValue() const
{
  // OpenROAD fork: binary liberty support.
  if (isFloatSeq())
    return {0.0F, false};
  if (string_value_.empty())
    return {float_value_, true};
  else
    return stringFloat(string_value_);
}

////////////////////////////////////////////////////////////////

LibertyDefine::LibertyDefine(std::string &&name,
                             LibertyGroupType group_type,
                             LibertyAttrType value_type,
                             int line) :
  name_(std::move(name)),
  group_type_(group_type),
  value_type_(value_type),
  line_(line)
{
}

////////////////////////////////////////////////////////////////

LibertyVariable::LibertyVariable(std::string var,
                                 float value,
                                 int line) :
  var_(std::move(var)),
  value_(value),
  line_(line)
{
}

}  // namespace sta
