// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025-2026, The OpenROAD Authors

#include "LibertyBinaryReader.hh"

#include <cstring>
#include <limits>
#include <memory>
#include <string_view>
#include <vector>

#include "ContainerHelpers.hh"
#include "Error.hh"
#include "LibertyAst.hh"
#include "LibertyBinaryCommon.hh"
#include "LibertyParser.hh"
#include "Report.hh"
#include "util/gzstream.hh"

namespace sta {

namespace {

constexpr size_t min_header_size = 32;
constexpr size_t header_tail_size = 16;
constexpr size_t header_prefix_size = 64 * 1024;
constexpr size_t min_string_entry_size = 8;
constexpr size_t min_value_size = 5;
constexpr int max_group_depth = 1000;

void
corruptError(std::string_view filename, Report *report)
{
  report->error(1900, "{} is not a valid binary liberty file.", filename);
}

struct BlibStringEntry
{
  AstStrSpan span;
  LibertyKw kw;
  bool skip;
};

struct ClassicValSeqDeleter
{
  void operator()(LibertyAttrValueSeq *seq) const noexcept
  {
    if (seq) {
      deleteContents(*seq);
      delete seq;
    }
  }
};

struct SkipBlibSink
{
  using GroupId = int;
  using Val = int;
  using ValList = int;
  static constexpr GroupId kNoGroup = 0;

  static constexpr bool shouldSkip(GroupId, uint32_t) noexcept { return false; }
  static Val valString(uint32_t) noexcept { return 0; }
  static Val valFloat(float) noexcept { return 0; }
  static Val valFloatSeq(const char *, uint32_t) noexcept { return 0; }
  static ValList beginVals(uint32_t) noexcept { return 0; }
  static void pushVal(ValList &, Val) noexcept {}
  static GroupId beginGroup(GroupId, uint32_t, ValList, int) noexcept { return 0; }
  static void endGroup(GroupId, GroupId) noexcept {}
  static void onSimpleAttr(GroupId, uint32_t, Val, int) noexcept {}
  static void onComplexAttr(GroupId, uint32_t, ValList, int) noexcept {}
  static void onVariable(uint32_t, float, int) noexcept {}
};

struct ClassicBlibSink
{
  using GroupId = int;
  using Val = LibertyAttrValue *;
  using ValList = std::unique_ptr<LibertyAttrValueSeq, ClassicValSeqDeleter>;
  static constexpr GroupId kNoGroup = 0;

  LibertyParser &parser;
  const std::vector<std::string_view> &strings;

  static constexpr bool shouldSkip(GroupId, uint32_t) noexcept { return false; }
  Val valString(uint32_t idx)
  {
    return parser.makeAttrValueString(std::string(strings[idx]));
  }
  Val valFloat(float f) { return parser.makeAttrValueFloat(f); }
  Val valFloatSeq(const char *p, uint32_t count)
  {
    std::vector<float> seq(count);
    std::memcpy(seq.data(), p, static_cast<size_t>(count) * sizeof(float));
    return parser.makeAttrValueFloatSeq(std::move(seq));
  }
  ValList beginVals(uint32_t count)
  {
    if (count == 0)
      return nullptr;
    ValList list(new LibertyAttrValueSeq);
    list->reserve(count);
    return list;
  }
  void pushVal(ValList &list, Val v) { list->push_back(v); }
  GroupId beginGroup(GroupId, uint32_t type_id, ValList params, int line)
  {
    parser.groupBegin(std::string(strings[type_id]), params.release(), line);
    return kNoGroup;
  }
  void endGroup(GroupId, GroupId) { parser.groupEnd(); }
  void onSimpleAttr(GroupId, uint32_t nid, Val val, int line)
  {
    parser.makeSimpleAttr(std::string(strings[nid]), val, line);
  }
  void onComplexAttr(GroupId, uint32_t nid, ValList vals, int line)
  {
    parser.makeComplexAttr(std::string(strings[nid]), vals.release(), line);
  }
  void onVariable(uint32_t nid, float val, int line)
  {
    parser.makeVariable(std::string(strings[nid]), val, line);
  }
};

struct ArenaBlibSink
{
  using GroupId = uint32_t;
  using Val = AstVal;
  using ValList = AstStrSpan;
  static constexpr GroupId kNoGroup = kAstNoIdx;

  LibertyAstArena &arena;
  LibertyAstVisitor *visitor;
  const std::vector<BlibStringEntry> &entries;

  bool shouldSkip(GroupId parent_id, uint32_t type_id) const noexcept
  {
    return parent_id != kAstNoIdx && entries[type_id].skip;
  }
  Val valString(uint32_t idx) const noexcept
  {
    const AstStrSpan sp = entries[idx].span;
    return sp.len == 0 ? AstVal{0, 0, 0.0F, AstValKind::blib_f32}
                       : AstVal{sp.off, sp.len, 0.0F, AstValKind::str};
  }
  Val valFloat(float f) const noexcept { return {0, 0, f, AstValKind::blib_f32}; }
  Val valFloatSeq(const char *p, uint32_t count)
  {
    auto &fbuf = arena.floatBuf();
    const uint32_t off = static_cast<uint32_t>(fbuf.size());
    fbuf.resize(off + count);
    std::memcpy(fbuf.data() + off, p, static_cast<size_t>(count) * sizeof(float));
    return {off, count, 0.0F, AstValKind::f32_seq};
  }
  ValList beginVals(uint32_t) const noexcept
  {
    return {static_cast<uint32_t>(arena.vals().size()), 0};
  }
  void pushVal(ValList &list, Val v) { arena.pushVal(v); ++list.len; }
  GroupId beginGroup(GroupId parent_id, uint32_t type_id, ValList params, int line)
  {
    const BlibStringEntry &e = entries[type_id];
    const uint32_t gid = arena.beginGroup(e.kw, e.span, params.off, params.len, line);
    if (parent_id == kAstNoIdx) {
      arena.markLibraryHeader();
      visitor->beginGroup(gid, parent_id);
    }
    return gid;
  }
  void endGroup(GroupId gid, GroupId parent_id)
  {
    if (parent_id != kAstNoIdx)
      arena.attachChild(parent_id, gid);
    if (parent_id == 0 || parent_id == kAstNoIdx)
      visitor->endGroup(gid, parent_id);
  }
  void onSimpleAttr(GroupId gid, uint32_t nid, Val val, int line)
  {
    const BlibStringEntry &e = entries[nid];
    arena.addSimpleAttr(gid, e.kw, e.span, val, line);
  }
  void onComplexAttr(GroupId gid, uint32_t nid, ValList vals, int line)
  {
    const BlibStringEntry &e = entries[nid];
    arena.addComplexAttr(gid, e.kw, e.span, vals.off, vals.len, line);
  }
  void onVariable(uint32_t nid, float val, int line)
  {
    visitor->visitVariable(arena.str(entries[nid].span), val, line);
  }
};

struct BlibDecoder
{
  BinaryCursor cursor;
  std::string_view filename;
  Report *report;
  std::vector<std::string_view> strings;
  size_t total_str_bytes{0};
  int group_depth{0};
  int last_line{0};

  BlibDecoder(const char *data, size_t size,
              std::string_view fn, Report *rep) :
    cursor(data, data ? size : 0),
    filename(fn),
    report(rep)
  {
    if (!data || size < min_header_size)
      corrupt();
    LibertyBinaryHeader header;
    const uint64_t str_off =
      LibertyBinaryReader::readHeader(cursor, header, filename, report);
    if (str_off < cursor.offset() || !cursor.inBounds(str_off))
      corrupt();
    const size_t body_off = cursor.offset();
    cursor.seek(str_off);
    readStringTable();
    if (cursor.remaining() != 0)
      corrupt();
    cursor = BinaryCursor(data + body_off, str_off - body_off);
  }

  void corrupt() const { corruptError(filename, report); }
  void require(size_t bytes) const { if (cursor.remaining() < bytes) corrupt(); }

  uint32_t readUInt32() { require(4); return cursor.readU32(); }

  uint32_t readValueCount()
  {
    const uint32_t count = readUInt32();
    if (count > cursor.remaining() / min_value_size)
      corrupt();
    return count;
  }

  uint32_t readVarintSlow(uint8_t first_byte)
  {
    uint32_t val = static_cast<uint32_t>(first_byte & 0x7f);
    for (int shift = 7; shift < 32; shift += 7) {
      require(1);
      const uint8_t byte = cursor.readU8();
      val |= static_cast<uint32_t>(byte & 0x7f) << shift;
      if ((byte & 0x80) == 0)
        return val;
    }
    corrupt();
    return 0;
  }

  int readLine()
  {
    require(1);
    const uint8_t byte = cursor.readU8();
    const uint32_t val = (byte < 0x80) ? byte : readVarintSlow(byte);
    last_line = static_cast<int>(
      static_cast<uint32_t>(last_line) + static_cast<uint32_t>(zigzagDecode(val)));
    return last_line;
  }

  uint32_t readStringIdx()
  {
    require(4);
    const uint32_t index = cursor.readU32();
    if (index >= strings.size())
      corrupt();
    return index;
  }

  uint32_t readStringId()
  {
    require(5);
    if (static_cast<LibertyBinaryValueType>(cursor.readU8())
        != LibertyBinaryValueType::value_string)
      corrupt();
    return readStringIdx();
  }

  float readFloat()
  {
    require(5);
    if (static_cast<LibertyBinaryValueType>(cursor.readU8())
        != LibertyBinaryValueType::value_float)
      corrupt();
    return cursor.readFloat();
  }

  void readStringTable()
  {
    const uint32_t size = readUInt32();
    if (size > cursor.remaining() / min_string_entry_size)
      corrupt();
    strings.assign(size, {});
    for (uint32_t i = 0; i < size; ++i) {
      const uint32_t len = readUInt32();
      require(len);
      const std::string_view str(cursor.current(), len);
      cursor.skip(len);
      std::string_view &slot = strings[readStringIdx()];
      if (slot.data() != nullptr)
        corrupt();
      slot = str;
      total_str_bytes += len;
    }
  }

  template <typename Sink>
  typename Sink::Val decodeVal(Sink &sink)
  {
    require(min_value_size);
    const auto vt = static_cast<LibertyBinaryValueType>(cursor.readU8());
    if (vt == LibertyBinaryValueType::value_string)
      return sink.valString(readStringIdx());
    if (vt == LibertyBinaryValueType::value_float)
      return sink.valFloat(cursor.readFloat());
    if (vt == LibertyBinaryValueType::value_float_seq) {
      const uint32_t count = cursor.readU32();
      if (count == 0 || count > cursor.remaining() / sizeof(float))
        corrupt();
      const char *ptr = cursor.current();
      cursor.skip(static_cast<size_t>(count) * sizeof(float));
      return sink.valFloatSeq(ptr, count);
    }
    corrupt();
    return {};
  }

  template <typename Sink>
  typename Sink::ValList decodeVals(Sink &sink, uint32_t count)
  {
    auto vals = sink.beginVals(count);
    for (uint32_t i = 0; i < count; ++i)
      sink.pushVal(vals, decodeVal(sink));
    return vals;
  }

  template <typename Sink>
  void decodeBody(Sink &sink, typename Sink::GroupId gid)
  {
    for (;;) {
      require(1);
      const auto tag = static_cast<LibertyBinaryTag>(cursor.readU8());
      if (tag == LibertyBinaryTag::group_end)
        return;
      if (tag == LibertyBinaryTag::group_begin) {
        decodeGroup(sink, gid);
        continue;
      }
      // Non-group tags share (line, name); unknown tags still call corrupt().
      const int line = readLine();
      const uint32_t nid = readStringId();
      if (tag == LibertyBinaryTag::attr_simple) {
        if (readUInt32() != 1)
          corrupt();
        sink.onSimpleAttr(gid, nid, decodeVal(sink), line);
      }
      else if (tag == LibertyBinaryTag::attr_complex)
        sink.onComplexAttr(gid, nid, decodeVals(sink, readValueCount()), line);
      else if (tag == LibertyBinaryTag::variable)
        sink.onVariable(nid, readFloat(), line);
      else
        corrupt();
    }
  }

  template <typename Sink>
  void decodeGroup(Sink &sink, typename Sink::GroupId parent_id)
  {
    if (++group_depth > max_group_depth)
      corrupt();
    const int line = readLine();
    const uint32_t type_id = readStringId();
    const uint32_t pcount = readValueCount();
    if (sink.shouldSkip(parent_id, type_id)) {
      SkipBlibSink skip;
      (void)decodeVals(skip, pcount);
      decodeBody(skip, SkipBlibSink::kNoGroup);
    }
    else {
      auto params = decodeVals(sink, pcount);
      auto gid = sink.beginGroup(parent_id, type_id, std::move(params), line);
      decodeBody(sink, gid);
      sink.endGroup(gid, parent_id);
    }
    --group_depth;
  }

  template <typename Sink>
  void decodeRoot(Sink &sink)
  {
    require(1);
    if (static_cast<LibertyBinaryTag>(cursor.readU8())
        != LibertyBinaryTag::group_begin)
      corrupt();
    decodeGroup(sink, Sink::kNoGroup);
    require(1);
    if (static_cast<LibertyBinaryTag>(cursor.readU8())
          != LibertyBinaryTag::eof
        || cursor.remaining() != 0)
      corrupt();
  }
};

} // namespace

LibertyBinaryReader::LibertyBinaryReader(LibertyGroupVisitor *visitor,
                                         std::string_view filename,
                                         Report *report) :
  visitor_(visitor),
  filename_(filename),
  report_(report)
{
}

void
LibertyBinaryReader::read(const char *data,
                          size_t size)
{
  LibertyParser parser(filename_, visitor_, report_);
  BlibDecoder dec(data, size, filename_, report_);
  ClassicBlibSink sink{parser, dec.strings};
  dec.decodeRoot(sink);
}

void
LibertyBinaryReader::readIntoArena(const char *data,
                                   size_t size,
                                   std::string_view filename,
                                   LibertyAstArena &arena,
                                   LibertyAstVisitor *visitor,
                                   Report *report)
{
  BlibDecoder dec(data, size, filename, report);
  arena.clearAll();

  // Pre-push unique string table once before markLibraryHeader() so cell
  // decode does O(1) span lookup with zero copies and survives resetToLibrary().
  if (dec.total_str_bytes > std::numeric_limits<uint32_t>::max())
    dec.corrupt();
  arena.reserveStrings(dec.total_str_bytes);

  std::vector<BlibStringEntry> entries(dec.strings.size());
  for (size_t i = 0; i < dec.strings.size(); ++i) {
    const std::string_view s = dec.strings[i];
    entries[i] = {
      arena.pushString(s),
      lookupLibertyKw(s),
      visitor->shouldSkipGroup(s),
    };
  }

  ArenaBlibSink sink{arena, visitor, entries};
  dec.decodeRoot(sink);
}

uint64_t
LibertyBinaryReader::readHeader(BinaryCursor &cursor,
                                LibertyBinaryHeader &header,
                                std::string_view filename,
                                Report *report)
{
  if (cursor.remaining() < min_header_size
      || std::string_view(cursor.current(), liberty_binary_magic_size)
           != liberty_binary_magic)
    corruptError(filename, report);
  cursor.skip(liberty_binary_magic_size);

  header.version = cursor.readU32();
  if (header.version != liberty_binary_version)
    report->error(1902, "{} is binary liberty version {}; "
                        "this build reads version {}. "
                        "Regenerate it with write_liberty_binary.",
                  filename, header.version, liberty_binary_version);

  const uint32_t path_length = cursor.readU32();
  if (cursor.remaining() < static_cast<uint64_t>(path_length) + header_tail_size)
    corruptError(filename, report);
  header.source_filename.assign(cursor.current(), path_length);
  cursor.skip(path_length);
  header.source_hash = cursor.readU64();
  return cursor.readU64();
}

LibertyBinaryHeader
readLibertyBinaryHeader(const char *filename,
                        Report *report)
{
  gzstream::igzstream stream(filename);
  if (!stream.is_open())
    throw FileNotReadable(filename);
  std::vector<char> buffer(header_prefix_size);
  stream.read(buffer.data(), buffer.size());
  BinaryCursor cursor(buffer.data(), stream.gcount());
  LibertyBinaryHeader header;
  LibertyBinaryReader::readHeader(cursor, header, filename, report);
  return header;
}

} // namespace sta
