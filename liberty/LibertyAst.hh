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

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <deque>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "Format.hh"
#include "StringUtil.hh"

namespace sta {

class Report;

static constexpr uint32_t kAstNoIdx = 0xffffffffU;

// Hot Liberty groups and attributes (1-pass enum dispatch); cold names fall
// back to string_view comparison.
#define STA_LIBERTY_KW_LIST(X) \
  X(library) X(cell) X(scaled_cell) \
  X(pin) X(bus) X(bundle) X(pg_pin) \
  X(timing) X(internal_power) X(leakage_power) \
  X(cell_rise) X(cell_fall) X(rise_transition) X(fall_transition) \
  X(rise_constraint) X(fall_constraint) X(retaining_rise) X(retaining_fall) \
  X(retain_rise_slew) X(retain_fall_slew) \
  X(output_current_rise) X(output_current_fall) X(vector) \
  X(rise_power) X(fall_power) X(power) \
  X(values) X(index_1) X(index_2) X(index_3) X(mode) \
  X(reference_time) X(sigma_type) X(related_pin) X(related_bus_pins) \
  X(related_output_pin) X(related_pg_pin) X(timing_sense) X(timing_type) \
  X(when) X(sdf_cond) X(sdf_cond_start) X(sdf_cond_end) X(ocv_arc_depth) \
  X(direction) X(value)

enum class LibertyKw : uint16_t {
  unknown = 0,
#define STA_KW_ENUM(name) name,
  STA_LIBERTY_KW_LIST(STA_KW_ENUM)
#undef STA_KW_ENUM
};

inline constexpr std::array kLibertyKwNames{
  std::string_view{},
#define STA_KW_NAME(name) std::string_view{#name},
  STA_LIBERTY_KW_LIST(STA_KW_NAME)
#undef STA_KW_NAME
};

#undef STA_LIBERTY_KW_LIST

static_assert(kLibertyKwNames.size() <= 255, "LibertyKw exceeds uint8_t table");

inline constexpr uint32_t
libertyKwHash(std::string_view s) noexcept
{
  auto b = [s](size_t i) noexcept -> uint32_t {
    return static_cast<unsigned char>(s[i]);
  };
  const size_t n = s.size();
  uint32_t h = static_cast<uint32_t>(n) * 0x9e3779b1U;
  h ^= b(0) | (b(n - 1) << 8) | (b(n >> 1) << 16) | (b(n >> 2) << 24);
  h = (h ^ (h >> 15)) * 0x85ebca6bU;
  return h ^ (h >> 16);
}

inline constexpr size_t kLibertyKwTableSize = 256;
inline constexpr auto kLibertyKwTable = []() constexpr {
  std::array<uint8_t, kLibertyKwTableSize> tbl{};
  for (size_t i = 1; i < kLibertyKwNames.size(); ++i) {
    size_t slot = libertyKwHash(kLibertyKwNames[i]) & (kLibertyKwTableSize - 1);
    while (tbl[slot] != 0)
      slot = (slot + 1) & (kLibertyKwTableSize - 1);
    tbl[slot] = static_cast<uint8_t>(i);
  }
  return tbl;
}();

inline constexpr LibertyKw
lookupLibertyKw(std::string_view s) noexcept
{
  if (s.empty())
    return LibertyKw::unknown;
  size_t slot = libertyKwHash(s) & (kLibertyKwTableSize - 1);
  for (uint8_t idx = kLibertyKwTable[slot]; idx != 0;
       slot = (slot + 1) & (kLibertyKwTableSize - 1),
       idx = kLibertyKwTable[slot]) {
    if (kLibertyKwNames[idx] == s)
      return static_cast<LibertyKw>(idx);
  }
  return LibertyKw::unknown;
}

struct AstStrSpan
{
  uint32_t off{0};
  uint32_t len{0};
};

struct AstIdxList
{
  uint32_t first{kAstNoIdx};
  uint32_t last{kAstNoIdx};
};

enum class AstValKind : uint8_t {
  str = 0,
  f32 = 1,
  f32_seq = 2,
  // Binary value_float or empty "" (isFloat()==true, isString()==false).
  blib_f32 = 3,
};

struct AstVal
{
  uint32_t off{0};
  uint32_t len{0};
  float fval{0.0F};
  AstValKind kind{AstValKind::str};
};

struct AstSimpleAttr
{
  LibertyKw kw{LibertyKw::unknown};
  int32_t line{0};
  AstStrSpan name;
  AstVal val;
  uint32_t next{kAstNoIdx};
};

struct AstComplexAttr
{
  LibertyKw kw{LibertyKw::unknown};
  int32_t line{0};
  AstStrSpan name;
  AstStrSpan vals;
  uint32_t next{kAstNoIdx};
};

struct AstGroup
{
  LibertyKw kw{LibertyKw::unknown};
  int32_t line{0};
  AstStrSpan type;
  AstStrSpan params;
  AstIdxList simples;
  AstIdxList complexes;
  AstIdxList children;
  uint32_t next{kAstNoIdx};
};

class AstGroupRef;

// Reused flat per-cell AST arena (O(largest cell) transient RAM).
class LibertyAstArena
{
public:
  LibertyAstArena()
  {
    groups_.reserve(256);
    simples_.reserve(512);
    complexes_.reserve(512);
    vals_.reserve(1024);
    str_buf_.reserve(16384);
    float_buf_.reserve(16384);
  }

  void clearAll()
  {
    groups_.clear();
    simples_.clear();
    complexes_.clear();
    vals_.clear();
    str_buf_.clear();
    float_buf_.clear();
    fmt_cache_.clear();
    lib_mark_str_ = 0;
    lib_mark_vals_ = 0;
  }

  void markLibraryHeader()
  {
    lib_mark_str_ = str_buf_.size();
    lib_mark_vals_ = vals_.size();
  }

  // O(1) per-cell reset retaining vector capacities and root group 0.
  void resetToLibrary()
  {
    if (!groups_.empty()) {
      groups_.resize(1);
      groups_[0].simples = {};
      groups_[0].complexes = {};
      groups_[0].children = {};
    }
    simples_.clear();
    complexes_.clear();
    vals_.resize(lib_mark_vals_);
    str_buf_.resize(lib_mark_str_);
    float_buf_.clear();
    fmt_cache_.clear();
  }

  void reserveStrings(size_t n) { str_buf_.reserve(n); }

  AstStrSpan pushString(std::string_view sv)
  {
    const uint32_t off = static_cast<uint32_t>(str_buf_.size());
    const uint32_t len = static_cast<uint32_t>(sv.size());
    if (len > 0) {
      str_buf_.resize(off + len);
      std::memcpy(str_buf_.data() + off, sv.data(), len);
    }
    return {off, len};
  }

  std::string_view str(AstStrSpan s) const noexcept
  {
    return {str_buf_.data() + s.off, s.len};
  }

  std::string_view formatFloatCached(float f) const
  {
    if (f == 0.0F && !std::signbit(f))
      return "0";
    if (f == 1.0F)
      return "1";
    fmt_cache_.push_back(sta::format("{}", f));
    return fmt_cache_.back();
  }

  uint32_t beginGroup(LibertyKw kw, AstStrSpan type,
                      uint32_t param_off, uint32_t param_len, int32_t line)
  {
    const uint32_t id = static_cast<uint32_t>(groups_.size());
    groups_.push_back(
      {kw, line, type, {param_off, param_len}, {}, {}, {}, kAstNoIdx});
    return id;
  }

  void attachChild(uint32_t parent_id, uint32_t child_id) noexcept
  {
    linkId(groups_, groups_[parent_id].children, child_id);
  }

  void addSimpleAttr(uint32_t group_id, LibertyKw kw, AstStrSpan name,
                     AstVal val, int32_t line)
  {
    appendNode(simples_, groups_[group_id].simples,
               AstSimpleAttr{kw, line, name, val, kAstNoIdx});
  }

  void addComplexAttr(uint32_t group_id, LibertyKw kw, AstStrSpan name,
                      uint32_t val_off, uint32_t val_len, int32_t line)
  {
    appendNode(complexes_, groups_[group_id].complexes,
               AstComplexAttr{kw, line, name, {val_off, val_len}, kAstNoIdx});
  }

  void pushVal(AstVal v) { vals_.push_back(v); }

  std::vector<float> &floatBuf() noexcept { return float_buf_; }
  const std::vector<float> &floatBuf() const noexcept { return float_buf_; }
  const std::vector<AstVal> &vals() const noexcept { return vals_; }
  const std::vector<AstGroup> &groups() const noexcept { return groups_; }
  const std::vector<AstSimpleAttr> &simples() const noexcept { return simples_; }
  const std::vector<AstComplexAttr> &complexes() const noexcept { return complexes_; }
  AstGroupRef groupRef(uint32_t id) const noexcept;

private:
  template <typename Node>
  static void linkId(std::vector<Node> &nodes, AstIdxList &list,
                     uint32_t id) noexcept
  {
    (list.first == kAstNoIdx ? list.first : nodes[list.last].next) = id;
    list.last = id;
  }

  template <typename Node>
  static void appendNode(std::vector<Node> &nodes, AstIdxList &list, Node node)
  {
    const uint32_t id = static_cast<uint32_t>(nodes.size());
    nodes.push_back(node);
    linkId(nodes, list, id);
  }

  std::vector<AstGroup> groups_;
  std::vector<AstSimpleAttr> simples_;
  std::vector<AstComplexAttr> complexes_;
  std::vector<AstVal> vals_;
  std::vector<char> str_buf_;
  std::vector<float> float_buf_;
  mutable std::deque<std::string> fmt_cache_;
  size_t lib_mark_str_{0};
  size_t lib_mark_vals_{0};
};

class AstValRef
{
public:
  AstValRef() = default;
  AstValRef(const LibertyAstArena *arena, const AstVal *val) noexcept :
    arena_(arena),
    val_(val)
  {
  }

  explicit operator bool() const noexcept { return val_ != nullptr; }
  const AstValRef *operator->() const noexcept { return this; }

  bool isFloatSeq() const noexcept { return val_->kind == AstValKind::f32_seq; }
  bool isFloat() const noexcept
  {
    return val_->kind == AstValKind::f32 || val_->kind == AstValKind::blib_f32;
  }
  bool isString() const noexcept
  {
    return val_->kind == AstValKind::str || val_->kind == AstValKind::f32;
  }

  std::string_view stringValue() const
  {
    if (val_->kind == AstValKind::str)
      return arena_->str({val_->off, val_->len});
    if (val_->kind == AstValKind::f32)
      return arena_->formatFloatCached(val_->fval);
    return {};
  }

  std::pair<float, bool> floatValue() const
  {
    if (isFloat())
      return {val_->fval, true};
    if (val_->kind == AstValKind::str)
      return stringFloat(arena_->str({val_->off, val_->len}));
    return {0.0F, false};
  }

  std::span<const float> floatSeq() const noexcept
  {
    if (val_->kind == AstValKind::f32_seq)
      return {arena_->floatBuf().data() + val_->off, val_->len};
    return {};
  }

private:
  friend class AstGroupRef;
  const LibertyAstArena *arena_{nullptr};
  const AstVal *val_{nullptr};
};

class AstValRange
{
public:
  struct Iter
  {
    const LibertyAstArena *arena;
    const AstVal *p;
    AstValRef operator*() const noexcept { return {arena, p}; }
    Iter &operator++() noexcept { ++p; return *this; }
    bool operator!=(const Iter &o) const noexcept { return p != o.p; }
  };

  AstValRange(const LibertyAstArena *arena, AstStrSpan span) noexcept :
    arena_(arena),
    data_(span.len > 0 ? &arena->vals()[span.off] : nullptr),
    len_(span.len)
  {
  }

  Iter begin() const noexcept { return {arena_, data_}; }
  Iter end() const noexcept { return {arena_, data_ + len_}; }
  size_t size() const noexcept { return len_; }
  bool empty() const noexcept { return len_ == 0; }
  AstValRef operator[](size_t i) const noexcept { return {arena_, data_ + i}; }

private:
  const LibertyAstArena *arena_;
  const AstVal *data_;
  uint32_t len_;
};

template <typename Derived, typename Node,
          const std::vector<Node> &(LibertyAstArena::*Vec)() const noexcept>
class AstNodeRef
{
public:
  AstNodeRef() = default;
  AstNodeRef(const LibertyAstArena *arena, uint32_t id) noexcept :
    arena_(arena),
    id_(id)
  {
  }

  explicit operator bool() const noexcept { return id_ != kAstNoIdx; }
  const Derived *operator->() const noexcept { return static_cast<const Derived *>(this); }
  LibertyKw kw() const noexcept { return node().kw; }
  int line() const noexcept { return node().line; }

protected:
  const Node &node() const noexcept { return (arena_->*Vec)()[id_]; }
  const LibertyAstArena *arena_{nullptr};
  uint32_t id_{kAstNoIdx};
};

class AstSimpleAttrRef
  : public AstNodeRef<AstSimpleAttrRef, AstSimpleAttr, &LibertyAstArena::simples>
{
public:
  AstSimpleAttrRef() = default;
  using AstNodeRef::AstNodeRef;

  std::string_view name() const noexcept { return arena_->str(node().name); }
  AstValRef value() const noexcept { return {arena_, &node().val}; }
  std::string_view stringValue() const { return value().stringValue(); }
};

class AstComplexAttrRef
  : public AstNodeRef<AstComplexAttrRef, AstComplexAttr, &LibertyAstArena::complexes>
{
public:
  AstComplexAttrRef() = default;
  using AstNodeRef::AstNodeRef;

  std::string_view name() const noexcept { return arena_->str(node().name); }
  AstValRange values() const noexcept { return {arena_, node().vals}; }
};

struct AstNameKey
{
  LibertyKw kw{LibertyKw::unknown};
  std::string_view name;

  constexpr AstNameKey(LibertyKw k) noexcept : kw(k) {}
  constexpr AstNameKey(std::string_view s) noexcept : kw(lookupLibertyKw(s)), name(s) {}
  constexpr AstNameKey(const char *s) noexcept : AstNameKey(std::string_view(s)) {}
  AstNameKey(const std::string &s) noexcept : AstNameKey(std::string_view(s)) {}

  bool matches(LibertyKw node_kw, AstStrSpan span,
               const LibertyAstArena *arena) const noexcept
  {
    return kw != LibertyKw::unknown ? (node_kw == kw) : (arena->str(span) == name);
  }
};

template <typename Ref, typename Node,
          const std::vector<Node> &(LibertyAstArena::*Vec)() const noexcept,
          AstStrSpan Node::*KeyField = nullptr>
class AstListRange
{
  struct Empty {};
  using Key = std::conditional_t<KeyField != nullptr, AstNameKey, Empty>;

public:
  struct Iter
  {
    const LibertyAstArena *arena;
    uint32_t id;
    [[no_unique_address]] Key key;

    Iter(const LibertyAstArena *a, uint32_t i, Key k) noexcept :
      arena(a),
      id(i),
      key(k)
    {
      skip();
    }

    Ref operator*() const noexcept { return {arena, id}; }
    Iter &operator++() noexcept { id = (arena->*Vec)()[id].next; skip(); return *this; }
    bool operator!=(const Iter &o) const noexcept { return id != o.id; }

  private:
    void skip() noexcept
    {
      if constexpr (KeyField != nullptr) {
        const auto &v = (arena->*Vec)();
        while (id != kAstNoIdx && !key.matches(v[id].kw, v[id].*KeyField, arena))
          id = v[id].next;
      }
    }
  };

  AstListRange(const LibertyAstArena *arena, uint32_t first, Key key = {}) noexcept :
    arena_(arena),
    first_(first),
    key_(key)
  {
  }

  Iter begin() const noexcept { return {arena_, first_, key_}; }
  Iter end() const noexcept { return {arena_, kAstNoIdx, key_}; }
  bool empty() const noexcept { return !(begin() != end()); }
  Ref first() const noexcept
  {
    auto it = begin();
    return (it != end()) ? *it : Ref();
  }

private:
  const LibertyAstArena *arena_;
  uint32_t first_;
  [[no_unique_address]] Key key_;
};

class AstGroupRef
  : public AstNodeRef<AstGroupRef, AstGroup, &LibertyAstArena::groups>
{
  template <AstStrSpan AstGroup::*F = nullptr>
  using GroupRange = AstListRange<AstGroupRef, AstGroup, &LibertyAstArena::groups, F>;
  template <AstStrSpan AstComplexAttr::*F = nullptr>
  using ComplexRange = AstListRange<AstComplexAttrRef, AstComplexAttr,
                                    &LibertyAstArena::complexes, F>;

public:
  AstGroupRef() = default;
  using AstNodeRef::AstNodeRef;

  std::string_view type() const noexcept { return arena_->str(node().type); }
  bool empty() const noexcept
  {
    const AstGroup &g = node();
    return g.children.first == kAstNoIdx
      && g.simples.first == kAstNoIdx
      && g.complexes.first == kAstNoIdx;
  }
  bool oneGroupOnly() const noexcept
  {
    const AstGroup &g = node();
    return g.children.first != kAstNoIdx
      && g.children.first == g.children.last
      && g.simples.first == kAstNoIdx
      && g.complexes.first == kAstNoIdx;
  }

  AstValRange params() const noexcept { return {arena_, node().params}; }
  bool hasFirstParam() const noexcept { return node().params.len >= 1; }
  std::string_view firstParam() const { return paramStr(0); }
  std::string_view secondParam() const { return paramStr(1); }

  auto subgroups() const noexcept { return GroupRange<>(arena_, node().children.first); }
  auto findSubgroups(AstNameKey key) const noexcept
  {
    return GroupRange<&AstGroup::type>(arena_, node().children.first, key);
  }
  AstGroupRef findSubgroup(AstNameKey key) const noexcept { return findSubgroups(key).first(); }

  auto simpleAttrs() const noexcept
  {
    return AstListRange<AstSimpleAttrRef, AstSimpleAttr, &LibertyAstArena::simples>(
      arena_, node().simples.first);
  }
  AstSimpleAttrRef findSimpleAttr(AstNameKey key) const noexcept
  {
    uint32_t last = kAstNoIdx;
    const auto &simples = arena_->simples();
    for (uint32_t id = node().simples.first; id != kAstNoIdx; id = simples[id].next) {
      if (key.matches(simples[id].kw, simples[id].name, arena_))
        last = id;
    }
    return {arena_, last};
  }

  auto complexAttrs() const noexcept { return ComplexRange<>(arena_, node().complexes.first); }
  auto findComplexAttrs(AstNameKey key) const noexcept
  {
    return ComplexRange<&AstComplexAttr::name>(arena_, node().complexes.first, key);
  }
  AstComplexAttrRef findComplexAttr(AstNameKey key) const noexcept
  {
    return findComplexAttrs(key).first();
  }

  std::string_view findAttrString(AstNameKey key) const
  {
    AstSimpleAttrRef attr = findSimpleAttr(key);
    return attr ? attr.stringValue() : std::string_view{};
  }
  std::optional<float> findAttrFloat(AstNameKey key) const
  {
    if (AstSimpleAttrRef attr = findSimpleAttr(key)) {
      if (auto [v, ok] = attr.value().floatValue(); ok)
        return v;
    }
    return std::nullopt;
  }
  std::optional<int> findAttrInt(AstNameKey key) const
  {
    if (AstSimpleAttrRef attr = findSimpleAttr(key)) {
      const AstVal &val = *attr.value().val_;
      if (val.kind == AstValKind::blib_f32)
        return static_cast<int>(val.fval);
      if (auto [v, ok] = stringLong(attr.stringValue()); ok)
        return static_cast<int>(v);
    }
    return std::nullopt;
  }

private:
  std::string_view paramStr(uint32_t i) const
  {
    const AstStrSpan p = node().params;
    return p.len > i
      ? AstValRef(arena_, &arena_->vals()[p.off + i]).stringValue()
      : std::string_view{};
  }
};

inline AstGroupRef
LibertyAstArena::groupRef(uint32_t id) const noexcept
{
  return {this, id};
}

struct AstGroupLineLess
{
  bool operator()(const AstGroupRef &a, const AstGroupRef &b) const noexcept
  {
    return a.line() < b.line();
  }
};

// Callback interface for root/top-level per-cell AST ingestion (LibertyReader).
class LibertyAstVisitor
{
public:
  virtual ~LibertyAstVisitor() = default;
  virtual bool shouldSkipGroup(std::string_view /*type*/) const { return false; }
  virtual void setCurrentFilename(std::string_view /*filename*/) {}
  virtual void beginGroup(uint32_t group_id, uint32_t parent_id) = 0;
  virtual void endGroup(uint32_t group_id, uint32_t parent_id) = 0;
  virtual void visitVariable(std::string_view name, float value, int line) = 0;
};

void
parseLibertyFileFlat(std::string_view filename,
                     LibertyAstArena &arena,
                     LibertyAstVisitor *visitor,
                     Report *report);

} // namespace sta
