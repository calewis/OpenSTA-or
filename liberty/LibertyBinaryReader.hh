// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025-2026, The OpenROAD Authors

#pragma once

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <string_view>

namespace sta {

class LibertyAstArena;
class LibertyAstVisitor;
class LibertyGroupVisitor;
class Report;

// Unchecked little-endian read cursor; LibertyBinaryReader bounds-checks via
// remaining()/inBounds() before every read.
class BinaryCursor
{
public:
  BinaryCursor(const char *data, size_t size) :
    ptr_(data),
    end_(data + size),
    start_(data)
  {
  }

  template <typename T>
  T read()
  {
    T val;
    std::memcpy(&val, ptr_, sizeof(val));
    ptr_ += sizeof(val);
    return val;
  }

  uint8_t readU8() { return static_cast<uint8_t>(*ptr_++); }
  uint32_t readU32() { return read<uint32_t>(); }
  uint64_t readU64() { return read<uint64_t>(); }
  float readFloat() { return read<float>(); }
  void readBytes(char *dest, size_t len) { std::memcpy(dest, ptr_, len); ptr_ += len; }
  void seek(size_t offset) { ptr_ = start_ + offset; }
  void skip(size_t len) { ptr_ += len; }
  const char *current() const { return ptr_; }
  size_t offset() const { return static_cast<size_t>(ptr_ - start_); }
  size_t remaining() const { return ptr_ < end_ ? static_cast<size_t>(end_ - ptr_) : 0; }
  bool inBounds(size_t offset) const { return offset <= static_cast<size_t>(end_ - start_); }

private:
  const char *ptr_;
  const char *end_;
  const char *start_;
};

// Header fields recorded by write_liberty_binary for traceability.
struct LibertyBinaryHeader
{
  uint32_t version;
  std::string source_filename;
  uint64_t source_hash;
};

// Reads only the header. Errors like read_liberty on a file that is not
// binary liberty or is another format version.
LibertyBinaryHeader
readLibertyBinaryHeader(const char *filename,
                        Report *report);

class LibertyBinaryReader
{
public:
  LibertyBinaryReader(LibertyGroupVisitor *visitor,
                      std::string_view filename,
                      Report *report);
  ~LibertyBinaryReader() = default;

  void read(const char *data, size_t size);
  static void readIntoArena(const char *data,
                            size_t size,
                            std::string_view filename,
                            LibertyAstArena &arena,
                            LibertyAstVisitor *visitor,
                            Report *report);
  static uint64_t readHeader(BinaryCursor &cursor,
                             LibertyBinaryHeader &header,
                             std::string_view filename,
                             Report *report);

private:
  LibertyGroupVisitor *visitor_;
  std::string filename_;
  Report *report_;
};

} // namespace sta
