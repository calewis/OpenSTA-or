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
// be misrepresented as being the original software.
// 
// This notice may not be removed or altered from any source distribution.

#pragma once

#include <bit>
#include <cstdint>
#include <cstring>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "Liberty.hh"
#include "LibertyAst.hh"
#include "LibertyBuilder.hh"
#include "LibertyReader.hh"
#include "Report.hh"
#include "Sequential.hh"
#include "TableModel.hh"
#include "TimingArc.hh"
#include "Transition.hh"

namespace sta {

class PortNameBitIterator;

using LibertyPortGroupMap = std::map<AstGroupRef, LibertyPortSeq,
                                     AstGroupLineLess>;

struct CcsWaveformEntry
{
  float slew;
  float cap;
  float ref_time;
  uint32_t offset;
  uint32_t length;
};

struct TableAxisInternKey
{
  TableAxisVariable var;
  const float *data;
  size_t size;

  bool operator==(const TableAxisInternKey &other) const noexcept
  {
    return var == other.var && size == other.size
      && (size == 0
          || std::memcmp(data, other.data, size * sizeof(float)) == 0);
  }
};

struct TableAxisInternKeyHash
{
  size_t operator()(const TableAxisInternKey &k) const noexcept
  {
    uint64_t h = 14695981039346656037ULL;
    h = (h ^ static_cast<uint64_t>(k.var)) * 1099511628211ULL;
    h = (h ^ k.size) * 1099511628211ULL;
    for (size_t i = 0; i < k.size; ++i)
      h = (h ^ std::bit_cast<uint32_t>(k.data[i])) * 1099511628211ULL;
    return static_cast<size_t>(h);
  }
};

struct AxisMruEntry
{
  TableAxisVariable var{TableAxisVariable::unknown};
  uint32_t scale_bits{0};
  uint8_t len{0};
  float raw_vals[16]{};
  TableAxisPtr axis;
};

class LibertyReader : public LibertyAstVisitor
{
public:
  LibertyReader(std::string_view filename,
                bool infer_latches,
                Network *network);
  LibertyLibrary *readLibertyFile(std::string_view filename);
  LibertyLibrary *library() { return library_; }
  const LibertyLibrary *library() const { return library_; }

  void visitVariable(std::string_view var_name,
                     float value,
                     int line) override;

  bool shouldSkipGroup(std::string_view type) const override
  {
    return type.starts_with("ecsm_")
      || type.starts_with("ccsn_")
      || type.starts_with("compact_ccs_")
      || type == "pg_current"
      || type == "pg_current_template"
      || type == "em_max_toggle_rate"
      || type == "em_lut_template";
  }

  void setCurrentFilename(std::string_view filename) override
  {
    filename_ = filename;
  }

  void beginGroup(uint32_t group_id,
                  uint32_t parent_id) override;
  void endGroup(uint32_t group_id,
                uint32_t parent_id) override;

protected:
  // Library groups.
  void readLibraryAttributes(AstGroupRef library_group);
  void readLibraryUnits(AstGroupRef library_group);
  void readBusTypes(LibertyCell *cell,
                    AstGroupRef group);
  void readTableTemplates(AstGroupRef library_group);
  void readOperatingConds(AstGroupRef library_group);
  void readScaleFactors(AstGroupRef library_group);
  void readWireloads(AstGroupRef library_group);
  void readWireloadSelection(AstGroupRef library_group);
  void readOcvDerateFactors(LibertyCell *cell,
                            AstGroupRef parent_group);
  void readNormalizedDriverWaveform(AstGroupRef library_group);

  // Cell & port groups.
  void readCell(LibertyCell *cell,
                AstGroupRef cell_group);
  void readScaledCell(AstGroupRef scaled_cell_group);
  LibertyPortGroupMap makeCellPorts(LibertyCell *cell,
                                    AstGroupRef cell_group);
  void makeBusPort(LibertyCell *cell,
                   AstGroupRef bus_group,
                   LibertyPortGroupMap &port_group_map);
  void makeBundlePort(LibertyCell *cell,
                      AstGroupRef bundle_group,
                      LibertyPortGroupMap &port_group_map);
  void makePgPinPort(LibertyCell *cell,
                     AstGroupRef pg_pin_group);
  LibertyPort *makePort(LibertyCell *cell,
                        std::string_view port_name);
  LibertyPort *makeBusPort(LibertyCell *cell,
                           std::string_view bus_name,
                           int from_index,
                           int to_index,
                           BusDcl *bus_dcl);
  void readPortDir(const LibertyPortSeq &ports,
                   AstGroupRef port_group);
  void readPortAttributes(LibertyCell *cell,
                          const LibertyPortSeq &ports,
                          AstGroupRef port_group);
  void readCapacitance(const LibertyPortSeq &ports,
                       AstGroupRef port_group);
  void readMinPulseWidth(LibertyCell *cell,
                         const LibertyPortSeq &ports,
                         AstGroupRef port_group);
  void makePortFuncs(LibertyCell *cell,
                     const LibertyPortSeq &ports,
                     AstGroupRef port_group);
  void makeSequentials(LibertyCell *cell,
                       AstGroupRef cell_group);
  void readCellAttributes(LibertyCell *cell,
                          AstGroupRef cell_group);
  void readModeDefs(LibertyCell *cell,
                    AstGroupRef cell_group);
  void readLeakageGroups(LibertyCell *cell,
                         AstGroupRef cell_group);
  void readGeneratedClocks(LibertyCell *cell,
                           AstGroupRef cell_group);
  void readStatetable(LibertyCell *cell,
                      AstGroupRef cell_group);
  void readInternalPowerGroups(LibertyCell *cell,
                               const LibertyPortSeq &ports,
                               AstGroupRef port_group);

  // Timing, CCS, and table readers.
  void makeTimingArcs(LibertyCell *cell,
                      const LibertyPortSeq &ports,
                      AstGroupRef port_group);
  void makeTimingArcs(LibertyCell *cell,
                      std::string_view from_port_name,
                      LibertyPort *to_port,
                      LibertyPort *related_out_port,
                      bool one_to_one,
                      const TimingArcAttrsPtr &timing_attrs,
                      int timing_line);
  void makeLinearModels(LibertyCell *cell,
                        AstGroupRef timing_group,
                        TimingArcAttrs &timing_attrs);
  void makeTableModels(LibertyCell *cell,
                       AstGroupRef timing_group,
                       TimingArcAttrs &timing_attrs);
  ReceiverModelPtr readReceiverCapacitance(AstGroupRef timing_group,
                                           const RiseFall *rf);
  OutputWaveforms *readOutputWaveformsGroup(AstGroupRef current_group,
                                            const RiseFall *rf);
  TableTemplate *findTableTemplateOrWarn(AstGroupRef group,
                                         std::string_view template_name,
                                         TableTemplateType template_type);
  std::pair<TablePtr, TableTemplate *>
  readTableAndTemplate(AstGroupRef table_group,
                       TableTemplateType template_type,
                       float scale);
  std::optional<TableModel>
  readTableModelVal(AstGroupRef table_group,
                    const RiseFall *rf,
                    TableTemplateType template_type,
                    float scale,
                    ScaleFactorType scale_factor_type,
                    bool (*check_axes)(const TableModel *) = nullptr);
  TablePtr readTableModel(AstGroupRef table_group,
                          const TableTemplate *tbl_template,
                          float scale);
  bool readIndexValues(AstComplexAttrRef idx_attr,
                       float scale,
                       FloatSeq &values);
  TableAxisPtr makeTableAxisFromAttr(AstComplexAttrRef index_attr,
                                     const TableAxisPtr &template_axis);
  TableAxisPtr internTableAxis(TableAxisVariable var,
                               const FloatSeq &values);
  void appendFloatTable(AstComplexAttrRef attr,
                        AstGroupRef table_group,
                        size_t rows,
                        size_t cols,
                        float scale,
                        FloatSeq &table);

  // Attribute & expression helpers.
  LibertyPort *findLibertyPortAttr(LibertyCell *cell,
                                   AstSimpleAttrRef attr);
  void readFloatSeq(AstComplexAttrRef attr,
                    float scale,
                    FloatSeq &values);
  FuncExpr *parseFunc(std::string_view func,
                      std::string_view attr_name,
                      const LibertyCell *cell,
                      int line);
  FuncExpr *parseWhenCached(std::string_view when,
                            const LibertyCell *cell,
                            int line);

  template <typename Node, typename... Args>
    requires requires(const Node &n) { n->line(); }
  void warn(int id,
            const Node &node,
            std::string_view fmt,
            Args &&...args) const
  {
    report_->fileWarn(id, filename_, node->line(), fmt,
                      std::forward<Args>(args)...);
  }
  template <typename... Args>
  void warn(int id,
            int line,
            std::string_view fmt,
            Args &&...args) const
  {
    report_->fileWarn(id, filename_, line, fmt, std::forward<Args>(args)...);
  }
  template <typename Node, typename... Args>
    requires requires(const Node &n) { n->line(); }
  void error(int id,
             const Node &node,
             std::string_view fmt,
             Args &&...args) const
  {
    report_->fileError(id, filename_, node->line(), fmt,
                       std::forward<Args>(args)...);
  }

  std::string filename_;
  bool infer_latches_;
  Report *report_;
  Debug *debug_;
  Network *network_;
  LibertyBuilder builder_;
  std::map<std::string, float, std::less<>> var_map_;
  LibertyLibrary *library_{nullptr};
  LibertyAstArena arena_;
  // Per-cell cache of parsed "when" expressions (keys point into arena_).
  std::unordered_map<std::string_view, FuncExpr*> when_cache_;
  static constexpr size_t kAxisMruSize = 4;
  std::unordered_map<TableAxisInternKey, TableAxisPtr, TableAxisInternKeyHash>
    axis_intern_map_;
  AxisMruEntry axis_mru_[kAxisMruSize];
  uint8_t axis_mru_order_[kAxisMruSize]{0, 1, 2, 3};

  FloatSeq axis_values_buf_;
  FloatSeq ccs_idx1_buf_;
  FloatSeq ccs_idx2_buf_;
  FloatSeq ccs_times_buf_;
  FloatSeq ccs_currents_buf_;
  std::vector<CcsWaveformEntry> ccs_entries_buf_;
  std::vector<int32_t> ccs_grid_buf_;

  float time_scale_{0.0F};
  float cap_scale_{0.0F};
  float res_scale_{0.0F};
  float volt_scale_{0.0F};
  float current_scale_{0.0F};
  float power_scale_{0.0F};
  float distance_scale_{0.0F};

private:
  friend class PortNameBitIterator;
};

// Named port iterator (single bit, bus, or bus range).
class PortNameBitIterator : public Iterator<LibertyPort*>
{
public:
  PortNameBitIterator(LibertyCell *cell,
                      std::string_view port_name,
                      LibertyReader *visitor,
                      int line);
  ~PortNameBitIterator() override;
  bool hasNext() override;
  LibertyPort *next() override;
  unsigned size() const { return size_; }

protected:
  void findRangeBusNameNext();
  void init(std::string_view port_name);

  LibertyCell *cell_;
  LibertyReader *visitor_;
  int line_;
  LibertyPort *port_{nullptr};
  LibertyPortMemberIterator *bit_iterator_{nullptr};
  LibertyPort *range_bus_port_{nullptr};
  std::string range_bus_name_;
  LibertyPort *range_name_next_{nullptr};
  int range_from_{0};
  int range_to_{0};
  int range_bit_{0};
  unsigned size_{0};
};

} // namespace sta
