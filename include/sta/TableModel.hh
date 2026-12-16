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
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "LibertyClass.hh"
#include "MinMax.hh"
#include "TimingModel.hh"
#include "Transition.hh"
#include "Variables.hh"

namespace sta {

class Unit;
class Units;
class Report;
class TableModels;
class Table;
class TableModel;
class TableAxis;
class OutputWaveforms;

using FloatSeq = std::vector<float>;
using Waveform = Table;
using TableModelsEarlyLate = std::array<TableModel*, EarlyLate::index_count>;

TableAxisVariable
stringTableAxisVariable(std::string_view variable);
std::string_view
tableVariableString(TableAxisVariable variable);
const Unit *
tableVariableUnit(TableAxisVariable variable,
                  const Units *units);

// Wrapper class for Table to apply scale factors.
class TableModel
{
public:
  TableModel();
  TableModel(TablePtr table,
             TableTemplate *tbl_template,
             ScaleFactorType scale_factor_type,
             const RiseFall *rf);
  void setScaleFactorType(ScaleFactorType type);
  int order() const;
  TableTemplate *tblTemplate() const { return tbl_template_; }
  const TablePtr &table() const { return table_; }
  ScaleFactorType scaleFactorType() const;
  int rfIndex() const { return rf_index_; }
  const TableAxis *axis1() const;
  const TableAxis *axis2() const;
  const TableAxis *axis3() const;
  void setIsScaled(bool is_scaled);
  float value(size_t index1,
              size_t index2,
              size_t index3) const;
  // Table interpolated lookup.
  float findValue(float value1,
                  float value2,
                  float value3) const;
  // Table interpolated lookup with scale factor.
  float findValue(const LibertyCell *cell,
                  const Pvt *pvt,
                  float value1,
                  float value2,
                  float value3) const;
  std::string reportValue(std::string_view result_name,
                          const LibertyCell *cell,
                          const Pvt *pvt,
                          float value1,
                          std::string_view comment1,
                          float value2,
                          float value3,
                          const Unit *table_unit,
                          int digits) const;
  std::string report(const Units *units,
                     Report *report) const;

protected:
  friend class TableModels;
  float scaleFactor(const LibertyCell *cell,
                    const Pvt *pvt) const;
  std::string reportPvtScaleFactor(const LibertyCell *cell,
                                   const Pvt *pvt,
                                   int digits) const;

  TablePtr table_;
  TableTemplate *tbl_template_;
  // ScaleFactorType gcc barfs if this is dcl'd.
  unsigned scale_factor_type_:scale_factor_bits;
  unsigned rf_index_:RiseFall::index_bit_count;
  bool is_scaled_:1;
  bool present_:1;
};

// cell/transition/check nldm/ocv/lvf models for one rise/fall edge.
class TableModels
{
public:
  TableModels() = default;
  TableModels(TableModel *model);
  explicit TableModels(TableModel &&model) : model_(std::move(model)) {}
  TableModels(TableModels &&) noexcept = default;
  TableModels &operator=(TableModels &&) noexcept = default;
  ~TableModels() = default;
  TableModel *model() const
  {
    return model_.table_ ? const_cast<TableModel *>(&model_) : nullptr;
  }
  void setModel(TableModel *model);
  void setModel(TableModel &&model) { model_ = std::move(model); }
  TableModel *sigma(const EarlyLate *el) const
  {
    return lvf_ ? lvf_->sigma_[el->index()] : nullptr;
  }
  void setSigma(TableModel *table,
                const EarlyLate *early_late);
  TableModel *meanShift() const { return lvf_ ? lvf_->mean_shift_.get() : nullptr; }
  void setMeanShift(TableModel *table);
  TableModel *skewness() const { return lvf_ ? lvf_->skewness_.get() : nullptr; }
  void setSkewness(TableModel *table);
  TableModel *stdDev() const { return lvf_ ? lvf_->std_dev_.get() : nullptr; }
  void setStdDev(TableModel *table);

protected:
  friend class GateTableModel;
  friend class CheckTableModel;

  struct Lvf
  {
    ~Lvf();
    // Note early/late can point to the same model.
    std::array<TableModel*, EarlyLate::index_count> sigma_{};
    std::unique_ptr<TableModel> std_dev_;
    std::unique_ptr<TableModel> mean_shift_;
    std::unique_ptr<TableModel> skewness_;
  };

  bool present() const { return model_.present_; }
  static TableModels take(TableModels *models);
  Lvf &ensureLvf();

  TableModel model_;
  std::unique_ptr<Lvf> lvf_;
};

class GateTableModel final : public GateTimingModel
{
public:
  GateTableModel(LibertyCell *cell,
                 TableModels *delay_models,
                 TableModels *slew_models,
                 ReceiverModelPtr receiver_model = nullptr,
                 OutputWaveforms *output_waveforms = nullptr);
  GateTableModel(LibertyCell *cell,
                 TableModels &&delay_models,
                 TableModels &&slew_models,
                 ReceiverModelPtr receiver_model = nullptr,
                 OutputWaveforms *output_waveforms = nullptr);
  void gateDelay(const Pvt *pvt,
                 float in_slew,
                 float load_cap,
                 // Return values.
                 float &gate_delay,
                 float &drvr_slew) const override;
  // Fill in pocv parameters in gate_delay, drvr_slew.
  void gateDelayPocv(const Pvt *pvt,
                     float in_slew,
                     float load_cap,
                     const MinMax *min_max,
                     PocvMode pocv_mode,
                     // Return values.
                     ArcDelay &gate_delay,
                     Slew &drvr_slew) const override;
  std::string reportGateDelay(const Pvt *pvt,
                              float in_slew,
                              float load_cap,
                              const MinMax *min_max,
                              PocvMode pocv_mode,
                              int digits) const override;
  float driveResistance(const Pvt *pvt) const override;
  void setIsScaled(bool is_scaled) override;

  const TableModels *delayModels() const
  {
    return delay_models_.present() ? &delay_models_ : nullptr;
  }
  const TableModel *delayModel() const { return delay_models_.model(); }
  const TableModels *slewModels() const
  {
    return slew_models_.present() ? &slew_models_ : nullptr;
  }
  const TableModel *slewModel() const { return slew_models_.model(); }
  const ReceiverModel *receiverModel() const { return receiver_model_.get(); }
  OutputWaveforms *outputWaveforms() const { return output_waveforms_.get(); }
  // Check the axes before making the model.
  // Return true if the model axes are supported.
  static bool checkAxes(const TableModel *table);

protected:
  void maxCapSlew(float in_slew,
                  const Pvt *pvt,
                  float &slew,
                  float &cap) const;
  float axisValue(const TableAxis *axis,
                  float in_slew,
                  float load_cap,
                  float related_out_cap) const;
  float findValue(const Pvt *pvt,
                  const TableModel *model,
                  float in_slew,
                  float load_cap,
                  float related_out_cap) const;
  std::string reportTableLookup(std::string_view result_name,
                                const Pvt *pvt,
                                const TableModel *model,
                                float in_slew,
                                float load_cap,
                                float related_out_cap,
                                int digits) const;
  void findAxisValues(const TableModel *model,
                      float in_slew,
                      float load_cap,
                      float related_out_cap,
                      // Return values.
                      float &axis_value1,
                      float &axis_value2,
                      float &axis_value3) const;
  static bool checkAxis(const TableAxis *axis);

  TableModels delay_models_;
  TableModels slew_models_;
  ReceiverModelPtr receiver_model_;
  std::unique_ptr<OutputWaveforms> output_waveforms_;
};

class CheckTableModel final : public CheckTimingModel
{
public:
  CheckTableModel(LibertyCell *cell,
                  TableModels *check_models);
  CheckTableModel(LibertyCell *cell,
                  TableModels &&check_models);
  ArcDelay checkDelay(const Pvt *pvt,
                      float from_slew,
                      float to_slew,
                      float related_out_cap,
                      const MinMax *min_max,
                      PocvMode pocv_mode) const override;
  std::string reportCheckDelay(const Pvt *pvt,
                               float from_slew,
                               std::string_view from_slew_annotation,
                               float to_slew,
                               float related_out_cap,
                               const MinMax *min_max,
                               PocvMode pocv_mode,
                               int digits) const override;
  const TableModels *checkModels() const
  {
    return check_models_.present() ? &check_models_ : nullptr;
  }
  const TableModel *checkModel() const { return check_models_.model(); }
  void setIsScaled(bool is_scaled) override;

  // Check the axes before making the model.
  // Return true if the model axes are supported.
  static bool checkAxes(const TableModel *table);

protected:
  float findValue(const Pvt *pvt,
                  const TableModel *model,
                  float from_slew,
                  float to_slew,
                  float related_out_cap) const;
  void findAxisValues(const TableModel *model,
                      float from_slew,
                      float to_slew,
                      float related_out_cap,
                      // Return values.
                      float &axis_value1,
                      float &axis_value2,
                      float &axis_value3) const;
  float axisValue(const TableAxis *axis,
                  float from_slew,
                  float to_slew,
                  float related_out_cap) const;
  std::string reportTableDelay(std::string_view result_name,
                               const Pvt *pvt,
                               const TableModel *model,
                               float from_slew,
                               std::string_view from_slew_annotation,
                               float to_slew,
                               float related_out_cap,
                               int digits) const;
  static bool checkAxis(const TableAxis *axis);

  TableModels check_models_;
};

class TableAxis
{
public:
  TableAxis(TableAxisVariable variable,
            FloatSeq &&values);
  TableAxisVariable variable() const { return variable_; }
  std::string_view variableString() const;
  const Unit *unit(const Units *units);
  size_t size() const { return values_.size(); }
  bool inBounds(float value) const;
  float axisValue(size_t index) const { return values_[index]; }
  // Find the index for value such that axis[index] <= value < axis[index+1].
  size_t findAxisIndex(float value) const;
  void findAxisIndex(float value,
                     // Return values.
                     size_t &index,
                     bool &exists) const;
  size_t findAxisClosestIndex(float value) const;
  const FloatSeq &values() const { return values_; }
  float min() const;
  float max() const;

private:
  TableAxisVariable variable_;
  FloatSeq values_;
};

// 0, 1, 2, or 3 dimension float tables.
class Table
{
public:
  Table();
  explicit Table(float value);
  Table(FloatSeq *values,
        TableAxisPtr axis1);
  Table(FloatSeq &&values,
        TableAxisPtr axis1,
        TableAxisPtr axis2 = nullptr,
        TableAxisPtr axis3 = nullptr);
  Table(Table &&table) noexcept = default;
  Table(const Table &table) = default;
  Table &operator=(Table &&table) noexcept = default;

  void setIsScaled(bool is_scaled);
  void setScaleFactorType(ScaleFactorType type);
  int order() const { return order_; }
  const TableAxis *axis1() const { return axis1_.get(); }
  const TableAxis *axis2() const { return axis2_.get(); }
  const TableAxis *axis3() const { return axis3_.get(); }
  TableAxisPtr axis1ptr() const { return axis1_; }
  TableAxisPtr axis2ptr() const { return axis2_; }
  TableAxisPtr axis3ptr() const { return axis3_; }

  float value(size_t axis_idx1,
              size_t axis_idx2,
              size_t axis_idx3) const;
  // Single-index value (order 1 only).
  float value(size_t index1) const;
  // Two-index value (order 2 and 3).
  float value(size_t axis_index1,
              size_t axis_index2) const;

  // Table interpolated lookup.
  float findValue(float axis_value1,
                  float axis_value2,
                  float axis_value3) const;
  // One-argument lookup (order 1).
  void findValue(float axis_value1,
                 float &value,
                 bool &extrapolated) const;
  float findValue(float axis_value1) const;
  float findValueClip(float axis_value1) const;
  // Table interpolated lookup with scale factor.
  float findValue(const LibertyLibrary *library,
                  const LibertyCell *cell,
                  const Pvt *pvt,
                  float axis_value1,
                  float axis_value2,
                  float axis_value3) const;

  std::string reportValue(std::string_view result_name,
                          const LibertyCell *cell,
                          const Pvt *pvt,
                          float value1,
                          std::string_view comment1,
                          float value2,
                          float value3,
                          const Unit *table_unit,
                          int digits) const;
  void report(const Units *units,
              Report *report) const;

  // Order >= 1: pointer to row-major flat value sequence (nullptr if order 0).
  FloatSeq *values() const;

private:
  float findValueOrder2(float axis_value1, float axis_value2) const;
  float findValueOrder3(float axis_value1, float axis_value2, float axis_value3) const;
  std::string reportValueOrder0(std::string_view result_name,
                                std::string_view comment1,
                                const Unit *table_unit,
                                int digits) const;
  std::string reportValueOrder1(std::string_view result_name,
                                const LibertyCell *cell,
                                float value1,
                                std::string_view comment1,
                                float value2,
                                float value3,
                                const Unit *table_unit,
                                int digits) const;
  std::string reportValueOrder2(std::string_view result_name,
                                const LibertyCell *cell,
                                float value1,
                                std::string_view comment1,
                                float value2,
                                float value3,
                                const Unit *table_unit,
                                int digits) const;
  std::string reportValueOrder3(std::string_view result_name,
                                const LibertyCell *cell,
                                float value1,
                                std::string_view comment1,
                                float value2,
                                float value3,
                                const Unit *table_unit,
                                int digits) const;

  int order_;
  float value_;      // order 0 only
  FloatSeq values_;  // row-major flat storage for order 1, 2, and 3
  TableAxisPtr axis1_;
  TableAxisPtr axis2_;
  TableAxisPtr axis3_;
};

////////////////////////////////////////////////////////////////

class ReceiverModel
{
public:
  void setCapacitanceModel(TableModel table_model,
                           size_t segment,
                           const RiseFall *rf);
  static bool checkAxes(const TableModel *table);

private:
  std::vector<TableModel> capacitance_models_;
};

// Two dimensional (slew/cap) CSR table of one dimensional time/current/voltage waveforms.
class OutputWaveforms
{
public:
  OutputWaveforms(TableAxisPtr slew_axis,
                  TableAxisPtr cap_axis,
                  const RiseFall *rf,
                  std::vector<uint32_t> &&offsets,
                  FloatSeq &&times,
                  FloatSeq &&currents,
                  FloatSeq &&ref_times);
  ~OutputWaveforms() = default;
  const RiseFall *rf() const { return rf_; }
  const TableAxis *slewAxis() const { return slew_axis_.get(); }
  const TableAxis *capAxis() const { return cap_axis_.get(); }
  // Make voltage waveforms from liberty time/current values.
  // Required before voltageTime, timeVoltage, voltageCurrent.
  void ensureVoltageWaveforms(float vdd);
  float timeCurrent(float slew,
                    float cap,
                    float time);
  float timeVoltage(float slew,
                    float cap,
                    float time);
  float voltageTime(float in_slew,
                    float load_cap,
                    float voltage);
  float voltageCurrent(float slew,
                       float cap,
                       float volt);
  // voltageCurrent at volt, v_lo, and v_hi when each corner table is
  // linear on those three voltages.
  struct LinearCurrent {
    float current = 0.0;
    float current_lo = 0.0;
    float current_hi = 0.0;
    bool linear = false;
  };
  LinearCurrent voltageCurrentLinear(float slew,
                                    float cap,
                                    float volt,
                                    float v_lo,
                                    float v_hi);
  float referenceTime(float slew);
  float beginTime(float slew,
                  float cap);
  float endTime(float slew,
                float cap);
  static bool checkAxes(const TableTemplate *tbl_template);

  Table currentWaveform(float slew,
                        float cap);
  // Waveform closest to slew/cap; no interpolation.
  Table currentWaveformRaw(float slew,
                           float cap);
  Table voltageWaveform(float in_slew,
                        float load_cap);
  // Waveform closest to slew/cap; no interpolation.
  Table voltageWaveformRaw(float slew,
                           float cap);
  Table voltageCurrentWaveform(float slew,
                               float cap);
  // V/I for last segment of min slew/max cap.
  float finalResistance();

private:
  struct Stencil;
  Table rawWaveform(const FloatSeq &vals,
                    float slew,
                    float cap) const;
  float beginEndTime(float slew,
                     float cap,
                     bool begin);

  // Row.
  TableAxisPtr slew_axis_;
  // Column.
  TableAxisPtr cap_axis_;
  const RiseFall *rf_;
  // CSR arrays over slew_size * cap_size waveforms:
  // waveform w spans [offsets_[w], offsets_[w + 1]).
  std::vector<uint32_t> offsets_;
  FloatSeq times_;
  FloatSeq currents_;
  FloatSeq voltages_;   // lazy ascending 0.0 -> vdd_
  FloatSeq ref_times_;  // 1D indexed by slew_axis_
  float vdd_{0.0F};
  static constexpr size_t voltage_waveform_step_count_ = 100;
};

class DriverWaveform
{
public:
  DriverWaveform(std::string name,
                 TablePtr waveforms);
  std::string_view name() const { return name_; }
  Table waveform(float slew);

private:
  std::string name_;
  TablePtr waveforms_;
};

} // namespace sta
