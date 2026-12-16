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

#include "TableModel.hh"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <utility>

#include "Delay.hh"
#include "Error.hh"
#include "EnumNameMap.hh"
#include "Format.hh"
#include "LibertyClass.hh"
#include "Liberty.hh"
#include "MinMax.hh"
#include "PocvMode.hh"
#include "TimingModel.hh"
#include "Transition.hh"
#include "Units.hh"

namespace sta {

static size_t
findValueIndex(float value,
               const float *values,
               size_t size);
static std::string
reportPvt(const LibertyCell *cell,
          const Pvt *pvt,
          int digits);
static void
appendSpaces(std::string &result,
             int count);

TimingModel::TimingModel(LibertyCell *cell) :
  cell_(cell)
{
}

////////////////////////////////////////////////////////////////

GateTableModel::GateTableModel(LibertyCell *cell,
                               TableModels *delay_models,
                               TableModels *slew_models,
                               ReceiverModelPtr receiver_model,
                               OutputWaveforms *output_waveforms) :
  GateTimingModel(cell),
  delay_models_(delay_models),
  slew_models_(slew_models),
  receiver_model_(std::move(receiver_model)),
  output_waveforms_(output_waveforms)
{
}

GateTableModel::GateTableModel(LibertyCell *cell,
                               TableModels *delay_models,
                               TableModels *slew_models) :
  GateTimingModel(cell),
  delay_models_(delay_models),
  slew_models_(slew_models),
  receiver_model_(nullptr),
  output_waveforms_(nullptr)
{
}

const TableModel *
GateTableModel::delayModel() const
{
  return delay_models_ ? delay_models_->model() : nullptr;
}

const TableModel *
GateTableModel::slewModel() const
{
  return slew_models_ ? slew_models_->model() : nullptr;;
}

void
GateTableModel::setIsScaled(bool is_scaled)
{
  if (delay_models_ && delay_models_->model())
    delay_models_->model()->setIsScaled(is_scaled);
  if (slew_models_ && slew_models_->model())
    slew_models_->model()->setIsScaled(is_scaled);
}

void
GateTableModel::gateDelay(const Pvt *pvt,
                          float in_slew,
                          float load_cap,
                          // return values
                          float &gate_delay,
                          float &drvr_slew) const
{
  if (delay_models_ && delay_models_->model())
    gate_delay = findValue(pvt, delay_models_->model(), in_slew, load_cap, 0.0);
  else
    gate_delay = 0.0;
  if (slew_models_ && slew_models_->model()) {
    drvr_slew = findValue(pvt, slew_models_->model(), in_slew, load_cap, 0.0);
    // Clip negative slews to zero.
    drvr_slew = std::max(drvr_slew, 0.0F);
  }
  else
    drvr_slew = 0.0;
}

void
GateTableModel::gateDelayPocv(const Pvt *pvt,
                              float in_slew,
                              float load_cap,
                              const MinMax *min_max,
                              PocvMode pocv_mode,
                              // return values
                              ArcDelay &gate_delay,
                              Slew &drvr_slew) const
{
  switch (pocv_mode) {
  case PocvMode::normal: {
    // Delay
    TableModel *std_dev_model = delay_models_->stdDev();
    if (std_dev_model == nullptr)
      std_dev_model = delay_models_->sigma(min_max);
    if (std_dev_model) {
      float std_dev = findValue(pvt, std_dev_model, in_slew, load_cap, 0.0);
      gate_delay.setStdDev(std_dev);
    }

    // Slew
    std_dev_model = slew_models_->stdDev();
    if (std_dev_model == nullptr)
      std_dev_model = slew_models_->sigma(min_max);
    if (std_dev_model) {
      float std_dev = findValue(pvt, std_dev_model, in_slew, load_cap, 0.0);
      drvr_slew.setStdDev(std_dev);
    }
    break;
  }
  case PocvMode::skew_normal: {
    // Delay
    if (delay_models_->meanShift()) {
      float mean_shift = findValue(pvt, delay_models_->meanShift(),
                                   in_slew, load_cap, 0.0);
      gate_delay.setMeanShift(mean_shift);
    }

    if (delay_models_->stdDev()) {
      float std_dev = findValue(pvt, delay_models_->stdDev(), in_slew, load_cap, 0.0);
      gate_delay.setStdDev(std_dev);
    }

    if (delay_models_->skewness()) {
      float skewness = findValue(pvt, delay_models_->skewness(), in_slew, load_cap, 0.0);
      gate_delay.setSkewness(skewness);
    }

    // Slew
    if (slew_models_->meanShift()) {
      float mean_shift = findValue(pvt, slew_models_->meanShift(),
                                   in_slew, load_cap, 0.0);
      drvr_slew.setMeanShift(mean_shift);
    }

    if (slew_models_->stdDev()) {
      float std_dev = findValue(pvt, slew_models_->stdDev(), in_slew, load_cap, 0.0);
      drvr_slew.setStdDev(std_dev);
    }

    if (slew_models_->skewness()) {
      float skewness = findValue(pvt, slew_models_->skewness(), in_slew, load_cap, 0.0);
      drvr_slew.setSkewness(skewness);
    }
    break;
  }
  default:
    break;
  }
}

std::string
GateTableModel::reportGateDelay(const Pvt *pvt,
                                float in_slew,
                                float load_cap,
                                const MinMax *min_max,
				PocvMode pocv_mode,
                                int digits) const
{
  std::string result = reportPvt(cell_, pvt, digits);
  result += reportTableLookup("Delay", pvt, delay_models_->model(), in_slew,
                              load_cap, 0.0, digits);
  if (pocv_mode != PocvMode::scalar) {
    if (delay_models_->sigma(min_max))
      result += reportTableLookup("Delay sigma(early)", pvt,
                                  delay_models_->sigma(min_max),
                                  in_slew, load_cap, 0.0, digits);
    if (delay_models_->sigma(EarlyLate::late()))
      result += reportTableLookup("Delay sigma(late)", pvt,
                                  delay_models_->sigma(min_max),
                                  in_slew, load_cap, 0.0, digits);
    result += '\n';

    result += reportTableLookup("Slew", pvt, slew_models_->model(), in_slew,
                                load_cap, 9.0, digits);

    if (slew_models_->sigma(EarlyLate::early()))
      result += reportTableLookup("Slew sigma(early)", pvt,
                                  slew_models_->sigma(min_max),
                                  in_slew, load_cap, 0.0, digits);
    if (slew_models_->sigma(EarlyLate::late()))
      result += reportTableLookup("Slew sigma(late)", pvt,
                                  slew_models_->sigma(min_max),
                                  in_slew, load_cap, 0.0, digits);
  }
  else {
    result += '\n';
    result += reportTableLookup("Slew", pvt, slew_models_->model(), in_slew,
                                load_cap, 9.0, digits);
  }

  float drvr_slew = findValue(pvt, slew_models_->model(), in_slew, load_cap, 0.0);
  if (drvr_slew < 0.0)
    result += "Negative slew clipped to 0.0\n";
  return result;
}

std::string
GateTableModel::reportTableLookup(std::string_view result_name,
                                  const Pvt *pvt,
                                  const TableModel *model,
                                  float in_slew,
                                  float load_cap,
                                  float related_out_cap,
                                  int digits) const
{
  if (model) {
    float axis_value1, axis_value2, axis_value3;
    findAxisValues(model, in_slew, load_cap, related_out_cap, axis_value1,
                   axis_value2, axis_value3);
    const LibertyLibrary *library = cell_->libertyLibrary();
    return model->reportValue(result_name, cell_, pvt, axis_value1, {},
                              axis_value2, axis_value3, library->units()->timeUnit(),
                              digits);
  }
  return "";
}

float
GateTableModel::findValue(const Pvt *pvt,
                          const TableModel *model,
                          float in_slew,
                          float load_cap,
                          float related_out_cap) const
{
  if (model) {
    float axis_value1, axis_value2, axis_value3;
    findAxisValues(model, in_slew, load_cap, related_out_cap, axis_value1,
                   axis_value2, axis_value3);
    return model->findValue(cell_, pvt, axis_value1, axis_value2, axis_value3);
  }
  else
    return 0.0;
}

void
GateTableModel::findAxisValues(const TableModel *model,
                               float in_slew,
                               float load_cap,
                               float related_out_cap,
                               // Return values.
                               float &axis_value1,
                               float &axis_value2,
                               float &axis_value3) const
{
  switch (model->order()) {
    case 0:
      axis_value1 = 0.0;
      axis_value2 = 0.0;
      axis_value3 = 0.0;
      break;
    case 1:
      axis_value1 = axisValue(model->axis1(), in_slew, load_cap, related_out_cap);
      axis_value2 = 0.0;
      axis_value3 = 0.0;
      break;
    case 2:
      axis_value1 = axisValue(model->axis1(), in_slew, load_cap, related_out_cap);
      axis_value2 = axisValue(model->axis2(), in_slew, load_cap, related_out_cap);
      axis_value3 = 0.0;
      break;
    case 3:
      axis_value1 = axisValue(model->axis1(), in_slew, load_cap, related_out_cap);
      axis_value2 = axisValue(model->axis2(), in_slew, load_cap, related_out_cap);
      axis_value3 = axisValue(model->axis3(), in_slew, load_cap, related_out_cap);
      break;
    default:
      axis_value1 = 0.0;
      axis_value2 = 0.0;
      axis_value3 = 0.0;
      criticalError(239, "unsupported table order");
  }
}

// Use slew/Cload for the highest Cload, which approximates output
// admittance as the "drive".
float
GateTableModel::driveResistance(const Pvt *pvt) const
{
  float slew, cap;
  maxCapSlew(0.0, pvt, slew, cap);
  return slew / cap;
}

void
GateTableModel::maxCapSlew(float in_slew,
                           const Pvt *pvt,
                           float &slew,
                           float &cap) const
{
  TableModel *model = slew_models_->model();
  const TableAxis *axis1 = model->axis1();
  const TableAxis *axis2 = model->axis2();
  const TableAxis *axis3 = model->axis3();
  if (axis1
      && axis1->variable() == TableAxisVariable::total_output_net_capacitance) {
    cap = axis1->axisValue(axis1->size() - 1);
    slew = findValue(pvt, model, in_slew, cap, 0.0);
  }
  else if (axis2
           && axis2->variable() == TableAxisVariable::total_output_net_capacitance) {
    cap = axis2->axisValue(axis2->size() - 1);
    slew = findValue(pvt, model, in_slew, cap, 0.0);
  }
  else if (axis3
           && axis3->variable() == TableAxisVariable::total_output_net_capacitance) {
    cap = axis3->axisValue(axis3->size() - 1);
    slew = findValue(pvt, model, in_slew, cap, 0.0);
  }
  else {
    // Table not dependent on capacitance.
    cap = 1.0;
    slew = 0.0;
  }
  // Clip negative slews to zero.
  slew = std::max(slew, 0.0F);
}

float
GateTableModel::axisValue(const TableAxis *axis,
                          float in_slew,
                          float load_cap,
                          float related_out_cap) const
{
  TableAxisVariable var = axis->variable();
  if (var == TableAxisVariable::input_transition_time
      || var == TableAxisVariable::input_net_transition)
    return in_slew;
  else if (var == TableAxisVariable::total_output_net_capacitance)
    return load_cap;
  else if (var == TableAxisVariable::related_out_total_output_net_capacitance)
    return related_out_cap;
  else {
    criticalError(240, "unsupported table axes");
    return 0.0;
  }
}

bool
GateTableModel::checkAxes(const TableModel *table)
{
  const TableAxis *axis1 = table->axis1();
  const TableAxis *axis2 = table->axis2();
  const TableAxis *axis3 = table->axis3();
  bool axis_ok = true;
  if (axis1)
    axis_ok &= checkAxis(axis1);
  if (axis2)
    axis_ok &= checkAxis(axis2);
  if (axis3)
    axis_ok &= checkAxis(axis3);
  return axis_ok;
}

bool
GateTableModel::checkAxis(const TableAxis *axis)
{
  TableAxisVariable var = axis->variable();
  return var == TableAxisVariable::total_output_net_capacitance
      || var == TableAxisVariable::input_transition_time
      || var == TableAxisVariable::input_net_transition
      || var == TableAxisVariable::related_out_total_output_net_capacitance;
}

////////////////////////////////////////////////////////////////

void
ReceiverModel::setCapacitanceModel(TableModel table_model,
                                   size_t segment,
                                   const RiseFall *rf)
{
  if ((segment + 1) * RiseFall::index_count > capacitance_models_.size())
    capacitance_models_.resize((segment + 1) * RiseFall::index_count);
  size_t idx = segment * RiseFall::index_count + rf->index();
  capacitance_models_[idx] = std::move(table_model);
}

bool
ReceiverModel::checkAxes(const TableModel *table)
{
  const TableAxis *axis1 = table->axis1();
  const TableAxis *axis2 = table->axis2();
  const TableAxis *axis3 = table->axis3();
  return (axis1 && axis1->variable() == TableAxisVariable::input_net_transition
          && axis2 == nullptr && axis3 == nullptr)
      || (axis1 && axis1->variable() == TableAxisVariable::input_net_transition
          && axis2
          && axis2->variable() == TableAxisVariable::total_output_net_capacitance
          && axis3 == nullptr)
      || (axis1
          && axis1->variable() == TableAxisVariable::total_output_net_capacitance
          && axis2 && axis2->variable() == TableAxisVariable::input_net_transition
          && axis3 == nullptr);
}

////////////////////////////////////////////////////////////////

CheckTableModel::CheckTableModel(LibertyCell *cell,
                                 TableModels *check_models) :
  CheckTimingModel(cell),
  check_models_(check_models)
{
}

const TableModel *
CheckTableModel::checkModel() const
{
  return check_models_ ? check_models_->model() : nullptr;
}

void
CheckTableModel::setIsScaled(bool is_scaled)
{
  check_models_->model()->setIsScaled(is_scaled);
}

ArcDelay
CheckTableModel::checkDelay(const Pvt *pvt,
                            float from_slew,
                            float to_slew,
                            float related_out_cap,
                            const MinMax *min_max,
			    PocvMode pocv_mode) const
{
  ArcDelay check_delay;
  if (check_models_) {
    float margin = findValue(pvt, check_models_->model(), from_slew,
                             to_slew, related_out_cap);
    check_delay.setMean(margin);

    switch (pocv_mode) {
    case PocvMode::normal: {
      TableModel *std_dev_model = check_models_->stdDev();
      if (std_dev_model == nullptr)
        std_dev_model = check_models_->sigma(min_max);
      if (std_dev_model) {
        float std_dev = findValue(pvt, std_dev_model, from_slew,
                                  to_slew, related_out_cap);
        check_delay.setStdDev(std_dev);
      }
      break;
    }
    case PocvMode::skew_normal: {
      if (check_models_->meanShift()) {
        float mean_shift = findValue(pvt, check_models_->meanShift(),
                                     from_slew, to_slew, related_out_cap);
        check_delay.setMeanShift(mean_shift);
      }
        
      if (check_models_->stdDev()) {
        float std_dev = findValue(pvt, check_models_->stdDev(),
                                  from_slew, to_slew, related_out_cap);
        check_delay.setStdDev(std_dev);
      }

      if (check_models_->skewness()) {
        float skewness = findValue(pvt, check_models_->skewness(),
                                   from_slew, to_slew, related_out_cap);
        check_delay.setSkewness(skewness);
      }
      break;
    }
    default:
      break;
    }
  }
  return check_delay;
}

float
CheckTableModel::findValue(const Pvt *pvt,
                           const TableModel *model,
                           float from_slew,
                           float to_slew,
                           float related_out_cap) const
{
  if (model) {
    float axis_value1, axis_value2, axis_value3;
    findAxisValues(model, from_slew, to_slew, related_out_cap, axis_value1,
                   axis_value2, axis_value3);
    return model->findValue(cell_, pvt, axis_value1, axis_value2, axis_value3);
  }
  else
    return 0.0;
}

std::string
CheckTableModel::reportCheckDelay(const Pvt *pvt,
                                  float from_slew,
                                  std::string_view from_slew_annotation,
                                  float to_slew,
                                  float related_out_cap,
                                  const MinMax *min_max,
				  PocvMode pocv_mode,
                                  int digits) const
{
  std::string result = reportTableDelay("Check", pvt, check_models_->model(),
                                        from_slew, from_slew_annotation, to_slew,
                                        related_out_cap, digits);
  switch (pocv_mode) {
  case PocvMode::normal:
  case PocvMode::skew_normal: {
    TableModel *check_table = check_models_->stdDev();
    if (check_table == nullptr)
      check_table = check_models_->sigma(min_max);
    if (check_table)
      result += reportTableDelay("Check sigma", pvt, check_table,
                                 from_slew, from_slew_annotation, to_slew,
                                 related_out_cap, digits);
    break;
  }
  default:
    break;
  }
  return result;
}

std::string
CheckTableModel::reportTableDelay(std::string_view result_name,
                                  const Pvt *pvt,
                                  const TableModel *model,
                                  float from_slew,
                                  std::string_view from_slew_annotation,
                                  float to_slew,
                                  float related_out_cap,
                                  int digits) const
{
  if (model) {
    float axis_value1, axis_value2, axis_value3;
    findAxisValues(model, from_slew, to_slew, related_out_cap, axis_value1,
                   axis_value2, axis_value3);
    std::string result = reportPvt(cell_, pvt, digits);
    const Unit *time_unit = cell_->libertyLibrary()->units()->timeUnit();
    result += model->reportValue(result_name, cell_, pvt,
                                 axis_value1, from_slew_annotation,
                                 axis_value2, axis_value3,
                                 time_unit, digits);
    return result;
  }
  return "";
}

void
CheckTableModel::findAxisValues(const TableModel *model,
                                float from_slew,
                                float to_slew,
                                float related_out_cap,
                                // Return values.
                                float &axis_value1,
                                float &axis_value2,
                                float &axis_value3) const
{
  switch (model->order()) {
  case 0:
    axis_value1 = 0.0;
    axis_value2 = 0.0;
    axis_value3 = 0.0;
    break;
  case 1:
    axis_value1 = axisValue(model->axis1(), from_slew, to_slew,
                            related_out_cap);
    axis_value2 = 0.0;
    axis_value3 = 0.0;
    break;
  case 2:
    axis_value1 = axisValue(model->axis1(), from_slew, to_slew,
                            related_out_cap);
    axis_value2 = axisValue(model->axis2(), from_slew, to_slew,
                            related_out_cap);
    axis_value3 = 0.0;
    break;
  case 3:
    axis_value1 = axisValue(model->axis1(), from_slew, to_slew,
                            related_out_cap);
    axis_value2 = axisValue(model->axis2(), from_slew, to_slew,
                            related_out_cap);
    axis_value3 = axisValue(model->axis3(), from_slew, to_slew,
                            related_out_cap);
    break;
  default:
    criticalError(241, "unsupported table order");
  }
}

float
CheckTableModel::axisValue(const TableAxis *axis,
                           float from_slew,
                           float to_slew,
                           float related_out_cap) const
{
  TableAxisVariable var = axis->variable();
  if (var == TableAxisVariable::related_pin_transition)
    return from_slew;
  else if (var == TableAxisVariable::constrained_pin_transition)
    return to_slew;
  else if (var == TableAxisVariable::related_out_total_output_net_capacitance)
    return related_out_cap;
  else {
    criticalError(242, "unsupported table axes");
    return 0.0;
  }
}

bool
CheckTableModel::checkAxes(const TableModel *table)
{
  const TableAxis *axis1 = table->axis1();
  const TableAxis *axis2 = table->axis2();
  const TableAxis *axis3 = table->axis3();
  bool axis_ok = true;
  if (axis1)
    axis_ok &= checkAxis(axis1);
  if (axis2)
    axis_ok &= checkAxis(axis2);
  if (axis3)
    axis_ok &= checkAxis(axis3);
  return axis_ok;
}

bool
CheckTableModel::checkAxis(const TableAxis *axis)
{
  TableAxisVariable var = axis->variable();
  return var == TableAxisVariable::constrained_pin_transition
      || var == TableAxisVariable::related_pin_transition
      || var == TableAxisVariable::related_out_total_output_net_capacitance;
}

////////////////////////////////////////////////////////////////

TableModels::TableModels() :
  model_(nullptr),
  sigma_{},
  std_dev_(nullptr),
  mean_shift_(nullptr),
  skewness_(nullptr)
{
}

TableModels::TableModels(TableModel *model) :
  model_(model),
  sigma_{},
  std_dev_(nullptr),
  mean_shift_(nullptr),
  skewness_(nullptr)
{
}

TableModels::~TableModels()
{
  TableModel *sigma_early = sigma_[EarlyLate::earlyIndex()];
  TableModel *sigma_late  = sigma_[EarlyLate::lateIndex()];
  if (sigma_early == sigma_late)
    delete sigma_early;
  else {
    delete sigma_early;
    delete sigma_late;
  }
}

void
TableModels::setModel(TableModel *model)
{
  model_.reset(model);
}

TableModel *
TableModels::sigma(const EarlyLate *early_late) const
{
  return sigma_[early_late->index()];
}

void
TableModels::setSigma(TableModel *table,
                      const EarlyLate *early_late)
{
  sigma_[early_late->index()] = table;
}

void
TableModels::setMeanShift(TableModel *table)
{
  mean_shift_.reset(table);
}

void
TableModels::setSkewness(TableModel *table)
{
  skewness_.reset(table);
}

void
TableModels::setStdDev(TableModel *table)
{
  std_dev_.reset(table);
}

////////////////////////////////////////////////////////////////

TableModel::TableModel() :
  table_(nullptr),
  tbl_template_(nullptr),
  scale_factor_type_(0),
  rf_index_(0),
  is_scaled_(false)
{
}

TableModel::TableModel(TablePtr table,
                       TableTemplate *tbl_template,
                       ScaleFactorType scale_factor_type,
                       const RiseFall *rf) :
  table_(std::move(table)),
  tbl_template_(tbl_template),
  scale_factor_type_(static_cast<int>(scale_factor_type)),
  rf_index_(rf->index()),
  is_scaled_(false)
{
}

int
TableModel::order() const
{
  return table_->order();
}

ScaleFactorType
TableModel::scaleFactorType() const
{
  return static_cast<ScaleFactorType>(scale_factor_type_);
}

void
TableModel::setScaleFactorType(ScaleFactorType type)
{
  scale_factor_type_ = static_cast<int>(type);
}

void
TableModel::setIsScaled(bool is_scaled)
{
  is_scaled_ = is_scaled;
}

const TableAxis *
TableModel::axis1() const
{
  return table_->axis1();
}

const TableAxis *
TableModel::axis2() const
{
  return table_->axis2();
}

const TableAxis *
TableModel::axis3() const
{
  return table_->axis3();
}

float
TableModel::value(size_t axis_index1,
                  size_t axis_index2,
                  size_t axis_index3) const
{
  return table_->value(axis_index1, axis_index2, axis_index3);
}

float
TableModel::findValue(float axis_value1,
                      float axis_value2,
                      float axis_value3) const
{
  return table_->findValue(axis_value1, axis_value2, axis_value3);
}

float
TableModel::findValue(const LibertyCell *cell,
                      const Pvt *pvt,
                      float axis_value1,
                      float axis_value2,
                      float axis_value3) const
{
  return table_->findValue(axis_value1, axis_value2, axis_value3)
      * scaleFactor(cell, pvt);
}

float
TableModel::scaleFactor(const LibertyCell *cell,
                        const Pvt *pvt) const
{
  if (is_scaled_)
    // Scaled tables are not derated because scale factors are wrt
    // nominal pvt.
    return 1.0F;
  else
    return cell->libertyLibrary()->scaleFactor(
        static_cast<ScaleFactorType>(scale_factor_type_), rf_index_, cell, pvt);
}

std::string
TableModel::reportValue(std::string_view result_name,
                        const LibertyCell *cell,
                        const Pvt *pvt,
                        float value1,
                        std::string_view comment1,
                        float value2,
                        float value3,
                        const Unit *table_unit,
                        int digits) const
{
  std::string result =
      table_->reportValue("Table value", cell, pvt, value1, comment1, value2, value3,
                          table_unit, digits);

  result += reportPvtScaleFactor(cell, pvt, digits);

  result.append(result_name);
  result += " = ";
  result +=
      table_unit->asString(findValue(cell, pvt, value1, value2, value3), digits);
  result += '\n';
  return result;
}

static std::string
reportPvt(const LibertyCell *cell,
          const Pvt *pvt,
          int digits)
{
  const LibertyLibrary *library = cell->libertyLibrary();
  if (pvt == nullptr)
    pvt = library->defaultOperatingConditions();
  if (pvt)
    return sta::format("P = {:.{}f} V = {:.{}f} T = {:.{}f}\n",
                       pvt->process(), digits,
                       pvt->voltage(), digits,
                       pvt->temperature(), digits);
  return "";
}

std::string
TableModel::reportPvtScaleFactor(const LibertyCell *cell,
                                 const Pvt *pvt,
                                 int digits) const
{
  if (pvt == nullptr)
    pvt = cell->libertyLibrary()->defaultOperatingConditions();
  if (pvt)
    return sta::formatRuntime("PVT scale factor = {:.{}f}\n",
                              scaleFactor(cell, pvt), digits);
  return "";
}

////////////////////////////////////////////////////////////////

FloatSeq *
Table::values() const
{
  return (order_ >= 1) ? const_cast<FloatSeq *>(&values_) : nullptr;
}

Table::Table() :
  order_(0),
  value_(0.0)
{
}

Table::Table(float value) :
  order_(0),
  value_(value)
{
}

Table::Table(FloatSeq *values,
             TableAxisPtr axis1) :
  order_(1),
  value_(0.0),
  values_(std::move(*values)),
  axis1_(std::move(axis1))
{
  delete values;
}

Table::Table(FloatSeq &&values,
             TableAxisPtr axis1,
             TableAxisPtr axis2,
             TableAxisPtr axis3) :
  order_(axis3 ? 3 : axis2 ? 2 : 1),
  value_(0.0),
  values_(std::move(values)),
  axis1_(std::move(axis1)),
  axis2_(std::move(axis2)),
  axis3_(std::move(axis3))
{
}

Table::Table(Table &&table) noexcept = default;

Table::Table(const Table &table) = default;

Table &
Table::operator=(Table &&table) noexcept = default;

void
Table::setScaleFactorType(ScaleFactorType)
{
}

void
Table::setIsScaled(bool)
{
}

float
Table::value(size_t axis_idx1,
             size_t axis_idx2,
             size_t axis_idx3) const
{
  if (order_ == 0)
    return value_;
  if (order_ == 1)
    return values_[axis_idx1];
  if (order_ == 2)
    return values_[axis_idx1 * axis2_->size() + axis_idx2];
  // order_ == 3
  size_t row = axis_idx1 * axis2_->size() + axis_idx2;
  return values_[row * axis3_->size() + axis_idx3];
}

float
Table::value(size_t index1) const
{
  if (order_ != 1 || values_.empty())
    return value_;
  return values_[index1];
}

float
Table::value(size_t axis_index1,
             size_t axis_index2) const
{
  size_t stride = (order_ == 3) ? axis3_->size() : axis2_->size();
  return values_[axis_index1 * stride + axis_index2];
}

float
Table::findValue(float axis_value1,
                 float axis_value2,
                 float axis_value3) const
{
  if (order_ == 0)
    return value_;
  if (order_ == 1)
    return findValue(axis_value1);
  if (order_ == 2)
    return findValueOrder2(axis_value1, axis_value2);
  else
    return findValueOrder3(axis_value1, axis_value2, axis_value3);
}

float
Table::findValueOrder2(float axis_value1,
                       float axis_value2) const
{
  size_t size1 = axis1_->size();
  size_t size2 = axis2_->size();
  if (size1 == 1) {
    if (size2 == 1)
      return value(0, 0);
    size_t axis_index2 = axis2_->findAxisIndex(axis_value2);
    double x2 = axis_value2;
    double y00 = value(0, axis_index2);
    double x2l = axis2_->axisValue(axis_index2);
    double x2u = axis2_->axisValue(axis_index2 + 1);
    double dx2 = (x2 - x2l) / (x2u - x2l);
    double y01 = value(0, axis_index2 + 1);
    return (1 - dx2) * y00 + dx2 * y01;
  }
  if (size2 == 1) {
    size_t axis_index1 = axis1_->findAxisIndex(axis_value1);
    double x1 = axis_value1;
    double y00 = value(axis_index1, 0);
    double x1l = axis1_->axisValue(axis_index1);
    double x1u = axis1_->axisValue(axis_index1 + 1);
    double dx1 = (x1 - x1l) / (x1u - x1l);
    double y10 = value(axis_index1 + 1, 0);
    return (1 - dx1) * y00 + dx1 * y10;
  }
  size_t axis_index1 = axis1_->findAxisIndex(axis_value1);
  size_t axis_index2 = axis2_->findAxisIndex(axis_value2);
  double x1 = axis_value1;
  double x2 = axis_value2;
  double y00 = value(axis_index1, axis_index2);
  double x1l = axis1_->axisValue(axis_index1);
  double x1u = axis1_->axisValue(axis_index1 + 1);
  double dx1 = (x1 - x1l) / (x1u - x1l);
  double y10 = value(axis_index1 + 1, axis_index2);
  double y11 = value(axis_index1 + 1, axis_index2 + 1);
  double x2l = axis2_->axisValue(axis_index2);
  double x2u = axis2_->axisValue(axis_index2 + 1);
  double dx2 = (x2 - x2l) / (x2u - x2l);
  double y01 = value(axis_index1, axis_index2 + 1);
  return (1 - dx1) * (1 - dx2) * y00
    + dx1 * (1 - dx2) * y10
    + dx1 * dx2 * y11
    + (1 - dx1) * dx2 * y01;
}

float
Table::findValueOrder3(float axis_value1,
                       float axis_value2,
                       float axis_value3) const
{
  size_t axis_index1 = axis1_->findAxisIndex(axis_value1);
  size_t axis_index2 = axis2_->findAxisIndex(axis_value2);
  size_t axis_index3 = axis3_->findAxisIndex(axis_value3);
  double x1 = axis_value1;
  double x2 = axis_value2;
  double x3 = axis_value3;
  double dx1 = 0.0;
  double dx2 = 0.0;
  double dx3 = 0.0;
  double y000 = value(axis_index1, axis_index2, axis_index3);
  double y001 = 0.0;
  double y010 = 0.0;
  double y011 = 0.0;
  double y100 = 0.0;
  double y101 = 0.0;
  double y110 = 0.0;
  double y111 = 0.0;

  if (axis1_->size() != 1) {
    double x1l = axis1_->axisValue(axis_index1);
    double x1u = axis1_->axisValue(axis_index1 + 1);
    dx1 = (x1 - x1l) / (x1u - x1l);
    y100 = value(axis_index1 + 1, axis_index2, axis_index3);
    if (axis3_->size() != 1)
      y101 = value(axis_index1 + 1, axis_index2, axis_index3 + 1);
    if (axis2_->size() != 1) {
      y110 = value(axis_index1 + 1, axis_index2 + 1, axis_index3);
      if (axis3_->size() != 1)
        y111 = value(axis_index1 + 1, axis_index2 + 1, axis_index3 + 1);
    }
  }
  if (axis2_->size() != 1) {
    double x2l = axis2_->axisValue(axis_index2);
    double x2u = axis2_->axisValue(axis_index2 + 1);
    dx2 = (x2 - x2l) / (x2u - x2l);
    y010 = value(axis_index1, axis_index2 + 1, axis_index3);
    if (axis3_->size() != 1)
      y011 = value(axis_index1, axis_index2 + 1, axis_index3 + 1);
  }
  if (axis3_->size() != 1) {
    double x3l = axis3_->axisValue(axis_index3);
    double x3u = axis3_->axisValue(axis_index3 + 1);
    dx3 = (x3 - x3l) / (x3u - x3l);
    y001 = value(axis_index1, axis_index2, axis_index3 + 1);
  }

  return (1 - dx1) * (1 - dx2) * (1 - dx3) * y000
      + (1 - dx1) * (1 - dx2) * dx3 * y001 + (1 - dx1) * dx2 * (1 - dx3) * y010
      + (1 - dx1) * dx2 * dx3 * y011 + dx1 * (1 - dx2) * (1 - dx3) * y100
      + dx1 * (1 - dx2) * dx3 * y101 + dx1 * dx2 * (1 - dx3) * y110
      + dx1 * dx2 * dx3 * y111;
}

void
Table::findValue(float axis_value1,
                 float &value,
                 bool &extrapolated) const
{
  if (axis1_->size() == 1) {
    value = this->value(0);
    extrapolated = false;
    return;
  }
  size_t axis_index1 = axis1_->findAxisIndex(axis_value1);
  double x1 = axis_value1;
  double x1l = axis1_->axisValue(axis_index1);
  double x1u = axis1_->axisValue(axis_index1 + 1);
  double y1 = this->value(axis_index1);
  double y2 = this->value(axis_index1 + 1);
  double dx1 = (x1 - x1l) / (x1u - x1l);
  value = (1 - dx1) * y1 + dx1 * y2;
  extrapolated = (axis_value1 < x1l || axis_value1 > x1u);
}

float
Table::findValue(float axis_value1) const
{
  if (axis1_->size() == 1)
    return value(0);
  size_t axis_index1 = axis1_->findAxisIndex(axis_value1);
  double x1 = axis_value1;
  double x1l = axis1_->axisValue(axis_index1);
  double x1u = axis1_->axisValue(axis_index1 + 1);
  double y1 = value(axis_index1);
  double y2 = value(axis_index1 + 1);
  double dx1 = (x1 - x1l) / (x1u - x1l);
  return (1 - dx1) * y1 + dx1 * y2;
}

float
Table::findValueClip(float axis_value1) const
{
  if (axis1_->size() == 1)
    return value(0);
  size_t axis_index1 = axis1_->findAxisIndex(axis_value1);
  double x1 = axis_value1;
  double x1l = axis1_->axisValue(axis_index1);
  double x1u = axis1_->axisValue(axis_index1 + 1);
  if (x1 < x1l)
    return 0.0;
  if (x1 > x1u)
    return value(axis1_->size() - 1);
  double y1 = value(axis_index1);
  double y2 = value(axis_index1 + 1);
  double dx1 = (x1 - x1l) / (x1u - x1l);
  return (1 - dx1) * y1 + dx1 * y2;
}

float
Table::findValue(const LibertyLibrary *,
                 const LibertyCell *,
                 const Pvt *,
                 float axis_value1,
                 float axis_value2,
                 float axis_value3) const
{
  return findValue(axis_value1, axis_value2, axis_value3);
}

std::string
Table::reportValue(std::string_view result_name,
                   const LibertyCell *cell,
                   const Pvt *,
                   float value1,
                   std::string_view comment1,
                   float value2,
                   float value3,
                   const Unit *table_unit,
                   int digits) const
{
  switch (order_) {
    case 0:
      return reportValueOrder0(result_name, comment1, table_unit, digits);
    case 1:
      return reportValueOrder1(result_name, cell, value1, comment1, value2, value3,
                               table_unit, digits);
    case 2:
      return reportValueOrder2(result_name, cell, value1, comment1, value2, value3,
                               table_unit, digits);
    case 3:
      return reportValueOrder3(result_name, cell, value1, comment1, value2, value3,
                               table_unit, digits);
    default:
      return "";
  }
}

std::string
Table::reportValueOrder0(std::string_view result_name,
                         std::string_view comment1,
                         const Unit *table_unit,
                         int digits) const
{
  std::string result(result_name);
  result += " constant = ";
  result += table_unit->asString(value_, digits);
  result.append(comment1);
  result += '\n';
  return result;
}

std::string
Table::reportValueOrder1(std::string_view result_name,
                         const LibertyCell *cell,
                         float value1,
                         std::string_view comment1,
                         float value2,
                         float value3,
                         const Unit *table_unit,
                         int digits) const
{
  const Units *units = cell->libertyLibrary()->units();
  const Unit *unit1 = axis1_->unit(units);
  std::string result = "Table is indexed by\n  ";
  result += axis1_->variableString();
  result += " = ";
  result += unit1->asString(value1, digits);
  result.append(comment1);
  result += '\n';
  if (axis1_->size() != 1) {
    size_t index1 = axis1_->findAxisIndex(value1);
    result += "  ";
    result += unit1->asString(axis1_->axisValue(index1), digits);
    result += "      ";
    result += unit1->asString(axis1_->axisValue(index1 + 1), digits);
    result += '\n';
    result += "    --------------------\n";
    result += "| ";
    result += table_unit->asString(value(index1), digits);
    result += "     ";
    result += table_unit->asString(value(index1 + 1), digits);
    result += '\n';
  }
  result.append(result_name);
  result += " = ";
  result += table_unit->asString(findValue(value1, value2, value3), digits);
  result += '\n';
  return result;
}

std::string
Table::reportValueOrder2(std::string_view result_name,
                         const LibertyCell *cell,
                         float value1,
                         std::string_view comment1,
                         float value2,
                         float value3,
                         const Unit *table_unit,
                         int digits) const
{
  const Units *units = cell->libertyLibrary()->units();
  const Unit *unit1 = axis1_->unit(units);
  const Unit *unit2 = axis2_->unit(units);
  std::string result = "------- ";
  result += axis1_->variableString();
  result += " = ";
  result += unit1->asString(value1, digits);
  result.append(comment1);
  result += '\n';
  result += "|       ";
  result += axis2_->variableString();
  result += " = ";
  result += unit2->asString(value2, digits);
  result += '\n';
  size_t index1 = axis1_->findAxisIndex(value1);
  size_t index2 = axis2_->findAxisIndex(value2);
  result += "|        ";
  result += unit2->asString(axis2_->axisValue(index2), digits);
  if (axis2_->size() != 1) {
    result += "     ";
    result += unit2->asString(axis2_->axisValue(index2 + 1), digits);
  }
  result += '\n';
  result += "v      --------------------\n";
  result += unit1->asString(axis1_->axisValue(index1), digits);
  result += " | ";
  result += table_unit->asString(value(index1, index2), digits);
  if (axis2_->size() != 1) {
    result += "     ";
    result += table_unit->asString(value(index1, index2 + 1), digits);
  }
  result += '\n';
  if (axis1_->size() != 1) {
    result += unit1->asString(axis1_->axisValue(index1 + 1), digits);
    result += " | ";
    result += table_unit->asString(value(index1 + 1, index2), digits);
    if (axis2_->size() != 1) {
      result += "     ";
      result += table_unit->asString(value(index1 + 1, index2 + 1), digits);
    }
  }
  result += '\n';
  result.append(result_name);
  result += " = ";
  result += table_unit->asString(findValue(value1, value2, value3), digits);
  result += '\n';
  return result;
}

std::string
Table::reportValueOrder3(std::string_view result_name,
                         const LibertyCell *cell,
                         float value1,
                         std::string_view comment1,
                         float value2,
                         float value3,
                         const Unit *table_unit,
                         int digits) const
{
  const Units *units = cell->libertyLibrary()->units();
  const Unit *unit1 = axis1_->unit(units);
  const Unit *unit2 = axis2_->unit(units);
  const Unit *unit3 = axis3_->unit(units);
  std::string result = "   --------- ";
  result += axis1_->variableString();
  result += " = ";
  result += unit1->asString(value1, digits);
  result.append(comment1);
  result += '\n';
  result += "   |    ---- ";
  result += axis2_->variableString();
  result += " = ";
  result += unit2->asString(value2, digits);
  result += '\n';
  result += "   |    |    ";
  result += axis3_->variableString();
  result += " = ";
  result += unit3->asString(value3, digits);
  result += '\n';
  size_t axis_index1 = axis1_->findAxisIndex(value1);
  size_t axis_index2 = axis2_->findAxisIndex(value2);
  size_t axis_index3 = axis3_->findAxisIndex(value3);
  result += "   |    |    ";
  result += unit3->asString(axis3_->axisValue(axis_index3), digits);
  if (axis3_->size() != 1) {
    result += "     ";
    result += unit3->asString(axis3_->axisValue(axis_index3 + 1), digits);
  }
  result += '\n';
  result += "   v    |    --------------------\n";
  if (axis1_->size() != 1) {
    result += ' ';
    result += unit1->asString(axis1_->axisValue(axis_index1 + 1), digits);
    result += "   v   / ";
    result += table_unit->asString(value(axis_index1 + 1, axis_index2, axis_index3),
                                   digits);
    if (axis3_->size() != 1) {
      result += "     ";
      result += table_unit->asString(
          value(axis_index1 + 1, axis_index2, axis_index3 + 1), digits);
    }
  }
  else {
    appendSpaces(result, digits + 3);
    result += "   v   / ";
  }
  result += '\n';
  result += unit1->asString(axis1_->axisValue(axis_index1), digits);
  result += "  ";
  result += unit2->asString(axis2_->axisValue(axis_index2), digits);
  result += " | ";
  result +=
      table_unit->asString(value(axis_index1, axis_index2, axis_index3), digits);
  if (axis3_->size() != 1) {
    result += "     ";
    result += table_unit->asString(value(axis_index1, axis_index2, axis_index3 + 1),
                                   digits);
  }
  result += '\n';
  result += "           |/ ";
  if (axis1_->size() != 1 && axis2_->size() != 1) {
    result += table_unit->asString(
        value(axis_index1 + 1, axis_index2 + 1, axis_index3), digits);
    if (axis3_->size() != 1) {
      result += "     ";
      result += table_unit->asString(
          value(axis_index1 + 1, axis_index2 + 1, axis_index3 + 1), digits);
    }
  }
  result += '\n';
  result += "      ";
  result += unit2->asString(axis2_->axisValue(axis_index2 + 1), digits);
  result += " | ";
  if (axis2_->size() != 1) {
    result += table_unit->asString(value(axis_index1, axis_index2 + 1, axis_index3),
                                   digits);
    if (axis3_->size() != 1) {
      result += "     ";
      result += table_unit->asString(
          value(axis_index1, axis_index2 + 1, axis_index3 + 1), digits);
    }
  }
  result += '\n';
  result.append(result_name);
  result += " = ";
  result += table_unit->asString(findValue(value1, value2, value3), digits);
  result += '\n';
  return result;
}

void
Table::report(const Units *units,
              Report *report) const
{
  int digits = 4;
  const Unit *table_unit = units->timeUnit();
  if (order_ == 0) {
    report->report("{}", table_unit->asString(value_, digits));
    return;
  }
  if (order_ == 1) {
    const Unit *unit1 = axis1_->unit(units);
    report->report("{}", tableVariableString(axis1_->variable()));
    report->report("------------------------------");
    std::string line;
    for (size_t index1 = 0; index1 < axis1_->size(); index1++) {
      line += unit1->asString(axis1_->axisValue(index1), digits);
      line += ' ';
    }
    report->reportLine(line);
    line.clear();
    for (size_t index1 = 0; index1 < axis1_->size(); index1++) {
      line += table_unit->asString(value(index1), digits);
      line += ' ';
    }
    report->reportLine(line);
    return;
  }
  if (order_ == 2) {
    const Unit *unit1 = axis1_->unit(units);
    const Unit *unit2 = axis2_->unit(units);
    report->report("{}", tableVariableString(axis2_->variable()));
    report->report("     ------------------------------");
    std::string line = "     ";
    for (size_t index2 = 0; index2 < axis2_->size(); index2++) {
      line += unit2->asString(axis2_->axisValue(index2), digits);
      line += ' ';
    }
    report->reportLine(line);
    for (size_t index1 = 0; index1 < axis1_->size(); index1++) {
      line = unit1->asString(axis1_->axisValue(index1), digits);
      line += " |";
      for (size_t index2 = 0; index2 < axis2_->size(); index2++) {
        line += table_unit->asString(value(index1, index2), digits);
        line += ' ';
      }
      report->reportLine(line);
    }
    return;
  }
  // order_ == 3
  const Unit *unit1 = axis1_->unit(units);
  const Unit *unit2 = axis2_->unit(units);
  const Unit *unit3 = axis3_->unit(units);
  for (size_t axis_index1 = 0; axis_index1 < axis1_->size(); axis_index1++) {
    report->report("{} {}", tableVariableString(axis1_->variable()),
                   unit1->asString(axis1_->axisValue(axis_index1), digits));
    report->report("{}", tableVariableString(axis3_->variable()));
    report->report("     ------------------------------");
    std::string line = "     ";
    for (size_t axis_index3 = 0; axis_index3 < axis3_->size(); axis_index3++) {
      line += unit3->asString(axis3_->axisValue(axis_index3), digits);
      line += ' ';
    }
    report->reportLine(line);
    for (size_t axis_index2 = 0; axis_index2 < axis2_->size(); axis_index2++) {
      line = unit2->asString(axis2_->axisValue(axis_index2), digits);
      line += " |";
      for (size_t axis_index3 = 0; axis_index3 < axis3_->size(); axis_index3++) {
        line += table_unit->asString(value(axis_index1, axis_index2, axis_index3),
                                     digits);
        line += ' ';
      }
      report->reportLine(line);
    }
  }
}

static void
appendSpaces(std::string &result,
             int count)
{
  while (count--)
    result += ' ';
}

////////////////////////////////////////////////////////////////

TableAxis::TableAxis(TableAxisVariable variable,
                     FloatSeq &&values) :
  variable_(variable),
  values_(std::move(values))
{
}

float
TableAxis::min() const
{
  if (!values_.empty())
    return values_[0];
  else
    return 0.0;
}

float
TableAxis::max() const
{
  size_t size = values_.size();
  if (size > 0)
    return values_[values_.size() - 1];
  else
    return 0.0;
}

bool
TableAxis::inBounds(float value) const
{
  size_t size = values_.size();
  return size > 1 && value >= values_[0] && value <= values_[size - 1];
}

size_t
TableAxis::findAxisIndex(float value) const
{
  return findValueIndex(value, values_.data(), values_.size());
}

// Bisection search.
// Assumes values are monotonically increasing.
static size_t
findValueIndex(float value,
               const float *values,
               size_t size)
{
  if (size <= 1 || value <= values[0])
    return 0;
  else if (value >= values[size - 1])
    // Return max_index-1 for value too large so interpolation pts are index,index+1.
    return size - 2;
  else {
    size_t lower = 0;
    size_t upper = size - 1;
    while (upper - lower > 1) {
      size_t mid = (upper + lower) >> 1;
      if (value >= values[mid])
        lower = mid;
      else
        upper = mid;
    }
    return lower;
  }
}

void
TableAxis::findAxisIndex(float value,
                         // Return values.
                         size_t &index,
                         bool &exists) const
{
  size_t size = values_.size();
  if (size != 0 && value >= values_[0] && value <= values_[size - 1]) {
    int lower = -1;
    int upper = size;
    while (upper - lower > 1) {
      int mid = (upper + lower) >> 1;
      if (value == values_[mid]) {
        index = mid;
        exists = true;
        return;
      }
      if (value > values_[mid])
        lower = mid;
      else
        upper = mid;
    }
  }
  exists = false;
}

size_t
TableAxis::findAxisClosestIndex(float value) const
{
  size_t size = values_.size();
  if (size <= 1 || value <= values_[0])
    return 0;
  else if (value >= values_[size - 1])
    return size - 1;
  else {
    size_t lower = 0;
    size_t upper = size - 1;
    while (upper - lower > 1) {
      size_t mid = (upper + lower) >> 1;
      if (value >= values_[mid])
        lower = mid;
      else
        upper = mid;
    }
    if ((value - values_[lower]) < (values_[upper] - value))
      return lower;
    else
      return upper;
  }
}

std::string_view
TableAxis::variableString() const
{
  return tableVariableString(variable_);
}

const Unit *
TableAxis::unit(const Units *units)
{
  return tableVariableUnit(variable_, units);
}

////////////////////////////////////////////////////////////////

static EnumNameMap<TableAxisVariable> table_axis_variable_map = {
    {TableAxisVariable::total_output_net_capacitance,
     "total_output_net_capacitance"},
    {TableAxisVariable::equal_or_opposite_output_net_capacitance,
     "equal_or_opposite_output_net_capacitance"},
    {TableAxisVariable::input_net_transition, "input_net_transition"},
    {TableAxisVariable::input_transition_time, "input_transition_time"},
    {TableAxisVariable::related_pin_transition, "related_pin_transition"},
    {TableAxisVariable::constrained_pin_transition, "constrained_pin_transition"},
    {TableAxisVariable::output_pin_transition, "output_pin_transition"},
    {TableAxisVariable::connect_delay, "connect_delay"},
    {TableAxisVariable::related_out_total_output_net_capacitance,
     "related_out_total_output_net_capacitance"},
    {TableAxisVariable::time, "time"},
    {TableAxisVariable::iv_output_voltage, "iv_output_voltage"},
    {TableAxisVariable::input_noise_width, "input_noise_width"},
    {TableAxisVariable::input_noise_height, "input_noise_height"},
    {TableAxisVariable::input_voltage, "input_voltage"},
    {TableAxisVariable::output_voltage, "output_voltage"},
    {TableAxisVariable::path_depth, "path_depth"},
    {TableAxisVariable::path_distance, "path_distance"},
    {TableAxisVariable::normalized_voltage, "normalized_voltage"}};

TableAxisVariable
stringTableAxisVariable(std::string_view variable)
{
  return table_axis_variable_map.find(variable, TableAxisVariable::unknown);
}

std::string_view
tableVariableString(TableAxisVariable variable)
{
  return table_axis_variable_map.find(variable);
}

const Unit *
tableVariableUnit(TableAxisVariable variable,
                  const Units *units)
{
  switch (variable) {
    case TableAxisVariable::total_output_net_capacitance:
    case TableAxisVariable::related_out_total_output_net_capacitance:
    case TableAxisVariable::equal_or_opposite_output_net_capacitance:
      return units->capacitanceUnit();
    case TableAxisVariable::input_net_transition:
    case TableAxisVariable::input_transition_time:
    case TableAxisVariable::related_pin_transition:
    case TableAxisVariable::constrained_pin_transition:
    case TableAxisVariable::output_pin_transition:
    case TableAxisVariable::connect_delay:
    case TableAxisVariable::time:
    case TableAxisVariable::input_noise_height:
      return units->timeUnit();
    case TableAxisVariable::input_voltage:
    case TableAxisVariable::output_voltage:
    case TableAxisVariable::iv_output_voltage:
    case TableAxisVariable::input_noise_width:
      return units->voltageUnit();
    case TableAxisVariable::path_distance:
      return units->distanceUnit();
    case TableAxisVariable::path_depth:
    case TableAxisVariable::normalized_voltage:
    case TableAxisVariable::unknown:
      return units->scalarUnit();
  }
  // Prevent warnings from lame compilers.
  return nullptr;
}

////////////////////////////////////////////////////////////////

static float
interpLinear(float x,
             double x_lo,
             double x_hi,
             double y_lo,
             double y_hi)
{
  const double dx = (static_cast<double>(x) - x_lo) / (x_hi - x_lo);
  return (1.0 - dx) * y_lo + dx * y_hi;
}

template <typename T>
static T
interpBilinear(T dx1, T dx2, T y00, T y01, T y10, T y11)
{
  return (T(1) - dx1) * (T(1) - dx2) * y00
    + dx1 * (T(1) - dx2) * y10
    + dx1 * dx2 * y11
    + (T(1) - dx1) * dx2 * y01;
}

struct OutputWaveforms::Stencil
{
  const OutputWaveforms &ow;
  size_t w[4];
  double dx1;
  double dx2;

  Stencil(const OutputWaveforms &ow,
          float slew,
          float cap) :
    ow(ow)
  {
    auto axisFrac = [](const TableAxis *axis, float value, size_t &idx) {
      const float *vals = axis->values().data();
      idx = findValueIndex(value, vals, axis->size());
      const double x_lo = vals[idx];
      return (static_cast<double>(value) - x_lo)
        / (static_cast<double>(vals[idx + 1]) - x_lo);
    };
    size_t si = 0;
    size_t ci = 0;
    dx1 = axisFrac(ow.slew_axis_.get(), slew, si);
    dx2 = axisFrac(ow.cap_axis_.get(), cap, ci);
    const size_t n = ow.cap_axis_->size();
    w[0] = si * n + ci;
    w[1] = w[0] + 1;
    w[2] = w[0] + n;
    w[3] = w[2] + 1;
  }

  double blend(double y00, double y01, double y10, double y11) const
  {
    return interpBilinear(dx1, dx2, y00, y01, y10, y11);
  }

  double blend(const double y[4]) const
  {
    return blend(y[0], y[1], y[2], y[3]);
  }

  double voltageTime(double volt) const
  {
    const float v = static_cast<float>(volt);
    auto corner = [&](size_t idx) -> float {
      const uint32_t begin = ow.offsets_[idx];
      const float *volts = ow.voltages_.data() + begin;
      const float *times = ow.times_.data() + begin;
      const size_t i = findValueIndex(v, volts, ow.offsets_[idx + 1] - begin);
      return times[i]
        + (times[i + 1] - times[i]) * (v - volts[i]) / (volts[i + 1] - volts[i]);
    };
    return blend(corner(w[0]), corner(w[1]), corner(w[2]), corner(w[3]));
  }

  float timeVoltage(float time) const
  {
    double v_lo = 0.0;
    double v_hi = ow.vdd_;
    while (v_hi - v_lo > .001) {
      const double v_mid = (v_hi + v_lo) * 0.5;
      if (time > voltageTime(v_mid))
        v_lo = v_mid;
      else
        v_hi = v_mid;
    }
    return (v_hi + v_lo) * 0.5;
  }

  float voltageCurrent(float volt) const
  {
    auto corner = [&](size_t idx) -> double {
      const uint32_t begin = ow.offsets_[idx];
      const size_t size = ow.offsets_[idx + 1] - begin;
      const float *volts = ow.voltages_.data() + begin;
      const float *currents = ow.currents_.data() + begin;
      if (size == 1)
        return currents[0];
      if (volt < volts[0])
        return 0.0;
      if (volt > volts[size - 1])
        return currents[size - 1];
      const size_t i = findValueIndex(volt, volts, size);
      return interpLinear(volt, volts[i], volts[i + 1],
                          currents[i], currents[i + 1]);
    };
    return blend(corner(w[0]), corner(w[1]), corner(w[2]), corner(w[3]));
  }

  template <typename Fn>
  Table sample(size_t count,
               TableAxisVariable axis_var,
               Fn &&sample_fn) const
  {
    FloatSeq axis_vals;
    FloatSeq vals;
    axis_vals.reserve(count);
    vals.reserve(count);
    for (size_t i = 0; i < count; i++) {
      auto [ax, val] = sample_fn(i * ow.vdd_ / voltage_waveform_step_count_);
      axis_vals.push_back(ax);
      vals.push_back(val);
    }
    return Table(std::move(vals),
                 std::make_shared<TableAxis>(axis_var, std::move(axis_vals)));
  }
};

OutputWaveforms::OutputWaveforms(TableAxisPtr slew_axis,
                                 TableAxisPtr cap_axis,
                                 const RiseFall *rf,
                                 std::vector<uint32_t> &&offsets,
                                 FloatSeq &&times,
                                 FloatSeq &&currents,
                                 FloatSeq &&ref_times) :
  slew_axis_(std::move(slew_axis)),
  cap_axis_(std::move(cap_axis)),
  rf_(rf),
  offsets_(std::move(offsets)),
  times_(std::move(times)),
  currents_(std::move(currents)),
  ref_times_(std::move(ref_times))
{
}

bool
OutputWaveforms::checkAxes(const TableTemplate *tbl_template)
{
  const TableAxis *axis1 = tbl_template->axis1();
  const TableAxis *axis2 = tbl_template->axis2();
  const TableAxis *axis3 = tbl_template->axis3();
  if (!axis1 || !axis2)
    return false;
  const TableAxisVariable var1 = axis1->variable();
  const TableAxisVariable var2 = axis2->variable();
  if (!axis3)
    return var1 == TableAxisVariable::input_net_transition
      && var2 == TableAxisVariable::time;
  return axis3->variable() == TableAxisVariable::time
    && ((var1 == TableAxisVariable::input_net_transition
         && var2 == TableAxisVariable::total_output_net_capacitance)
        || (var1 == TableAxisVariable::total_output_net_capacitance
            && var2 == TableAxisVariable::input_net_transition));
}

void
OutputWaveforms::ensureVoltageWaveforms(float vdd)
{
  if (!voltages_.empty())
    return;
  vdd_ = vdd;
  voltages_.resize(times_.size());
  const size_t cap_count = cap_axis_->size();
  // Fall currents are negative; negate dv so voltages ascend 0.0 -> vdd_.
  const bool invert = (rf_ == RiseFall::fall());
  for (size_t s = 0; s < slew_axis_->size(); s++) {
    for (size_t c = 0; c < cap_count; c++) {
      const size_t w = s * cap_count + c;
      const uint32_t begin = offsets_[w];
      const uint32_t end = offsets_[w + 1];
      if (begin >= end)
        continue;
      const float cap = cap_axis_->axisValue(c);
      float voltage = 0.0F;
      voltages_[begin] = 0.0F;
      for (uint32_t i = begin + 1; i < end - 1; i++) {
        const float dv = (currents_[i] + currents_[i - 1]) / 2.0
          * (times_[i] - times_[i - 1]) / cap;
        voltage += invert ? -dv : dv;
        voltages_[i] = voltage;
      }
      voltages_[end - 1] = vdd_;
    }
  }
}

Table
OutputWaveforms::currentWaveform(float slew,
                                 float cap)
{
  const Stencil st(*this, slew, cap);
  return st.sample(voltage_waveform_step_count_ + 1, TableAxisVariable::time,
                   [&](float v) {
                     return std::pair{static_cast<float>(st.voltageTime(v)),
                                      st.voltageCurrent(v)};
                   });
}

Table
OutputWaveforms::rawWaveform(const FloatSeq &vals,
                             float slew,
                             float cap) const
{
  if (vals.empty())
    return Table();
  const size_t w = slew_axis_->findAxisClosestIndex(slew) * cap_axis_->size()
    + cap_axis_->findAxisClosestIndex(cap);
  const uint32_t begin = offsets_[w];
  const uint32_t end = offsets_[w + 1];
  if (begin >= end)
    return Table();
  return Table(FloatSeq(vals.begin() + begin, vals.begin() + end),
               std::make_shared<TableAxis>(
                 TableAxisVariable::time,
                 FloatSeq(times_.begin() + begin, times_.begin() + end)));
}

Table
OutputWaveforms::currentWaveformRaw(float slew,
                                    float cap)
{
  return rawWaveform(currents_, slew, cap);
}

float
OutputWaveforms::timeCurrent(float slew,
                             float cap,
                             float time)
{
  // Current waveform is not monotonic, so use volt/current correspondence.
  const Stencil st(*this, slew, cap);
  return st.voltageCurrent(st.timeVoltage(time));
}

float
OutputWaveforms::timeVoltage(float slew,
                             float cap,
                             float time)
{
  return Stencil(*this, slew, cap).timeVoltage(time);
}

float
OutputWaveforms::voltageCurrent(float slew,
                                float cap,
                                float volt)
{
  return Stencil(*this, slew, cap).voltageCurrent(volt);
}

OutputWaveforms::LinearCurrent
OutputWaveforms::voltageCurrentLinear(float slew,
                                      float cap,
                                      float volt,
                                      float v_lo,
                                      float v_hi)
{
  const Stencil st(*this, slew, cap);
  // Probed volt may sit outside [v_lo, v_hi] after a rail clamp; all three
  // points stay in one findValueClip piece iff [v_min, v_max] does.
  const float v_min = std::min({v_lo, v_hi, volt});
  const float v_max = std::max({v_lo, v_hi, volt});
  double y_v[4]{};
  double y_lo[4]{};
  double y_hi[4]{};
  for (int i = 0; i < 4; i++) {
    const uint32_t begin = offsets_[st.w[i]];
    const size_t size = offsets_[st.w[i] + 1] - begin;
    const float *volts = voltages_.data() + begin;
    const float *currents = currents_.data() + begin;
    if (size <= 1) {
      y_v[i] = y_lo[i] = y_hi[i] = currents[0];
      continue;
    }
    if (v_min < volts[0]) {
      if (v_max >= volts[0])
        return {};
      y_v[i] = y_lo[i] = y_hi[i] = 0.0;
      continue;
    }
    if (v_max > volts[size - 1]) {
      if (v_min <= volts[size - 1])
        return {};
      y_v[i] = y_lo[i] = y_hi[i] = currents[size - 1];
      continue;
    }
    const size_t idx = findValueIndex(v_min, volts, size);
    if (idx + 2 < size && v_max >= volts[idx + 1])
      return {};
    const float x_lo = volts[idx];
    const float x_hi = volts[idx + 1];
    const float c0 = currents[idx];
    const float c1 = currents[idx + 1];
    y_v[i] = interpLinear(volt, x_lo, x_hi, c0, c1);
    y_lo[i] = interpLinear(v_lo, x_lo, x_hi, c0, c1);
    y_hi[i] = interpLinear(v_hi, x_lo, x_hi, c0, c1);
  }
  LinearCurrent fit;
  fit.current = static_cast<float>(st.blend(y_v));
  fit.current_lo = static_cast<float>(st.blend(y_lo));
  fit.current_hi = static_cast<float>(st.blend(y_hi));
  fit.linear = true;
  return fit;
}

float
OutputWaveforms::referenceTime(float slew)
{
  if (slew_axis_->size() == 1)
    return ref_times_[0];
  const size_t idx = slew_axis_->findAxisIndex(slew);
  return interpLinear(slew, slew_axis_->axisValue(idx),
                      slew_axis_->axisValue(idx + 1),
                      ref_times_[idx], ref_times_[idx + 1]);
}

Table
OutputWaveforms::voltageWaveform(float slew,
                                 float cap)
{
  const Stencil st(*this, slew, cap);
  return st.sample(voltage_waveform_step_count_ + 1, TableAxisVariable::time,
                   [&](float v) {
                     return std::pair{static_cast<float>(st.voltageTime(v)), v};
                   });
}

Table
OutputWaveforms::voltageWaveformRaw(float slew,
                                    float cap)
{
  return rawWaveform(voltages_, slew, cap);
}

float
OutputWaveforms::voltageTime(float slew,
                             float cap,
                             float volt)
{
  return Stencil(*this, slew, cap).voltageTime(volt);
}

float
OutputWaveforms::beginTime(float slew,
                           float cap)
{
  return beginEndTime(slew, cap, true);
}

float
OutputWaveforms::endTime(float slew,
                         float cap)
{
  return beginEndTime(slew, cap, false);
}

float
OutputWaveforms::beginEndTime(float slew,
                              float cap,
                              bool begin)
{
  // Keep float (not double) math to stay bit-exact with upstream begin/endTime.
  const size_t si = slew_axis_->findAxisIndex(slew);
  const size_t ci = cap_axis_->findAxisIndex(cap);
  const size_t n = cap_axis_->size();
  const float x1l = slew_axis_->axisValue(si);
  const float dx1 = (slew - x1l) / (slew_axis_->axisValue(si + 1) - x1l);
  const float x2l = cap_axis_->axisValue(ci);
  const float dx2 = (cap - x2l) / (cap_axis_->axisValue(ci + 1) - x2l);
  auto corner = [&](size_t w) -> float {
    return times_[begin ? offsets_[w] : offsets_[w + 1] - 1];
  };
  return interpBilinear(dx1, dx2,
                        corner(si * n + ci), corner(si * n + ci + 1),
                        corner((si + 1) * n + ci), corner((si + 1) * n + ci + 1));
}

Table
OutputWaveforms::voltageCurrentWaveform(float slew,
                                        float cap)
{
  const Stencil st(*this, slew, cap);
  return st.sample(voltage_waveform_step_count_, TableAxisVariable::input_voltage,
                   [&](float v) {
                     return std::pair{v, st.voltageCurrent(v)};
                   });
}

// Incremental resistance at final value of waveform.
// This corresponds to the pulldown/pullup that holds the output to the rail
// after the waveform has transitioned to the final value.
float
OutputWaveforms::finalResistance()
{
  // Min-slew (row 0), max-cap waveform ends at offsets_[cap_axis_->size()].
  const size_t idx = offsets_[cap_axis_->size()] - 2;
  return (vdd_ - voltages_[idx]) / std::abs(currents_[idx]);
}

////////////////////////////////////////////////////////////////

DriverWaveform::DriverWaveform(std::string name,
                               TablePtr waveforms) :
  name_(std::move(name)),
  waveforms_(std::move(waveforms))
{
}

Table
DriverWaveform::waveform(float slew)
{
  const TableAxis *volt_axis = waveforms_->axis2();
  FloatSeq *time_values = new FloatSeq;
  FloatSeq *volt_values = new FloatSeq;
  for (float volt : volt_axis->values()) {
    float time = waveforms_->findValue(slew, volt, 0.0);
    time_values->push_back(time);
    volt_values->push_back(volt);
  }
  TableAxisPtr time_axis =
      std::make_shared<TableAxis>(TableAxisVariable::time, std::move(*time_values));
  delete time_values;
  Table waveform(volt_values, std::move(time_axis));
  return waveform;
}

}  // namespace sta
