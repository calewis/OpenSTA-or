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

#include "LibertyReader.hh"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include <functional>

#include "ConcreteLibrary.hh"
#include "Debug.hh"
#include "EnumNameMap.hh"
#include "EquivCells.hh"
#include "Format.hh"
#include "FuncExpr.hh"
#include "InternalPower.hh"
#include "LibExprReader.hh"
#include "Liberty.hh"
#include "LibertyAst.hh"
#include "LibertyBuilder.hh"
#include "LibertyClass.hh"
#include "LibertyFloatParse.hh"
#include "LibertyReaderPvt.hh"
#include "LinearModel.hh"
#include "MinMax.hh"
#include "Network.hh"
#include "NetworkClass.hh"
#include "ParseBus.hh"
#include "PortDirection.hh"
#include "Sequential.hh"
#include "StringUtil.hh"
#include "TableModel.hh"
#include "TimingArc.hh"
#include "TimingModel.hh"
#include "Transition.hh"
#include "Units.hh"
#include "Wireload.hh"

namespace sta {

LibertyPort *
libertyReaderFindPort(const LibertyCell *cell,
                      std::string_view port_name);

template <typename OnBadStr, typename OnNonStr>
static std::optional<bool>
parseAttrBool(AstSimpleAttrRef attr,
              OnBadStr &&on_bad_str,
              OnNonStr &&on_non_str)
{
  if (!attr)
    return std::nullopt;
  AstValRef val = attr->value();
  if (!val.isString()) {
    on_non_str(attr);
    return std::nullopt;
  }
  std::string_view str = val.stringValue();
  if (stringEqual(str, "true"))
    return true;
  if (stringEqual(str, "false"))
    return false;
  on_bad_str(attr);
  return std::nullopt;
}

template <typename T, size_t N>
static std::optional<T>
findByName(std::string_view name,
           const std::pair<std::string_view, T> (&table)[N]) noexcept
{
  for (const auto &[key, val] : table) {
    if (name == key)
      return val;
  }
  return std::nullopt;
}

static void
scaleFloats(FloatSeq &floats,
            float scale,
            size_t first = 0)
{
  if (scale != 1.0F) {
    for (size_t i = first, count = floats.size(); i < count; ++i)
      floats[i] *= scale;
  }
}

template <typename Fn>
static void
forEachWhitespaceToken(std::string_view text,
                       Fn &&fn)
{
  constexpr auto is_delim = [](char c) { return c == ' ' || c == '\t'; };
  for (size_t i = 0, len = text.size(); i < len;) {
    while (i < len && is_delim(text[i]))
      ++i;
    const size_t start = i;
    while (i < len && !is_delim(text[i]))
      ++i;
    if (i > start)
      fn(text.substr(start, i - start));
  }
}

LibertyLibrary *
readLibertyFile(std::string_view filename,
                bool infer_latches,
                Network *network)
{
  LibertyReader reader(filename, infer_latches, network);
  return reader.readLibertyFile(filename);
}

LibertyReader::LibertyReader(std::string_view filename,
                             bool infer_latches,
                             Network *network) :
  filename_(filename),
  infer_latches_(infer_latches),
  report_(network->report()),
  debug_(network->debug()),
  network_(network),
  builder_(debug_, report_)
{
}

LibertyLibrary *
LibertyReader::readLibertyFile(std::string_view filename)
{
  parseLibertyFileFlat(filename, arena_, this, report_);
  return library_;
}

void
LibertyReader::beginGroup(uint32_t group_id,
                          uint32_t parent_id)
{
  AstGroupRef library_group = arena_.groupRef(group_id);
  if (parent_id != kAstNoIdx
      || library_group->kw() != LibertyKw::library)
    return;
  if (!library_group->hasFirstParam()) {
    error(1141, library_group, "library missing name.");
    return;
  }
  std::string_view lib_name = library_group->firstParam();
  if (network_->findLiberty(lib_name))
    warn(1140, library_group, "library {} already exists.", lib_name);
  // Make a new library even if one with the same name exists (min/max corners).
  library_ = network_->makeLibertyLibrary(lib_name, filename_);
  time_scale_ = 1E-9F;
  res_scale_ = 1.0F;
  cap_scale_ = 1E-12F;
  volt_scale_ = 1.0F;
  current_scale_ = 1E-3F;
  power_scale_ = 1.0F;
  distance_scale_ = 1E-6F;

  Units *units = library_->units();
  units->timeUnit()->setScale(time_scale_);
  units->capacitanceUnit()->setScale(cap_scale_);
  units->resistanceUnit()->setScale(res_scale_);
  units->voltageUnit()->setScale(volt_scale_);
  units->currentUnit()->setScale(current_scale_);
  units->distanceUnit()->setScale(distance_scale_);
  library_->setDelayModelType(DelayModelType::cmos_linear);
}

void
LibertyReader::endGroup(uint32_t group_id,
                        uint32_t parent_id)
{
  if ((parent_id != 0 && parent_id != kAstNoIdx) || library_ == nullptr)
    return;
  const AstGroupRef group = arena_.groupRef(group_id);
  const LibertyKw kw = group->kw();
  if (parent_id == 0 && (kw == LibertyKw::cell || kw == LibertyKw::scaled_cell)) {
    if (const AstGroupRef lib = arena_.groupRef(0); !lib->oneGroupOnly())
      readLibraryAttributes(lib);
    if (kw == LibertyKw::scaled_cell)
      readScaledCell(group);
    else if (group->hasFirstParam()) {
      const std::string_view name = group->firstParam();
      debugPrint(debug_, "liberty", 1, "cell {}", name);
      readCell(builder_.makeCell(library_, name, filename_), group);
    }
    else
      warn(1193, group, "cell missing name.");
    arena_.resetToLibrary();
  }
  else if (parent_id == kAstNoIdx && kw == LibertyKw::library) {
    if (!group->empty())
      readLibraryAttributes(group);
    for (const RiseFall *rf : RiseFall::range()) {
      if (library_->inputThreshold(rf) == 0.0F)
        warn(1145, group, "input_threshold_pct_{} not found.", rf->name());
      if (library_->outputThreshold(rf) == 0.0F)
        warn(1146, group, "output_threshold_pct_{} not found.", rf->name());
      if (library_->slewLowerThreshold(rf) == 0.0F)
        warn(1147, group, "slew_lower_threshold_pct_{} not found.", rf->name());
      if (library_->slewUpperThreshold(rf) == 0.0F)
        warn(1148, group, "slew_upper_threshold_pct_{} not found.", rf->name());
    }
  }
}

////////////////////////////////////////////////////////////////

void
LibertyReader::readLibraryAttributes(AstGroupRef library_group)
{
  if (AstComplexAttrRef tech = library_group->findComplexAttr("technology")) {
    AstValRange values = tech->values();
    if (!values.empty() && values[0]->stringValue() == "fpga")
      library_->setDelayModelType(DelayModelType::cmos_linear);
  }

  readLibraryUnits(library_group);

  struct RfFloatAttr {
    std::string_view names[2];
    void (LibertyLibrary::*set_fn)(const RiseFall *, float);
    float scale;
  };
  const RfFloatAttr rf_floats[] = {
    {{"input_threshold_pct_rise", "input_threshold_pct_fall"},
     &LibertyLibrary::setInputThreshold, 0.01F},
    {{"output_threshold_pct_rise", "output_threshold_pct_fall"},
     &LibertyLibrary::setOutputThreshold, 0.01F},
    {{"slew_lower_threshold_pct_rise", "slew_lower_threshold_pct_fall"},
     &LibertyLibrary::setSlewLowerThreshold, 0.01F},
    {{"slew_upper_threshold_pct_rise", "slew_upper_threshold_pct_fall"},
     &LibertyLibrary::setSlewUpperThreshold, 0.01F},
    {{"default_intrinsic_rise", "default_intrinsic_fall"},
     &LibertyLibrary::setDefaultIntrinsic, time_scale_},
    {{"default_inout_pin_rise_res", "default_inout_pin_fall_res"},
     &LibertyLibrary::setDefaultBidirectPinRes, res_scale_},
    {{"default_output_pin_rise_res", "default_output_pin_fall_res"},
     &LibertyLibrary::setDefaultOutputPinRes, res_scale_},
  };
  for (const auto &spec : rf_floats) {
    for (const RiseFall *rf : RiseFall::range()) {
      if (auto v = library_group->findAttrFloat(spec.names[rf->index()]))
        (library_->*spec.set_fn)(rf, *v * spec.scale);
    }
  }

  if (std::string_view type = library_group->findAttrString("delay_model");
      !type.empty()) {
    if (type == "table_lookup")
      library_->setDelayModelType(DelayModelType::table);
    else if (type == "generic_cmos")
      library_->setDelayModelType(DelayModelType::cmos_linear);
    else if (type == "piecewise_cmos") {
      library_->setDelayModelType(DelayModelType::cmos_pwl);
      warn(1160, library_group, "delay_model {} not supported.", type);
    }
    else if (type == "cmos2") {
      library_->setDelayModelType(DelayModelType::cmos2);
      warn(1161, library_group, "delay_model {} not supported.", type);
    }
    else if (type == "polynomial") {
      library_->setDelayModelType(DelayModelType::polynomial);
      warn(1162, library_group, "delay_model {} not supported.", type);
    }
    else if (type == "dcm") {
      library_->setDelayModelType(DelayModelType::dcm);
      warn(1163, library_group, "delay_model {} not supported..", type);
    }
    else
      warn(1164, library_group, "unknown delay_model {}.", type);
  }

  if (std::string_view style = library_group->findAttrString("bus_naming_style");
      !style.empty()) {
    if (style.size() == 6 && style.starts_with("%s")
        && style.substr(3, 2) == "%d")
      library_->setBusBrkts(style[2], style[5]);
    else
      warn(1165, library_group, "unknown bus_naming_style format.");
  }

  readBusTypes(nullptr, library_group);
  readTableTemplates(library_group);

  for (AstComplexAttrRef attr : library_group->findComplexAttrs("voltage_map")) {
    AstValRange values = attr->values();
    if (values.size() != 2)
      continue;
    if (auto [volt, valid] = values[1]->floatValue(); valid)
      library_->addSupplyVoltage(values[0]->stringValue(), volt);
    else
      warn(1166, attr, "voltage_map voltage is not a float.");
  }

  readWireloads(library_group);
  readWireloadSelection(library_group);

  if (std::string_view name = library_group->findAttrString("default_wire_load");
      !name.empty()) {
    if (const Wireload *wl = library_->findWireload(name))
      library_->setDefaultWireload(wl);
    else
      warn(1142, library_group, "default_wire_load {} not found.", name);
  }
  if (std::string_view mode_str =
        library_group->findAttrString("default_wire_load_mode");
      !mode_str.empty()) {
    WireloadMode mode = stringWireloadMode(mode_str);
    if (mode != WireloadMode::unknown)
      library_->setDefaultWireloadMode(mode);
    else
      warn(1174, library_group, "default_wire_load_mode {} not found.", mode_str);
  }
  if (std::string_view name =
        library_group->findAttrString("default_wire_load_selection");
      !name.empty()) {
    if (const WireloadSelection *sel = library_->findWireloadSelection(name))
      library_->setDefaultWireloadSelection(sel);
    else
      warn(1143, library_group, "default_wire_selection {} not found.", name);
  }

  readOperatingConds(library_group);
  readScaleFactors(library_group);
  readOcvDerateFactors(nullptr, library_group);

  if (std::string_view name =
        library_group->findAttrString("default_ocv_derate_group");
      !name.empty()) {
    if (OcvDerate *derate = library_->findOcvDerate(name))
      library_->setDefaultOcvDerate(derate);
    else
      warn(1284, library_group, "OCV derate group named {} not found.", name);
  }
  if (auto v = library_group->findAttrFloat("ocv_arc_depth"))
    library_->setOcvArcDepth(*v);

  readNormalizedDriverWaveform(library_group);

  static constexpr std::string_view kSlewDegGroups[2] = {
    "rise_transition_degradation", "fall_transition_degradation"};
  for (const RiseFall *rf : RiseFall::range()) {
    AstGroupRef grp = library_group->findSubgroup(kSlewDegGroups[rf->index()]);
    if (!grp)
      continue;
    auto model = readTableModelVal(grp, rf, TableTemplateType::delay,
                                   time_scale_, ScaleFactorType::transition);
    if (!model)
      continue;
    if (LibertyLibrary::checkSlewDegradationAxes(&*model))
      library_->setWireSlewDegradationTable(new TableModel(std::move(*model)), rf);
    else
      warn(1254, grp, "unsupported model axis.");
  }

  struct LibFloatAttr {
    std::string_view name;
    void (LibertyLibrary::*set_fn)(float);
    float scale;
    bool warn_zero = false;
  };
  const LibFloatAttr lib_floats[] = {
    {"nom_temperature", &LibertyLibrary::setNominalTemperature, 1.0F},
    {"nom_voltage", &LibertyLibrary::setNominalVoltage, volt_scale_},
    {"nom_process", &LibertyLibrary::setNominalProcess, 1.0F},
    {"default_inout_pin_cap", &LibertyLibrary::setDefaultBidirectPinCap, cap_scale_},
    {"default_input_pin_cap", &LibertyLibrary::setDefaultInputPinCap, cap_scale_},
    {"default_output_pin_cap", &LibertyLibrary::setDefaultOutputPinCap, cap_scale_},
    {"default_max_transition", &LibertyLibrary::setDefaultMaxSlew, time_scale_, true},
    {"default_max_fanout", &LibertyLibrary::setDefaultMaxFanout, 1.0F, true},
    {"default_fanout_load", &LibertyLibrary::setDefaultFanoutLoad, 1.0F, true},
    {"slew_derate_from_library", &LibertyLibrary::setSlewDerateFromLibrary, 1.0F},
  };
  for (const auto &spec : lib_floats) {
    AstSimpleAttrRef attr = library_group->findSimpleAttr(spec.name);
    if (!attr)
      continue;
    auto [v, ok] = attr.value().floatValue();
    if (!ok)
      continue;
    if (spec.warn_zero && v == 0.0F)
      warn(1171, attr, "{} is 0.0.", spec.name);
    (library_->*spec.set_fn)(v * spec.scale);
  }
}

void
LibertyReader::readLibraryUnits(AstGroupRef library_group)
{
  auto readUnit = [&](std::string_view unit_attr_name,
                      std::string_view unit_suffix,
                      float &scale_var,
                      Unit *unit) {
    AstSimpleAttrRef unit_attr = library_group->findSimpleAttr(unit_attr_name);
    if (!unit_attr)
      return;
    std::string_view units = unit_attr->stringValue();
    if (units.empty())
      return;
    // Format: <multiplier_digits><scale_prefix_char><unit_suffix>.
    size_t mult_end = units.find_first_not_of("0123456789");
    float mult = 1.0F;
    std::string_view scale_suffix = units;
    if (mult_end != std::string_view::npos) {
      std::string_view unit_mult = units.substr(0, mult_end);
      scale_suffix = units.substr(mult_end);
      if (unit_mult == "1")
        mult = 1.0F;
      else if (unit_mult == "10")
        mult = 10.0F;
      else if (unit_mult == "100")
        mult = 100.0F;
      else
        warn(1150, unit_attr, "unknown unit multiplier {}.", unit_mult);
    }
    float scale_mult = 1.0F;
    if (scale_suffix.size() == unit_suffix.size() + 1) {
      std::string_view suffix = scale_suffix.substr(1);
      if (!stringEqual(suffix, unit_suffix))
        warn(1152, unit_attr, "unknown unit suffix {}.", suffix);
      else {
        char scale_char = static_cast<char>(
          std::tolower(static_cast<unsigned char>(scale_suffix[0])));
        switch (scale_char) {
        case 'k': scale_mult = 1E+3F; break;
        case 'm': scale_mult = 1E-3F; break;
        case 'u': scale_mult = 1E-6F; break;
        case 'n': scale_mult = 1E-9F; break;
        case 'p': scale_mult = 1E-12F; break;
        case 'f': scale_mult = 1E-15F; break;
        default:
          warn(1151, unit_attr, "unknown unit scale {}.", scale_char);
          break;
        }
      }
    }
    else if (!stringEqual(scale_suffix, unit_suffix))
      warn(1153, unit_attr, "unknown unit suffix {}.", scale_suffix);
    scale_var = scale_mult * mult;
    unit->setScale(scale_var);
  };

  Units *units = library_->units();
  readUnit("time_unit", "s", time_scale_, units->timeUnit());
  readUnit("pulling_resistance_unit", "ohm", res_scale_, units->resistanceUnit());
  readUnit("voltage_unit", "V", volt_scale_, units->voltageUnit());
  readUnit("current_unit", "A", current_scale_, units->currentUnit());
  readUnit("leakage_power_unit", "W", power_scale_, units->powerUnit());
  readUnit("distance_unit", "m", distance_scale_, units->distanceUnit());

  AstComplexAttrRef cap_attr =
    library_group->findComplexAttr("capacitive_load_unit");
  if (!cap_attr)
    return;
  AstValRange values = cap_attr->values();
  if (values.size() != 2) {
    if (values.size() == 1)
      warn(1156, cap_attr, "capacitive_load_units missing suffix.");
    else
      warn(1158, cap_attr, "capacitive_load_units missing scale and suffix.");
    return;
  }
  auto [scale, valid] = values[0]->floatValue();
  if (!valid) {
    warn(1157, cap_attr, "capacitive_load_units scale is not a float.");
    return;
  }
  if (!values[1]->isString()) {
    warn(1155, cap_attr, "capacitive_load_units are not a string.");
    return;
  }
  std::string_view suffix = values[1]->stringValue();
  if (stringEqual(suffix, "ff"))
    cap_scale_ = scale * 1E-15F;
  else if (stringEqual(suffix, "pf"))
    cap_scale_ = scale * 1E-12F;
  else {
    warn(1154, cap_attr, "capacitive_load_units are not ff or pf.");
    return;
  }
  units->capacitanceUnit()->setScale(cap_scale_);
}

void
LibertyReader::readBusTypes(LibertyCell *cell,
                            AstGroupRef group)
{
  for (AstGroupRef type_group : group->findSubgroups("type")) {
    if (!type_group->hasFirstParam())
      continue;
    auto from = type_group->findAttrInt("bit_from");
    auto to = type_group->findAttrInt("bit_to");
    if (from && to) {
      std::string_view name = type_group->firstParam();
      if (cell)
        cell->makeBusDcl(name, *from, *to);
      else
        library_->makeBusDcl(name, *from, *to);
    }
    else if (!from)
      warn(1179, type_group, "bus type missing bit_from.");
    else
      warn(1180, type_group, "bus type missing bit_to.");
  }
}

void
LibertyReader::readTableTemplates(AstGroupRef library_group)
{
  static constexpr std::pair<std::string_view, TableTemplateType> kTypes[] = {
    {"lu_table_template", TableTemplateType::delay},
    {"output_current_template", TableTemplateType::output_current},
    {"power_lut_template", TableTemplateType::power},
    {"ocv_table_template", TableTemplateType::ocv},
  };

  auto readAxis = [this](AstGroupRef group,
                         std::string_view var_attr,
                         std::string_view idx_attr) -> TableAxisPtr {
    std::string_view var_name = group->findAttrString(var_attr);
    if (var_name.empty())
      return nullptr;
    TableAxisVariable axis_var = stringTableAxisVariable(var_name);
    if (axis_var == TableAxisVariable::unknown) {
      warn(1297, group, "axis type {} not supported.", var_name);
      return nullptr;
    }
    FloatSeq axis_values;
    if (AstComplexAttrRef index_attr = group->findComplexAttr(idx_attr)) {
      readFloatSeq(index_attr, 1.0F, axis_values);
      if (std::adjacent_find(axis_values.begin(), axis_values.end(),
                             std::greater_equal<>()) != axis_values.end())
        warn(1178, group, "non-increasing table index values.");
      scaleFloats(axis_values,
                  tableVariableUnit(axis_var, library_->units())->scale());
    }
    return internTableAxis(axis_var, axis_values);
  };

  for (AstGroupRef group : library_group->subgroups()) {
    auto type = findByName(group->type(), kTypes);
    if (!type)
      continue;
    if (!group->hasFirstParam()) {
      warn(1175, group, "table template missing name.");
      continue;
    }
    TableTemplate *tbl_template =
      library_->makeTableTemplate(group->firstParam(), *type);
    if (TableAxisPtr axis = readAxis(group, "variable_1", "index_1"))
      tbl_template->setAxis1(std::move(axis));
    if (TableAxisPtr axis = readAxis(group, "variable_2", "index_2"))
      tbl_template->setAxis2(std::move(axis));
    if (TableAxisPtr axis = readAxis(group, "variable_3", "index_3"))
      tbl_template->setAxis3(std::move(axis));
  }
}

TableAxisPtr
LibertyReader::internTableAxis(TableAxisVariable var,
                               const FloatSeq &values)
{
  // CCS vector time axes (index_3) are unique per waveform; skip interning.
  if (var == TableAxisVariable::time)
    return std::make_shared<TableAxis>(var, FloatSeq(values));
  TableAxisInternKey key{var, values.data(), values.size()};
  if (auto it = axis_intern_map_.find(key); it != axis_intern_map_.end())
    return it->second;
  TableAxisPtr axis = std::make_shared<TableAxis>(var, FloatSeq(values));
  axis_intern_map_.emplace(
    TableAxisInternKey{var, axis->values().data(), axis->size()}, axis);
  return axis;
}

void
LibertyReader::readOperatingConds(AstGroupRef library_group)
{
  for (AstGroupRef grp :
         library_group->findSubgroups("operating_conditions")) {
    if (!grp->hasFirstParam())
      continue;
    OperatingConditions *op_cond =
      library_->makeOperatingConditions(grp->firstParam());
    if (auto v = grp->findAttrFloat("process"))
      op_cond->setProcess(*v);
    if (auto v = grp->findAttrFloat("temperature"))
      op_cond->setTemperature(*v);
    if (auto v = grp->findAttrFloat("voltage"))
      op_cond->setVoltage(*v);
    if (std::string_view tree = grp->findAttrString("tree_type"); !tree.empty())
      op_cond->setWireloadTree(stringWireloadTree(tree));
  }

  if (std::string_view default_op =
        library_group->findAttrString("default_operating_conditions");
      !default_op.empty()) {
    if (OperatingConditions *op_cond =
          library_->findOperatingConditions(default_op))
      library_->setDefaultOperatingConditions(op_cond);
    else
      warn(1144, library_group, "default_operating_condition {} not found.",
           default_op);
  }
}

void
LibertyReader::readScaleFactors(AstGroupRef library_group)
{
  auto populate = [](AstGroupRef scale_group, ScaleFactors *scale_factors) {
    for (size_t ti = 0; ti < scale_factor_type_count - 1; ++ti) {
      auto type = static_cast<ScaleFactorType>(ti);
      const std::string &type_name = scaleFactorTypeName(type);
      for (size_t pi = 0; pi < scale_factor_pvt_count - 1; ++pi) {
        auto pvt = static_cast<ScaleFactorPvt>(pi);
        const std::string &pvt_name = scaleFactorPvtName(pvt);
        for (const RiseFall *rf : RiseFall::range()) {
          const bool is_rise = (rf == RiseFall::rise());
          std::string attr_name;
          if (scaleFactorTypeRiseFallSuffix(type))
            attr_name = sta::format("k_{}_{}_{}", pvt_name, type_name,
                                    is_rise ? "rise" : "fall");
          else if (scaleFactorTypeRiseFallPrefix(type))
            attr_name = sta::format("k_{}_{}_{}", pvt_name,
                                    is_rise ? "rise" : "fall", type_name);
          else if (scaleFactorTypeLowHighSuffix(type))
            attr_name = sta::format("k_{}_{}_{}", pvt_name, type_name,
                                    is_rise ? "high" : "low");
          else
            attr_name = sta::format("k_{}_{}", pvt_name, type_name);
          if (auto value = scale_group->findAttrFloat(attr_name))
            scale_factors->setScale(type, pvt, rf, *value);
        }
      }
    }
  };

  ScaleFactors *scale_factors = library_->makeScaleFactors("");
  library_->setScaleFactors(scale_factors);
  populate(library_group, scale_factors);

  for (AstGroupRef scale_group :
         library_group->findSubgroups("scaling_factors")) {
    if (scale_group->hasFirstParam())
      populate(scale_group,
               library_->makeScaleFactors(scale_group->firstParam()));
  }
}

void
LibertyReader::readWireloads(AstGroupRef library_group)
{
  auto parseAttrFloat = [&](AstComplexAttrRef attr,
                            AstValRef val) -> std::pair<float, bool> {
    if (val->isString()) {
      std::string_view str = val->stringValue();
      if (auto it = var_map_.find(str); it != var_map_.end())
        return {it->second, true};
      auto [v, ok] = stringFloat(str);
      if (!ok)
        warn(1183, attr, "{} value {} is not a float.", attr->name(), str);
      return {v, ok};
    }
    if (val->isFloat())
      return val->floatValue();
    return {0.0F, false};
  };

  for (AstGroupRef wl_group : library_group->findSubgroups("wire_load")) {
    if (!wl_group->hasFirstParam()) {
      warn(1184, wl_group, "wire_load missing name.");
      continue;
    }
    Wireload *wireload = library_->makeWireload(wl_group->firstParam());
    if (auto v = wl_group->findAttrFloat("resistance"))
      wireload->setResistance(*v * res_scale_);
    if (auto v = wl_group->findAttrFloat("capacitance"))
      wireload->setCapacitance(*v * cap_scale_);
    if (auto v = wl_group->findAttrFloat("slope"))
      wireload->setSlope(*v);

    for (AstComplexAttrRef fanout_attr :
           wl_group->findComplexAttrs("fanout_length")) {
      AstValRange values = fanout_attr->values();
      if (values.size() == 2) {
        auto [fanout, fanout_ok] = parseAttrFloat(fanout_attr, values[0]);
        if (!fanout_ok)
          warn(1272, fanout_attr, "{} is not a float.", fanout_attr->name());
        auto [length, length_ok] = parseAttrFloat(fanout_attr, values[1]);
        if (!length_ok)
          warn(1273, fanout_attr, "{} is not a float.", fanout_attr->name());
        if (fanout_ok && length_ok) {
          wireload->addFanoutLength(fanout, length);
          continue;
        }
      }
      else
        warn(1274, fanout_attr, "{} requires 2 valules.", fanout_attr->name());
      warn(1185, fanout_attr, "fanout_length is missing length and fanout.");
    }
  }
}

void
LibertyReader::readWireloadSelection(AstGroupRef library_group)
{
  AstGroupRef sel_group = library_group->findSubgroup("wire_load_selection");
  if (!sel_group)
    return;
  WireloadSelection *sel =
    library_->makeWireloadSelection(sel_group->firstParam());
  for (AstComplexAttrRef area_attr :
         sel_group->findComplexAttrs("wire_load_from_area")) {
    AstValRange values = area_attr->values();
    if (values.size() != 3) {
      warn(1191, area_attr, "wire_load_from_area missing parameters.");
      continue;
    }
    auto [min_area, min_valid] = values[0]->floatValue();
    if (!min_valid) {
      warn(1190, area_attr, "wire_load_from_area max not a float.");
      continue;
    }
    auto [max_area, max_valid] = values[1]->floatValue();
    if (!max_valid) {
      warn(1189, area_attr, "wire_load_from_area min not a float.");
      continue;
    }
    if (!values[2]->isString()) {
      warn(1188, area_attr, "wire_load_from_area wireload name not a string.");
      continue;
    }
    std::string_view wireload_name = values[2]->stringValue();
    if (const Wireload *wireload = library_->findWireload(wireload_name))
      sel->addWireloadFromArea(min_area, max_area, wireload);
    else
      warn(1187, area_attr, "wireload {} not found.", wireload_name);
  }
}

void
LibertyReader::readNormalizedDriverWaveform(AstGroupRef library_group)
{
  for (AstGroupRef wf_group :
         library_group->findSubgroups("normalized_driver_waveform")) {
    if (!wf_group->hasFirstParam()) {
      warn(1227, wf_group, "normalized_driver_waveform missing template.");
      continue;
    }
    const std::string_view template_name = wf_group->firstParam();
    TableTemplate *tbl_template =
      library_->findTableTemplate(template_name, TableTemplateType::delay);
    if (!tbl_template) {
      warn(1256, wf_group, "table template {} not found.", template_name);
      continue;
    }
    TablePtr table = readTableModel(wf_group, tbl_template, time_scale_);
    if (!table)
      continue;
    if (const auto &axis1 = table->axis1();
        !axis1 || axis1->variable() != TableAxisVariable::input_net_transition) {
      warn(1265, wf_group, "normalized_driver_waveform variable_1 must be "
                           "input_net_transition");
      continue;
    }
    if (const auto &axis2 = table->axis2();
        !axis2 || axis2->variable() != TableAxisVariable::normalized_voltage) {
      warn(1225, wf_group, "normalized_driver_waveform variable_2 must be "
                           "normalized_voltage");
      continue;
    }
    library_->makeDriverWaveform(
      wf_group->findAttrString("driver_waveform_name"), table);
  }
}

void
LibertyReader::readOcvDerateFactors(LibertyCell *cell,
                                    AstGroupRef parent_group)
{
  for (AstGroupRef derate_group : parent_group->findSubgroups("ocv_derate")) {
    if (!derate_group->hasFirstParam()) {
      warn(1285, derate_group, "ocv_derate missing name.");
      continue;
    }
    std::string_view name = derate_group->firstParam();
    OcvDerate *ocv_derate = cell
      ? cell->makeOcvDerate(name)
      : library_->makeOcvDerate(name);
    for (AstGroupRef fg : derate_group->findSubgroups("ocv_derate_factors")) {
      const RiseFallBoth *rf_type = RiseFallBoth::riseFall();
      if (std::string_view s = fg->findAttrString("rf_type"); s == "rise")
        rf_type = RiseFallBoth::rise();
      else if (s == "fall")
        rf_type = RiseFallBoth::fall();
      else if (!s.empty() && s != "rise_and_fall")
        error(1286, fg, "unknown rise/fall.");

      const EarlyLateAll *derate_type = EarlyLateAll::all();
      if (std::string_view s = fg->findAttrString("derate_type"); s == "early")
        derate_type = EarlyLateAll::early();
      else if (s == "late")
        derate_type = EarlyLateAll::late();
      else if (!s.empty() && s != "early_and_late")
        warn(1309, fg, "unknown early/late value.");

      PathType path_type = PathType::clk_and_data;
      if (std::string_view s = fg->findAttrString("path_type"); s == "clock")
        path_type = PathType::clk;
      else if (s == "data")
        path_type = PathType::data;
      else if (!s.empty() && s != "clock_and_data")
        warn(1287, fg, "unknown derate type.");

      if (!fg->hasFirstParam()) {
        warn(1312, fg, "ocv_derate_factors missing template.");
        continue;
      }
      std::string_view template_name = fg->firstParam();
      TableTemplate *tbl_template =
        library_->findTableTemplate(template_name, TableTemplateType::ocv);
      if (!tbl_template) {
        warn(1308, fg, "table template {} not found.", template_name);
        continue;
      }
      TablePtr table = readTableModel(fg, tbl_template, 1.0F);
      if (!table)
        continue;
      for (const EarlyLate *el : derate_type->range()) {
        for (const RiseFall *rf : rf_type->range()) {
          if (path_type == PathType::clk || path_type == PathType::clk_and_data)
            ocv_derate->setDerateTable(rf, el, PathType::clk, table);
          if (path_type == PathType::data || path_type == PathType::clk_and_data)
            ocv_derate->setDerateTable(rf, el, PathType::data, table);
        }
      }
    }
  }
}

////////////////////////////////////////////////////////////////

void
LibertyReader::readCell(LibertyCell *cell,
                        AstGroupRef cell_group)
{
  when_cache_.clear();
  readBusTypes(cell, cell_group);
  // Make ports first because functions, timing arcs, etc. reference them.
  LibertyPortGroupMap port_group_map = makeCellPorts(cell, cell_group);

  makeSequentials(cell, cell_group);
  // Test cell ports may be referenced by a statetable.
  if (AstGroupRef test_cell_group = cell_group->findSubgroup("test_cell")) {
    if (cell->testCell())
      warn(1262, test_cell_group, "cell {} test_cell redefinition.",
           cell->name());
    else {
      TestCell *test_cell = new TestCell(cell->libertyLibrary(),
                                         cell->name() + "/test_cell",
                                         cell->filename());
      cell->setTestCell(test_cell);
      readCell(test_cell, test_cell_group);
      // Clear after recursive read so outer cell never sees test_cell ports.
      when_cache_.clear();
    }
  }

  readCellAttributes(cell, cell_group);

  // Set all port directions first; timing arcs and power inspect related ports.
  for (auto const &[port_group, ports] : port_group_map)
    readPortDir(ports, port_group);

  for (auto const &[port_group, ports] : port_group_map) {
    readPortAttributes(cell, ports, port_group);
    makeTimingArcs(cell, ports, port_group);
    readInternalPowerGroups(cell, ports, port_group);
  }

  cell->finish(infer_latches_, report_, debug_);
}

void
LibertyReader::readScaledCell(AstGroupRef group)
{
  if (!group->hasFirstParam()) {
    warn(1205, group, "scaled_cell missing name.");
    return;
  }
  const std::string_view name = group->firstParam();
  LibertyCell *owner = library_->findLibertyCell(name);
  if (!owner) {
    warn(1204, group, "scaled_cell cell {} has not been defined.", name);
    return;
  }
  if (group->params().size() < 2) {
    warn(1203, group, "scaled_cell missing operating condition.");
    return;
  }
  const std::string_view op_cond_name = group->secondParam();
  OperatingConditions *op_cond = library_->findOperatingConditions(op_cond_name);
  if (!op_cond) {
    warn(1202, group, "operating conditions {} not found.", op_cond_name);
    return;
  }

  debugPrint(debug_, "liberty", 1, "scaled cell {} {}", name, op_cond_name);
  LibertyCell *scaled_cell = library_->makeScaledCell(name, filename_);
  readCell(scaled_cell, group);
  if (!equivCellPorts(scaled_cell, owner))
    warn(1207, group, "scaled_cell ports do not match cell ports.");
  else if (!equivCellFuncs(scaled_cell, owner))
    warn(1206, group, "scaled_cell {}, {} port functions do not match cell port functions.",
         scaled_cell->name(), op_cond_name);
  if (!equivCellTimingArcSets(scaled_cell, owner))
    warn(1208, group, "scaled_cell {}, {} timing does not match cell timing.",
         scaled_cell->name(), op_cond_name);
  owner->addScaledCell(op_cond, scaled_cell);
}

LibertyPortGroupMap
LibertyReader::makeCellPorts(LibertyCell *cell,
                             AstGroupRef cell_group)
{
  LibertyPortGroupMap port_group_map;
  for (AstGroupRef subgroup : cell_group->subgroups()) {
    switch (subgroup->kw()) {
    case LibertyKw::pin:
      for (AstValRef port_value : subgroup->params())
        port_group_map[subgroup].push_back(
          makePort(cell, port_value->stringValue()));
      break;
    case LibertyKw::bus:
      makeBusPort(cell, subgroup, port_group_map);
      break;
    case LibertyKw::bundle:
      makeBundlePort(cell, subgroup, port_group_map);
      break;
    case LibertyKw::pg_pin:
      makePgPinPort(cell, subgroup);
      break;
    default:
      break;
    }
  }
  return port_group_map;
}

void
LibertyReader::makeBusPort(LibertyCell *cell,
                           AstGroupRef bus_group,
                           LibertyPortGroupMap &port_group_map)
{
  if (bus_group->params().size() == 0)
    return;
  AstSimpleAttrRef bus_type_attr = bus_group->findSimpleAttr("bus_type");
  if (!bus_type_attr) {
    warn(1236, bus_group, "bus_type not found.");
    return;
  }
  std::string_view bus_type = bus_type_attr->stringValue();
  if (bus_type.empty())
    return;
  BusDcl *bus_dcl = cell->findBusDcl(bus_type);
  if (!bus_dcl)
    bus_dcl = library_->findBusDcl(bus_type);
  if (!bus_dcl) {
    warn(1235, bus_type_attr, "bus_type {} not found.", bus_type);
    return;
  }

  LibertyPortSeq &bus_ports = port_group_map[bus_group];
  for (AstValRef port_value : bus_group->params()) {
    std::string_view port_name = port_value->stringValue();
    debugPrint(debug_, "liberty", 1, " bus {}", port_name);
    bus_ports.push_back(
      makeBusPort(cell, port_name, bus_dcl->from(), bus_dcl->to(), bus_dcl));
  }

  for (AstGroupRef pin_group : bus_group->findSubgroups(LibertyKw::pin)) {
    LibertyPortSeq *ports = nullptr;
    for (AstValRef param : pin_group->params()) {
      if (!param->isString()) {
        warn(1233, pin_group, "pin name is not a string.");
        continue;
      }
      std::string_view pin_name = param->stringValue();
      debugPrint(debug_, "liberty", 1, " bus pin port {}", pin_name);
      PortNameBitIterator name_iter(cell, pin_name, this, pin_group->line());
      while (name_iter.hasNext()) {
        LibertyPort *pin_port = name_iter.next();
        if (!pin_port) {
          warn(1232, pin_group, "pin {} not found.", pin_name);
          continue;
        }
        if (!ports)
          ports = &port_group_map[pin_group];
        ports->push_back(pin_port);
      }
    }
  }
}

void
LibertyReader::makeBundlePort(LibertyCell *cell,
                              AstGroupRef bundle_group,
                              LibertyPortGroupMap &port_group_map)
{
  if (!bundle_group->hasFirstParam()) {
    warn(1313, bundle_group, "bundle missing name.");
    return;
  }
  std::string_view bundle_name = bundle_group->firstParam();
  debugPrint(debug_, "liberty", 1, " bundle {}", bundle_name);

  AstComplexAttrRef member_attr = bundle_group->findComplexAttr("members");
  if (!member_attr) {
    warn(1315, bundle_group, "bundle {} missing members.", bundle_name);
    return;
  }
  auto findOrMakePort = [this, cell](std::string_view name) {
    LibertyPort *port = cell->findLibertyPort(name);
    return port ? port : makePort(cell, name);
  };
  ConcretePortSeq *members = new ConcretePortSeq;
  for (AstValRef member_value : member_attr->values()) {
    if (member_value->isString())
      members->push_back(findOrMakePort(member_value->stringValue()));
  }
  port_group_map[bundle_group].push_back(
    builder_.makeBundlePort(cell, bundle_name, members));

  for (AstGroupRef pin_group : bundle_group->findSubgroups(LibertyKw::pin)) {
    LibertyPortSeq *ports = nullptr;
    for (AstValRef param : pin_group->params()) {
      if (!param->isString()) {
        warn(1234, pin_group, "pin name is not a string.");
        continue;
      }
      std::string_view pin_name = param->stringValue();
      debugPrint(debug_, "liberty", 1, " bundle pin port {}", pin_name);
      if (!ports)
        ports = &port_group_map[pin_group];
      ports->push_back(findOrMakePort(pin_name));
    }
  }
}

void
LibertyReader::makePgPinPort(LibertyCell *cell,
                             AstGroupRef pg_pin_group)
{
  if (!pg_pin_group->hasFirstParam()) {
    warn(1314, pg_pin_group, "pg_pin missing name.");
    return;
  }
  LibertyPort *pg_port = makePort(cell, pg_pin_group->firstParam());
  if (std::string_view type_name = pg_pin_group->findAttrString("pg_type");
      !type_name.empty()) {
    PwrGndType type = findPwrGndType(type_name);
    const PortDirection *dir = PortDirection::unknown();
    switch (type) {
    case PwrGndType::primary_ground:
    case PwrGndType::backup_ground:
    case PwrGndType::internal_ground:
      dir = PortDirection::ground();
      break;
    case PwrGndType::primary_power:
    case PwrGndType::backup_power:
    case PwrGndType::internal_power:
      dir = PortDirection::power();
      break;
    case PwrGndType::nwell:
    case PwrGndType::pwell:
    case PwrGndType::deepnwell:
    case PwrGndType::deeppwell:
      dir = PortDirection::well();
      break;
    case PwrGndType::none:
      error(1291, pg_pin_group, "unknown pg_type.");
      break;
    default:
      break;
    }
    pg_port->setPwrGndType(type);
    pg_port->setDirection(dir);
  }
  if (std::string_view voltage_name =
        pg_pin_group->findAttrString("voltage_name");
      !voltage_name.empty())
    pg_port->setVoltageName(voltage_name);
}

////////////////////////////////////////////////////////////////

void
LibertyReader::readPortDir(const LibertyPortSeq &ports,
                           AstGroupRef port_group)
{
  AstSimpleAttrRef dir_attr = port_group->findSimpleAttr(LibertyKw::direction);
  if (!dir_attr)
    return;
  std::string_view dir = dir_attr->stringValue();
  if (dir.empty())
    return;
  const std::pair<std::string_view, const PortDirection *> kDirs[] = {
    {"input", PortDirection::input()},
    {"output", PortDirection::output()},
    {"inout", PortDirection::bidirect()},
    {"internal", PortDirection::internal()},
  };
  const PortDirection *port_dir = PortDirection::unknown();
  if (auto found = findByName(dir, kDirs))
    port_dir = *found;
  else
    warn(1240, dir_attr, "unknown port direction.");
  for (LibertyPort *port : ports)
    port->setDirection(port_dir);
}

void
LibertyReader::readPortAttributes(LibertyCell *cell,
                                  const LibertyPortSeq &ports,
                                  AstGroupRef port_group)
{
  auto forEachPort = [&](auto &&fn) {
    for (LibertyPort *port : ports)
      fn(port);
  };
  auto applyBools = [&](const auto &table) {
    for (const auto &[name, set_fn] : table) {
      if (auto v = parseAttrBool(
            port_group->findSimpleAttr(name),
            [&](AstSimpleAttrRef a) { warn(1238, a, "{} attribute is not boolean.", a->name()); },
            [&](AstSimpleAttrRef a) { warn(1239, a, "{} attribute is not boolean.", a->name()); })) {
        for (LibertyPort *port : ports)
          (port->*set_fn)(*v);
      }
    }
  };

  readCapacitance(ports, port_group);

  if (auto v = port_group->findAttrFloat("min_fanout"))
    forEachPort([&](LibertyPort *p) { p->setFanoutLimit(*v, MinMax::min()); });
  if (auto v = port_group->findAttrFloat("max_fanout"))
    forEachPort([&](LibertyPort *p) { p->setFanoutLimit(*v, MinMax::max()); });
  if (auto v = port_group->findAttrFloat("fanout_load"))
    forEachPort([&](LibertyPort *p) { p->setFanoutLoad(*v); });
  if (auto v = port_group->findAttrFloat("min_period"))
    forEachPort([&](LibertyPort *p) { p->setMinPeriod(*v * time_scale_); });

  using PortBoolEntry =
    std::pair<std::string_view, void (LibertyPort::*)(bool)>;
  static constexpr PortBoolEntry kClkBools[] = {
    {"clock", &LibertyPort::setIsClock},
    {"clock_gate_clock_pin", &LibertyPort::setIsClockGateClock},
    {"clock_gate_enable_pin", &LibertyPort::setIsClockGateEnable},
    {"clock_gate_test_pin", &LibertyPort::setIsClockGateTest},
    {"clock_gate_out_pin", &LibertyPort::setIsClockGateOut},
    {"is_pll_feedback_pin", &LibertyPort::setIsPllFeedback},
  };
  applyBools(kClkBools);

  if (std::string_view pulse = port_group->findAttrString("pulse_clock");
      !pulse.empty()) {
    struct PulseEdges { const RiseFall *trigger, *sense; };
    const RiseFall *rise = RiseFall::rise();
    const RiseFall *fall = RiseFall::fall();
    const std::pair<std::string_view, PulseEdges> kPulses[] = {
      {"rise_triggered_high_pulse", {rise, rise}},
      {"rise_triggered_low_pulse", {rise, fall}},
      {"fall_triggered_high_pulse", {fall, rise}},
      {"fall_triggered_low_pulse", {fall, fall}},
    };
    if (auto e = findByName(pulse, kPulses))
      forEachPort([&](LibertyPort *p) { p->setPulseClk(e->trigger, e->sense); });
    else
      warn(1242, port_group, "pulse_latch unknown pulse type.");
  }

  if (dynamic_cast<TestCell *>(cell)) {
    if (std::string_view type = port_group->findAttrString("signal_type");
        !type.empty()) {
      static constexpr std::pair<std::string_view, ScanSignalType> kSigTypes[] = {
        {"test_scan_enable", ScanSignalType::enable},
        {"test_scan_enable_inverted", ScanSignalType::enable_inverted},
        {"test_scan_clock", ScanSignalType::clock},
        {"test_scan_clock_a", ScanSignalType::clock_a},
        {"test_scan_clock_b", ScanSignalType::clock_b},
        {"test_scan_in", ScanSignalType::input},
        {"test_scan_in_inverted", ScanSignalType::input_inverted},
        {"test_scan_out", ScanSignalType::output},
        {"test_scan_out_inverted", ScanSignalType::output_inverted},
      };
      if (auto sig = findByName(type, kSigTypes))
        forEachPort([&](LibertyPort *p) { p->setScanSignalType(*sig); });
      else
        warn(1299, port_group, "unknown signal_type {}.", type);
    }
  }

  readMinPulseWidth(cell, ports, port_group);
  makePortFuncs(cell, ports, port_group);

  static constexpr PortBoolEntry kPwrBools[] = {
    {"isolation_cell_data_pin", &LibertyPort::setIsolationCellData},
    {"isolation_cell_enable_pin", &LibertyPort::setIsolationCellEnable},
    {"level_shifter_data_pin", &LibertyPort::setLevelShifterData},
    {"switch_pin", &LibertyPort::setIsSwitch},
  };
  applyBools(kPwrBools);

  if (std::string_view gnd = port_group->findAttrString("related_ground_pin");
      !gnd.empty()) {
    LibertyPort *rel = cell->findLibertyPort(gnd);
    forEachPort([&](LibertyPort *p) { p->setRelatedGroundPort(rel); });
  }
  if (std::string_view pwr = port_group->findAttrString("related_power_pin");
      !pwr.empty()) {
    LibertyPort *rel = cell->findLibertyPort(pwr);
    forEachPort([&](LibertyPort *p) { p->setRelatedPowerPort(rel); });
  }

  static constexpr std::string_view kDrvWf[2] = {
    "driver_waveform_rise", "driver_waveform_fall"};
  for (const RiseFall *rf : RiseFall::range()) {
    std::string_view name = port_group->findAttrString(kDrvWf[rf->index()]);
    if (name.empty())
      continue;
    if (DriverWaveform *wf = library_->findDriverWaveform(name))
      forEachPort([&](LibertyPort *p) { p->setDriverWaveform(wf, rf); });
  }
}

void
LibertyReader::readCapacitance(const LibertyPortSeq &ports,
                               AstGroupRef port_group)
{
  if (auto cap = port_group->findAttrFloat("capacitance")) {
    for (LibertyPort *port : ports)
      port->setCapacitance(*cap * cap_scale_);
  }

  static constexpr std::string_view kRfCap[2]{
    "rise_capacitance", "fall_capacitance"};
  static constexpr std::string_view kRfCapRange[2]{
    "rise_capacitance_range", "fall_capacitance_range"};
  static constexpr std::string_view kMmCap[2]{
    "min_capacitance", "max_capacitance"};
  static constexpr std::string_view kMmTrans[2]{
    "min_transition", "max_transition"};

  for (LibertyPort *port : ports) {
    for (const RiseFall *rf : RiseFall::range()) {
      const size_t idx = rf->index();
      if (auto cap = port_group->findAttrFloat(kRfCap[idx])) {
        for (const MinMax *mm : MinMax::range())
          port->setCapacitance(rf, mm, *cap * cap_scale_);
      }
      if (AstComplexAttrRef attr =
            port_group->findComplexAttr(kRfCapRange[idx])) {
        AstValRange values = attr->values();
        if (values.size() == 2) {
          if (auto [cap_min, ok] = values[0]->floatValue(); ok)
            port->setCapacitance(rf, MinMax::min(), cap_min * cap_scale_);
          if (auto [cap_max, ok] = values[1]->floatValue(); ok)
            port->setCapacitance(rf, MinMax::max(), cap_max * cap_scale_);
        }
      }
    }

    for (const MinMax *mm : MinMax::range()) {
      const size_t idx = mm->index();
      if (auto limit = port_group->findAttrFloat(kMmCap[idx]))
        port->setCapacitanceLimit(*limit * cap_scale_, mm);
      if (auto limit = port_group->findAttrFloat(kMmTrans[idx])) {
        if (mm == MinMax::max() && *limit == 0.0F)
          warn(1241, port_group, "max_transition is 0.0.");
        port->setSlewLimit(*limit * time_scale_, mm);
      }
    }

    auto setCapDefault = [&](LibertyPort *p) {
      const PortDirection *dir = p->direction();
      float def_cap = 0.0F;
      if (dir->isInput())
        def_cap = library_->defaultInputPinCap();
      else if (dir->isOutput() || dir->isTristate())
        def_cap = library_->defaultOutputPinCap();
      else if (dir->isBidirect())
        def_cap = library_->defaultBidirectPinCap();
      for (const MinMax *mm : MinMax::range()) {
        for (const RiseFall *rf : RiseFall::range()) {
          float cap;
          bool exists;
          p->capacitance(rf, mm, cap, exists);
          if (!exists)
            p->setCapacitance(rf, mm, def_cap);
        }
      }
    };
    if (port->isBus() || port->isBundle()) {
      LibertyPortMemberIterator member_iter(port);
      while (member_iter.hasNext())
        setCapDefault(member_iter.next());
    }
    else
      setCapDefault(port);
  }
}

void
LibertyReader::readMinPulseWidth(LibertyCell *cell,
                                 const LibertyPortSeq &ports,
                                 AstGroupRef port_group)
{
  const auto high = port_group->findAttrFloat("min_pulse_width_high");
  const auto low = port_group->findAttrFloat("min_pulse_width_low");
  if (!high && !low)
    return;

  const TimingArcAttrsPtr timing_attrs = std::make_shared<TimingArcAttrs>();
  timing_attrs->setTimingType(TimingType::min_pulse_width);
  timing_attrs->setOwnsModels(false);
  TableTemplate *scalar_template =
    library_->findTableTemplate("scalar", TableTemplateType::delay);

  for (const RiseFall *rf : RiseFall::range()) {
    const auto &mpw_opt = (rf == RiseFall::rise()) ? high : low;
    if (!mpw_opt)
      continue;
    const float mpw = *mpw_opt * time_scale_;
    for (LibertyPort *port : ports)
      port->setMinPulseWidth(rf, mpw);
    TableModels check_models(TableModel(library_->makeTable(mpw),
                                        scalar_template,
                                        ScaleFactorType::min_pulse_width, rf));
    timing_attrs->setModel(
      rf, library_->makeCheckTableModel(cell, std::move(check_models)));
  }

  for (LibertyPort *port : ports)
    builder_.makeTimingArcs(cell, port, port, nullptr, timing_attrs);
}

void
LibertyReader::makePortFuncs(LibertyCell *cell,
                             const LibertyPortSeq &ports,
                             AstGroupRef port_group)
{
  if (AstSimpleAttrRef func_attr = port_group->findSimpleAttr("function")) {
    if (std::string_view func = func_attr->stringValue(); !func.empty()) {
      FuncExpr *expr = parseFunc(func, "function", cell, func_attr->line());
      for (LibertyPort *port : ports) {
        port->setFunction(expr);
        if (expr && expr->checkSize(port))
          warn(1195, func_attr->line(),
               "port {} function size does not match port size.", port->name());
      }
    }
  }
  if (AstSimpleAttrRef tri_attr = port_group->findSimpleAttr("three_state")) {
    if (std::string_view tri = tri_attr->stringValue(); !tri.empty()) {
      if (FuncExpr *disable = parseFunc(tri, "three_state", cell, tri_attr->line())) {
        FuncExpr *enable = disable->invert();
        for (LibertyPort *port : ports) {
          port->setTristateEnable(enable);
          if (port->direction() == PortDirection::output())
            port->setDirection(PortDirection::tristate());
        }
      }
    }
  }
}

////////////////////////////////////////////////////////////////

namespace {

struct SeqSpec {
  std::string_view group;
  bool is_register;
  std::string_view clk_attr;
  std::string_view data_attr;
};

constexpr SeqSpec kSeqSpecs[] = {
  {"ff", true, "clocked_on", "next_state"},
  {"ff_bank", true, "clocked_on", "next_state"},
  {"latch", false, "enable", "data_in"},
  {"latch_bank", false, "enable", "data_in"},
};

constexpr std::pair<std::string_view, LogicValue> kSeqLogicValues[] = {
  {"L", LogicValue::zero}, {"H", LogicValue::one}, {"X", LogicValue::unknown},
};

struct SeqPortSpec {
  std::string_view out_name{};
  std::string_view out_inv_name{};
  size_t size = 1;
  bool is_bus = false;
};

SeqPortSpec
parseSeqPortSpec(AstGroupRef group)
{
  AstValRange params = group->params();
  switch (params.size()) {
  case 1:
    return {group->firstParam(), {}, 1, false};
  case 2:
    return {group->firstParam(), group->secondParam(), 1, false};
  case 3: {
    // (out, out_inv, width) or (ignored_in, out, out_inv) as 1-bit bus.
    auto [size_flt, valid] = params[2]->floatValue();
    if (valid) {
      return {group->firstParam(), group->secondParam(),
              static_cast<size_t>(size_flt), true};
    }
    return {group->secondParam(), params[2]->stringValue(), 1, true};
  }
  default:
    return {};
  }
}

}  // namespace

void
LibertyReader::makeSequentials(LibertyCell *cell,
                               AstGroupRef cell_group)
{
  auto makeInternalPort = [&](std::string_view name,
                              const SeqPortSpec &ports) -> LibertyPort * {
    if (name.empty())
      return nullptr;
    LibertyPort *port = ports.is_bus
      ? makeBusPort(cell, name, static_cast<int>(ports.size) - 1, 0, nullptr)
      : makePort(cell, name);
    port->setDirection(PortDirection::internal());
    return port;
  };
  auto makeSeqFunc = [&](AstGroupRef seq_group, std::string_view attr_name,
                         size_t size) -> FuncExpr * {
    std::string_view attr = seq_group->findAttrString(attr_name);
    if (attr.empty())
      return nullptr;
    FuncExpr *expr = parseFunc(attr, attr_name, cell, seq_group->line());
    if (expr && expr->checkSize(static_cast<int>(size))) {
      warn(1196, seq_group, "{} {} bus width mismatch.",
           seq_group->type(), attr_name);
      FuncExpr::destroy(expr);
      return nullptr;
    }
    return expr;
  };
  auto getLogicVal = [&](AstGroupRef seq_group, std::string_view attr_name) {
    AstSimpleAttrRef attr = seq_group->findSimpleAttr(attr_name);
    if (!attr)
      return LogicValue::unknown;
    std::string_view str = attr->stringValue();
    if (auto val = findByName(str, kSeqLogicValues))
      return *val;
    warn(1282, attr, "attribute {} value {} not recognized.", attr->name(), str);
    return LogicValue::unknown;
  };

  for (const SeqSpec &spec : kSeqSpecs) {
    for (AstGroupRef seq_group : cell_group->findSubgroups(spec.group)) {
      const SeqPortSpec ports = parseSeqPortSpec(seq_group);
      LibertyPort *out_port = makeInternalPort(ports.out_name, ports);
      LibertyPort *out_port_inv = makeInternalPort(ports.out_inv_name, ports);
      FuncExpr *clk_expr = makeSeqFunc(seq_group, spec.clk_attr, ports.size);
      FuncExpr *data_expr = makeSeqFunc(seq_group, spec.data_attr, ports.size);
      FuncExpr *clr_expr = makeSeqFunc(seq_group, "clear", ports.size);
      FuncExpr *preset_expr = makeSeqFunc(seq_group, "preset", ports.size);
      const LogicValue var1 = getLogicVal(seq_group, "clear_preset_var1");
      const LogicValue var2 = getLogicVal(seq_group, "clear_preset_var2");
      cell->makeSequential(ports.size, spec.is_register, clk_expr, data_expr,
                           clr_expr, preset_expr, var1, var2,
                           out_port, out_port_inv);
    }
  }

  if (AstGroupRef lut_group = cell_group->findSubgroup("lut")) {
    const SeqPortSpec ports = parseSeqPortSpec(lut_group);
    makeInternalPort(ports.out_name, ports);
    makeInternalPort(ports.out_inv_name, ports);
  }
}

////////////////////////////////////////////////////////////////

namespace {

constexpr std::pair<std::string_view, void (LibertyCell::*)(bool)>
  kCellBoolAttrs[] = {
    {"dont_use", &LibertyCell::setDontUse},
    {"is_macro_cell", &LibertyCell::setIsMacro},
    {"is_pad", &LibertyCell::setIsPad},
    {"is_level_shifter", &LibertyCell::setIsLevelShifter},
    {"is_clock_cell", &LibertyCell::setIsClockCell},
    {"is_isolation_cell", &LibertyCell::setIsIsolationCell},
    {"always_on", &LibertyCell::setAlwaysOn},
    {"interface_timing", &LibertyCell::setInterfaceTiming},
    {"is_memory", &LibertyCell::setIsMemory},
    {"pad_cell", &LibertyCell::setIsPad},  // After is_pad to preserve precedence.
  };

constexpr std::pair<std::string_view, LevelShifterType> kLevelShifterTypes[] = {
  {"HL", LevelShifterType::HL},
  {"LH", LevelShifterType::LH},
  {"HL_LH", LevelShifterType::HL_LH},
};

constexpr std::pair<std::string_view, SwitchCellType> kSwitchCellTypes[] = {
  {"coarse_grain", SwitchCellType::coarse_grain},
  {"fine_grain", SwitchCellType::fine_grain},
};

}  // namespace

void
LibertyReader::readCellAttributes(LibertyCell *cell,
                                  AstGroupRef cell_group)
{
  if (auto v = cell_group->findAttrFloat("area"))
    cell->setArea(*v);
  if (auto v = cell_group->findAttrFloat("cell_leakage_power"))
    cell->setLeakagePower(*v * power_scale_);
  if (auto v = cell_group->findAttrFloat("ocv_arc_depth"))
    cell->setOcvArcDepth(*v);

  if (auto s = cell_group->findAttrString("cell_footprint"); !s.empty())
    cell->setFootprint(s);
  if (auto s = cell_group->findAttrString("user_function_class"); !s.empty())
    cell->setUserFunctionClass(s);

  for (const auto &[name, set_fn] : kCellBoolAttrs) {
    const auto v = parseAttrBool(
      cell_group->findSimpleAttr(name),
      [&](AstSimpleAttrRef a) { warn(1279, a, "{} attribute is not boolean.", a->name()); },
      [&](AstSimpleAttrRef a) { warn(1280, a, "{} attribute is not boolean.", a->name()); });
    if (v)
      (cell->*set_fn)(*v);
  }
  if (cell_group->findSubgroup("memory"))
    cell->setIsMemory(true);

  if (auto s = cell_group->findAttrString("level_shifter_type"); !s.empty()) {
    if (auto v = findByName(s, kLevelShifterTypes))
      cell->setLevelShifterType(*v);
    else
      warn(1228, cell_group, "level_shifter_type must be HL, LH, or HL_LH");
  }
  if (auto s = cell_group->findAttrString("switch_cell_type"); !s.empty()) {
    if (auto v = findByName(s, kSwitchCellTypes))
      cell->setSwitchCellType(*v);
    else
      warn(1229, cell_group, "switch_cell_type must be coarse_grain or fine_grain");
  }
  if (auto cg = cell_group->findAttrString("clock_gating_integrated_cell");
      !cg.empty()) {
    if (stringBeginEqual(cg, "latch_posedge"))
      cell->setClockGateType(ClockGateType::latch_posedge);
    else if (stringBeginEqual(cg, "latch_negedge"))
      cell->setClockGateType(ClockGateType::latch_negedge);
    else
      cell->setClockGateType(ClockGateType::other);
  }

  readOcvDerateFactors(cell, cell_group);
  if (auto name = cell_group->findAttrString("ocv_derate_group");
      !name.empty()) {
    if (OcvDerate *derate = cell->findOcvDerate(name))
      cell->setOcvDerate(derate);
    else if (OcvDerate *lib_derate = library_->findOcvDerate(name))
      cell->setOcvDerate(lib_derate);
    else
      warn(1237, cell_group, "OCV derate group named {} not found.", name);
  }
  if (auto name = cell_group->findAttrString("scaling_factors"); !name.empty()) {
    if (ScaleFactors *sf = library_->findScaleFactors(name))
      cell->setScaleFactors(sf);
    else
      warn(1230, cell_group, "scaling_factors {} not found.", name);
  }

  readLeakageGroups(cell, cell_group);
  readGeneratedClocks(cell, cell_group);
  readStatetable(cell, cell_group);
  readModeDefs(cell, cell_group);
}

void
LibertyReader::readModeDefs(LibertyCell *cell,
                            AstGroupRef cell_group)
{
  for (AstGroupRef mode_group : cell_group->findSubgroups("mode_definition")) {
    if (!mode_group->hasFirstParam()) {
      warn(1263, mode_group, "mode definition missing name.");
      continue;
    }
    ModeDef *mode_def = cell->makeModeDef(mode_group->firstParam());
    for (AstGroupRef val_group : mode_group->findSubgroups("mode_value")) {
      if (!val_group->hasFirstParam()) {
        warn(1264, val_group, "mode value missing name.");
        continue;
      }
      ModeValueDef *mv = mode_def->defineValue(val_group->firstParam());
      if (std::string_view sdf = val_group->findAttrString(LibertyKw::sdf_cond);
          !sdf.empty())
        mv->setSdfCond(std::string(sdf));
      if (std::string_view when = val_group->findAttrString(LibertyKw::when);
          !when.empty())
        mv->setCond(parseFunc(when, "when", cell, val_group->line()));
    }
  }
}

void
LibertyReader::readLeakageGroups(LibertyCell *cell,
                                 AstGroupRef cell_group)
{
  for (AstGroupRef leak_group :
         cell_group->findSubgroups(LibertyKw::leakage_power)) {
    AstSimpleAttrRef when_attr, val_attr, pg_attr;
    for (AstSimpleAttrRef a : leak_group->simpleAttrs()) {
      switch (a->kw()) {
      case LibertyKw::when: when_attr = a; break;
      case LibertyKw::value: val_attr = a; break;
      case LibertyKw::related_pg_pin: pg_attr = a; break;
      default: break;
      }
    }
    FuncExpr *when = when_attr
      ? parseWhenCached(when_attr->stringValue(), cell, leak_group->line())
      : nullptr;
    if (val_attr) {
      if (auto [power, ok] = val_attr.value().floatValue(); ok) {
        cell->makeLeakagePower(findLibertyPortAttr(cell, pg_attr), when,
                               power * power_scale_);
        continue;
      }
    }
    FuncExpr::destroy(when);
    warn(1307, leak_group, "leakage_power missing value.");
  }
}

void
LibertyReader::readGeneratedClocks(LibertyCell *cell,
                                   AstGroupRef cell_group)
{
  for (AstGroupRef grp : cell_group->findSubgroups("generated_clock")) {
    if (!grp->hasFirstParam()) {
      warn(1344, grp, "generated_clock missing name.");
      continue;
    }
    std::string clock_pin(grp->findAttrString("clock_pin"));
    trim(clock_pin);
    if (clock_pin.empty()) {
      warn(1345, grp, "generated_clock missing clock_pin.");
      continue;
    }
    std::string name(grp->firstParam());
    std::string master_pin(grp->findAttrString("master_pin"));
    trim(master_pin);
    int divided_by = grp->findAttrInt("divided_by").value_or(1);
    int multiplied_by = grp->findAttrInt("multiplied_by").value_or(1);
    float duty_cycle = grp->findAttrFloat("duty_cycle").value_or(0.0F);
    bool invert = parseAttrBool(
      grp->findSimpleAttr("invert"),
      [&](AstSimpleAttrRef a) { warn(1288, a, "{} attribute is not boolean.", a->name()); },
      [&](AstSimpleAttrRef a) { warn(1289, a, "{} attribute is not boolean.", a->name()); })
      .value_or(false);

    IntSeq edges;
    if (AstComplexAttrRef edges_attr = grp->findComplexAttr("edges")) {
      FloatSeq vals;
      readFloatSeq(edges_attr, 1.0F, vals);
      for (float v : vals)
        edges.push_back(static_cast<int>(v));
    }
    FloatSeq edge_shifts;
    if (AstComplexAttrRef shifts_attr = grp->findComplexAttr("shifts"))
      readFloatSeq(shifts_attr, time_scale_, edge_shifts);

    cell->makeLibertyGenClk(
      name.c_str(), clock_pin.c_str(),
      master_pin.empty() ? nullptr : master_pin.c_str(),
      divided_by, multiplied_by, duty_cycle, invert,
      edges.empty() ? nullptr : &edges,
      edge_shifts.empty() ? nullptr : &edge_shifts);
  }
}

static EnumNameMap<StateInputValue> state_input_value_name_map = {
  {StateInputValue::low, "L"},
  {StateInputValue::high, "H"},
  {StateInputValue::dont_care, "-"},
  {StateInputValue::low_high, "L/H"},
  {StateInputValue::high_low, "H/L"},
  {StateInputValue::rise, "R"},
  {StateInputValue::fall, "F"},
  {StateInputValue::not_rise, "~R"},
  {StateInputValue::not_fall, "~F"}
};

static EnumNameMap<StateInternalValue> state_internal_value_name_map = {
  {StateInternalValue::low, "L"},
  {StateInternalValue::high, "H"},
  {StateInternalValue::unspecified, "-"},
  {StateInternalValue::low_high, "L/H"},
  {StateInternalValue::high_low, "H/L"},
  {StateInternalValue::unknown, "X"},
  {StateInternalValue::hold, "N"}
};

template <typename EnumT, typename OnUnknown>
static std::vector<EnumT>
parseStateValues(const StringSeq &tokens,
                 const EnumNameMap<EnumT> &name_map,
                 EnumT fallback,
                 OnUnknown &&on_unknown)
{
  std::vector<EnumT> result;
  result.reserve(tokens.size());
  for (const std::string &tok : tokens) {
    EnumT value = fallback;
    bool exists = false;
    name_map.find(tok, value, exists);
    if (!exists)
      on_unknown(tok);
    result.push_back(value);
  }
  return result;
}

void
LibertyReader::readStatetable(LibertyCell *cell,
                              AstGroupRef cell_group)
{
  for (AstGroupRef st_group : cell_group->findSubgroups("statetable")) {
    AstSimpleAttrRef table_attr = st_group->findSimpleAttr("table");
    if (!table_attr)
      continue;
    const StringSeq input_ports = parseTokens(st_group->firstParam());
    const StringSeq internal_ports = parseTokens(st_group->secondParam());
    const StringSeq table_rows = parseTokens(table_attr->stringValue(), ",");
    auto badInput = [&](const std::string &tok) {
      warn(1304, table_attr, "table input value '{}' not recognized.", tok);
    };
    auto badInternal = [&](const std::string &tok) {
      warn(1305, table_attr, "table internal value '{}' not recognized.", tok);
    };

    StatetableRows table;
    table.reserve(table_rows.size());
    for (const std::string &row : table_rows) {
      const StringSeq row_groups = parseTokens(row, ":");
      if (row_groups.size() != 3) {
        warn(1300, table_attr, "table row must have 3 groups separated by ':'.");
        break;
      }
      StringSeq inputs = parseTokens(row_groups[0]);
      StringSeq currents = parseTokens(row_groups[1]);
      StringSeq nexts = parseTokens(row_groups[2]);
      if (inputs.size() != input_ports.size()) {
        warn(1301, table_attr, "table row has {} input values but {} are required.",
             inputs.size(), input_ports.size());
        break;
      }
      if (currents.size() != internal_ports.size()) {
        warn(1302, table_attr, "table row has {} current values but {} are required.",
             currents.size(), internal_ports.size());
        break;
      }
      if (nexts.size() != internal_ports.size()) {
        warn(1303, table_attr, "table row has {} next values but {} are required.",
             nexts.size(), internal_ports.size());
        break;
      }
      StateInputValues input_vals = parseStateValues(
        inputs, state_input_value_name_map, StateInputValue::dont_care, badInput);
      StateInternalValues current_vals = parseStateValues(
        currents, state_internal_value_name_map, StateInternalValue::unknown, badInternal);
      StateInternalValues next_vals = parseStateValues(
        nexts, state_internal_value_name_map, StateInternalValue::unknown, badInternal);
      table.emplace_back(input_vals, current_vals, next_vals);
    }

    LibertyPortSeq input_port_ptrs;
    input_port_ptrs.reserve(input_ports.size());
    auto test_cell = cell->testCell();
    for (const std::string &input : input_ports) {
      LibertyPort *port = cell->findLibertyPort(input);
      if (!port && test_cell)
        port = test_cell->findLibertyPort(input);
      if (port)
        input_port_ptrs.push_back(port);
      else
        warn(1298, st_group, "statetable input port {} not found.", input);
    }
    LibertyPortSeq internal_port_ptrs;
    internal_port_ptrs.reserve(internal_ports.size());
    for (const std::string &internal : internal_ports) {
      LibertyPort *port = cell->findLibertyPort(internal);
      internal_port_ptrs.push_back(port ? port : makePort(cell, internal));
    }
    cell->makeStatetable(input_port_ptrs, internal_port_ptrs, table);
  }
}

void
LibertyReader::readInternalPowerGroups(LibertyCell *cell,
                                       const LibertyPortSeq &ports,
                                       AstGroupRef port_group)
{
  auto ipwr_groups = port_group->findSubgroups(LibertyKw::internal_power);
  if (ports.empty() || ipwr_groups.empty())
    return;
  const float energy_scale = volt_scale_ * volt_scale_ * cap_scale_;
  auto readPowerModel = [&](AstGroupRef grp, const RiseFall *rf) {
    auto [table, tbl_template] =
      readTableAndTemplate(grp, TableTemplateType::power, energy_scale);
    if (!table)
      return InternalPowerModel();
    return InternalPowerModel(
      library_->makeTableModel(std::move(table), tbl_template,
                               ScaleFactorType::internal_power, rf));
  };

  LibertyPortSeq related_ports;
  for (LibertyPort *port : ports) {
    for (AstGroupRef ipwr_group : ipwr_groups) {
      AstSimpleAttrRef rel_pin_attr, rel_pg_attr, when_attr;
      for (AstSimpleAttrRef a : ipwr_group->simpleAttrs()) {
        switch (a->kw()) {
        case LibertyKw::related_pin: rel_pin_attr = a; break;
        case LibertyKw::related_pg_pin: rel_pg_attr = a; break;
        case LibertyKw::when: when_attr = a; break;
        default: break;
        }
      }
      related_ports.clear();
      if (rel_pin_attr) {
        forEachWhitespaceToken(
          rel_pin_attr->stringValue(), [&](std::string_view port_name) {
            if (LibertyPort *rp = libertyReaderFindPort(cell, port_name))
              related_ports.push_back(rp);
            else
              warn(1306, ipwr_group, "port {} not found.", port_name);
          });
      }
      LibertyPort *related_pg_port = findLibertyPortAttr(cell, rel_pg_attr);
      FuncExpr *when_expr = when_attr
        ? parseWhenCached(when_attr->stringValue(), cell, ipwr_group->line())
        : nullptr;
      // Non-owning view into when_cache_.
      const std::shared_ptr<FuncExpr> when(std::shared_ptr<void>{}, when_expr);

      AstGroupRef rf_pwr_grp[2]{};
      AstGroupRef all_pwr_grp{};
      for (AstGroupRef sub : ipwr_group->subgroups()) {
        AstGroupRef *slot = nullptr;
        switch (sub->kw()) {
        case LibertyKw::rise_power: slot = &rf_pwr_grp[0]; break;
        case LibertyKw::fall_power: slot = &rf_pwr_grp[1]; break;
        case LibertyKw::power: slot = &all_pwr_grp; break;
        default: break;
        }
        if (slot && !*slot)
          *slot = sub;
      }
      InternalPowerModels models{};
      for (const RiseFall *rf : RiseFall::range()) {
        if (AstGroupRef grp = rf_pwr_grp[rf->index()])
          models[rf->index()] = readPowerModel(grp, rf);
      }
      if (all_pwr_grp)
        models.fill(readPowerModel(all_pwr_grp, RiseFall::rise()));

      if (related_ports.empty()) {
        cell->makeInternalPower(port, nullptr, related_pg_port, when, models);
        continue;
      }
      for (LibertyPort *rp : related_ports)
        cell->makeInternalPower(port, rp, related_pg_port, when, models);
    }
  }
}

////////////////////////////////////////////////////////////////

void
LibertyReader::makeTimingArcs(LibertyCell *cell,
                              const LibertyPortSeq &ports,
                              AstGroupRef port_group)
{
  for (AstGroupRef timing_group :
         port_group->findSubgroups(LibertyKw::timing)) {
    AstSimpleAttrRef sense_attr, type_attr, when_attr;
    AstSimpleAttrRef sdf_attr, sdf_start_attr, sdf_end_attr;
    AstSimpleAttrRef ocv_depth_attr, rel_out_attr, rel_pin_attr, rel_bus_attr;
    for (AstSimpleAttrRef a : timing_group->simpleAttrs()) {
      switch (a->kw()) {
      case LibertyKw::timing_sense: sense_attr = a; break;
      case LibertyKw::timing_type: type_attr = a; break;
      case LibertyKw::when: when_attr = a; break;
      case LibertyKw::sdf_cond: sdf_attr = a; break;
      case LibertyKw::sdf_cond_start: sdf_start_attr = a; break;
      case LibertyKw::sdf_cond_end: sdf_end_attr = a; break;
      case LibertyKw::ocv_arc_depth: ocv_depth_attr = a; break;
      case LibertyKw::related_output_pin: rel_out_attr = a; break;
      case LibertyKw::related_pin: rel_pin_attr = a; break;
      case LibertyKw::related_bus_pins: rel_bus_attr = a; break;
      default: break;
      }
    }

    TimingArcAttrsPtr timing_attrs = std::make_shared<TimingArcAttrs>();
    if (sense_attr) {
      static constexpr std::pair<std::string_view, TimingSense> kSenses[] = {
        {"positive_unate", TimingSense::positive_unate},
        {"negative_unate", TimingSense::negative_unate},
        {"non_unate", TimingSense::non_unate},
      };
      std::string_view sense_name = sense_attr->stringValue();
      if (auto s = findByName(sense_name, kSenses))
        timing_attrs->setTimingSense(*s);
      else
        warn(1245, timing_group, "unknown timing_sense {}.", sense_name);
    }

    if (type_attr) {
      std::string_view type_name = type_attr->stringValue();
      TimingType parsed_type = findTimingType(type_name);
      if (parsed_type == TimingType::unknown)
        warn(1244, type_attr, "unknown timing_type {}.", type_name);
      else
        timing_attrs->setTimingType(parsed_type);
    }

    if (when_attr) {
      if (std::string_view when = when_attr->stringValue(); !when.empty())
        timing_attrs->setCond(parseWhenCached(when, cell, when_attr->line()));
    }
    if (sdf_attr)
      timing_attrs->setSdfCond(sdf_attr->stringValue());
    if (sdf_start_attr)
      timing_attrs->setSdfCondStart(sdf_start_attr->stringValue());
    if (sdf_end_attr)
      timing_attrs->setSdfCondEnd(sdf_end_attr->stringValue());

    if (AstComplexAttrRef mode_attr =
          timing_group->findComplexAttr(LibertyKw::mode)) {
      AstValRange mode_values = mode_attr->values();
      if (mode_values.size() != 2)
        warn(1249, mode_attr, "mode requirees 2 values.");
      else {
        if (mode_values[0]->isString())
          timing_attrs->setModeName(mode_values[0]->stringValue());
        else
          warn(1248, mode_attr, "mode name is not a string.");
        if (mode_values[1]->isString())
          timing_attrs->setModeValue(mode_values[1]->stringValue());
        else
          warn(1246, mode_attr, "mode value is not a string.");
      }
    }

    if (ocv_depth_attr) {
      if (auto [v, ok] = ocv_depth_attr->value().floatValue(); ok)
        timing_attrs->setOcvArcDepth(v);
    }

    const DelayModelType dm = cell->libertyLibrary()->delayModelType();
    if (dm == DelayModelType::table)
      makeTableModels(cell, timing_group, *timing_attrs);
    else if (dm == DelayModelType::cmos_linear)
      makeLinearModels(cell, timing_group, *timing_attrs);

    LibertyPort *related_output_port = findLibertyPortAttr(cell, rel_out_attr);
    const std::string_view rel_pins =
      rel_pin_attr ? rel_pin_attr->stringValue() : std::string_view{};
    const std::string_view rel_buses =
      rel_bus_attr ? rel_bus_attr->stringValue() : std::string_view{};
    const bool has_related =
      rel_pins.find_first_not_of(" \t") != std::string_view::npos
      || rel_buses.find_first_not_of(" \t") != std::string_view::npos;
    const TimingType timing_type = timing_attrs->timingType();
    const bool allow_no_related =
      timing_type == TimingType::min_pulse_width
      || timing_type == TimingType::minimum_period
      || timing_type == TimingType::min_clock_tree_path
      || timing_type == TimingType::max_clock_tree_path;

    auto emitRelatedArcs = [&](std::string_view names,
                               LibertyPort *to_port,
                               bool one_to_one) {
      forEachWhitespaceToken(names, [&](std::string_view from_port_name) {
        debugPrint(debug_, "liberty", 2, "  timing {} -> {}",
                   from_port_name, to_port->name());
        makeTimingArcs(cell, from_port_name, to_port, related_output_port,
                       one_to_one, timing_attrs, timing_group->line());
      });
    };

    for (LibertyPort *to_port : ports) {
      if (timing_type == TimingType::combinational
          && to_port->direction()->isInput())
        warn(1209, timing_group, "combinational timing to an input port.");

      if (has_related) {
        emitRelatedArcs(rel_pins, to_port, true);
        emitRelatedArcs(rel_buses, to_port, false);
      }
      else if (allow_no_related) {
        if (to_port->hasMembers()) {
          LibertyPortMemberIterator bit_iter(to_port);
          while (bit_iter.hasNext())
            builder_.makeTimingArcs(cell, nullptr, bit_iter.next(),
                                    related_output_port, timing_attrs);
        }
        else
          builder_.makeTimingArcs(cell, nullptr, to_port,
                                  related_output_port, timing_attrs);
      }
      else
        warn(1243, timing_group, "timing group missing related_pin/related_bus_pin.");
    }
  }
}

void
LibertyReader::makeLinearModels(LibertyCell *cell,
                                AstGroupRef timing_group,
                                TimingArcAttrs &timing_attrs)
{
  LibertyLibrary *library = cell->libertyLibrary();
  const bool is_check = timingTypeIsCheck(timing_attrs.timingType());
  for (const RiseFall *rf : RiseFall::range()) {
    const bool is_rise = (rf == RiseFall::rise());
    float intr = 0.0F;
    if (auto v = timing_group->findAttrFloat(
          is_rise ? "intrinsic_rise" : "intrinsic_fall"))
      intr = *v * time_scale_;
    else {
      bool exists = false;
      library->defaultIntrinsic(rf, intr, exists);
      if (!exists)
        continue;
    }
    if (is_check) {
      timing_attrs.setModel(rf, new CheckLinearModel(cell, intr));
      continue;
    }
    float res = 0.0F;
    if (auto v = timing_group->findAttrFloat(
          is_rise ? "rise_resistance" : "fall_resistance"))
      res = *v * res_scale_;
    else {
      bool exists = false;
      library->defaultPinResistance(rf, PortDirection::output(), res, exists);
    }
    timing_attrs.setModel(rf, new GateLinearModel(cell, intr, res));
  }
}

struct TableComplexAttrs
{
  AstComplexAttrRef values;
  AstComplexAttrRef idx[3];
};

static TableComplexAttrs
findTableComplexAttrs(AstGroupRef group,
                      Report *report,
                      std::string_view filename)
{
  TableComplexAttrs attrs;
  for (AstComplexAttrRef ca : group->complexAttrs()) {
    switch (ca->kw()) {
    case LibertyKw::values:
      if (!attrs.values) attrs.values = ca;
      break;
    case LibertyKw::index_1:
      if (!attrs.idx[0]) attrs.idx[0] = ca;
      break;
    case LibertyKw::index_2:
      if (!attrs.idx[1]) attrs.idx[1] = ca;
      break;
    case LibertyKw::index_3:
      if (!attrs.idx[2]) attrs.idx[2] = ca;
      break;
    default:
      break;
    }
  }
  if (!attrs.values)
    report->fileWarn(1257, filename, group->line(),
                     "{} is missing values.", group->type());
  return attrs;
}

enum TableSlot : uint8_t {
  kDelaySlot,
  kSlewSlot,
  kConstrSlot,
  kRetainDelaySlot,
  kRetainSlewSlot,
  kTableSlotCount
};

struct TableSlotGroups
{
  AstGroupRef main;
  AstGroupRef lvf[3]; // 0: std_dev, 1: mean_shift, 2: skewness
  bool has_sigma{false};
};

static bool
mapTableKw(LibertyKw kw,
           size_t &rf_idx,
           TableSlot &slot) noexcept
{
  constexpr uint16_t base = static_cast<uint16_t>(LibertyKw::cell_rise);
  static_assert(static_cast<uint16_t>(LibertyKw::cell_fall) == base + 1);
  static_assert(static_cast<uint16_t>(LibertyKw::rise_transition) == base + 2);
  static_assert(static_cast<uint16_t>(LibertyKw::fall_transition) == base + 3);
  static_assert(static_cast<uint16_t>(LibertyKw::rise_constraint) == base + 4);
  static_assert(static_cast<uint16_t>(LibertyKw::fall_constraint) == base + 5);
  static_assert(static_cast<uint16_t>(LibertyKw::retaining_rise) == base + 6);
  static_assert(static_cast<uint16_t>(LibertyKw::retaining_fall) == base + 7);
  static_assert(static_cast<uint16_t>(LibertyKw::retain_rise_slew) == base + 8);
  static_assert(static_cast<uint16_t>(LibertyKw::retain_fall_slew) == base + 9);
  const uint32_t off = static_cast<uint32_t>(kw) - base;
  if (off >= kTableSlotCount * 2)
    return false;
  rf_idx = off & 1U;
  slot = static_cast<TableSlot>(off >> 1);
  return true;
}

static bool
isGateTimingType(TimingType timing_type) noexcept
{
  switch (timing_type) {
  case TimingType::clear:
  case TimingType::combinational:
  case TimingType::combinational_fall:
  case TimingType::combinational_rise:
  case TimingType::falling_edge:
  case TimingType::preset:
  case TimingType::rising_edge:
  case TimingType::three_state_disable:
  case TimingType::three_state_disable_rise:
  case TimingType::three_state_disable_fall:
  case TimingType::three_state_enable:
  case TimingType::three_state_enable_fall:
  case TimingType::three_state_enable_rise:
    return true;
  default:
    return false;
  }
}

namespace {

struct TimingSubgroups {
  TableSlotGroups slots[RiseFall::index_count][kTableSlotCount]{};
  AstGroupRef output_current[RiseFall::index_count]{};
  bool has_recv_cap = false;
};

TimingSubgroups
partitionTimingSubgroups(AstGroupRef timing_group)
{
  TimingSubgroups result;
  auto setFirst = [](AstGroupRef &dst, AstGroupRef g) {
    if (!dst)
      dst = g;
  };
  for (AstGroupRef sub : timing_group->subgroups()) {
    const LibertyKw kw = sub->kw();
    size_t rf_i = 0;
    TableSlot slot_id = kDelaySlot;
    if (mapTableKw(kw, rf_i, slot_id)) {
      setFirst(result.slots[rf_i][slot_id].main, sub);
      continue;
    }
    if (kw == LibertyKw::output_current_rise
        || kw == LibertyKw::output_current_fall) {
      setFirst(result.output_current[kw == LibertyKw::output_current_fall], sub);
      continue;
    }
    std::string_view type = sub->type();
    if (type.starts_with("receiver_capacitance")) {
      result.has_recv_cap = true;
      continue;
    }
    if (!type.starts_with("ocv_"))
      continue;
    type.remove_prefix(4);
    static constexpr std::string_view kOcvPrefixes[4]{
      "sigma_", "std_dev_", "mean_shift_", "skewness_"};
    for (size_t kind = 0; kind < 4; ++kind) {
      if (!type.starts_with(kOcvPrefixes[kind]))
        continue;
      if (mapTableKw(lookupLibertyKw(type.substr(kOcvPrefixes[kind].size())),
                     rf_i, slot_id)) {
        TableSlotGroups &slot = result.slots[rf_i][slot_id];
        if (kind == 0)
          slot.has_sigma = true;
        else
          setFirst(slot.lvf[kind - 1], sub);
      }
      break;
    }
  }
  return result;
}

bool
matchesOcvSigma(AstGroupRef group,
                size_t rf_i,
                TableSlot slot_id)
{
  static constexpr std::string_view kSigmaPrefix = "ocv_sigma_";
  const std::string_view type = group->type();
  if (!type.starts_with(kSigmaPrefix))
    return false;
  size_t r = 0;
  TableSlot s = kDelaySlot;
  return mapTableKw(lookupLibertyKw(type.substr(kSigmaPrefix.size())), r, s)
         && r == rf_i && s == slot_id;
}

} // namespace

void
LibertyReader::makeTableModels(LibertyCell *cell,
                               AstGroupRef timing_group,
                               TimingArcAttrs &timing_attrs)
{
  const TimingSubgroups subgroups = partitionTimingSubgroups(timing_group);
  auto checkAxes = [](TableSlot slot_id) {
    return slot_id == kConstrSlot ? &CheckTableModel::checkAxes
                                  : &GateTableModel::checkAxes;
  };

  auto readSlot = [&](TableSlot slot_id,
                      const RiseFall *rf) -> std::optional<TableModel> {
    const AstGroupRef group = subgroups.slots[rf->index()][slot_id].main;
    if (!group)
      return std::nullopt;
    ScaleFactorType scale_type = ScaleFactorType::cell;
    if (slot_id == kSlewSlot || slot_id == kRetainSlewSlot)
      scale_type = ScaleFactorType::transition;
    else if (slot_id == kConstrSlot)
      scale_type = timingTypeScaleFactorType(timing_attrs.timingType());
    return readTableModelVal(group, rf, TableTemplateType::delay,
                             time_scale_, scale_type, checkAxes(slot_id));
  };

  auto buildModels = [&](TableSlot slot_id,
                         const RiseFall *rf,
                         std::optional<TableModel> &&base_model) -> TableModels {
    const size_t rf_i = rf->index();
    const TableSlotGroups &slot = subgroups.slots[rf_i][slot_id];
    const auto check_axes = checkAxes(slot_id);
    TableModels models;
    if (base_model)
      models.setModel(std::move(*base_model));
    auto readLvf = [&](AstGroupRef group, float scale) -> TableModel * {
      auto m = readTableModelVal(group, rf, TableTemplateType::delay,
                                 scale, ScaleFactorType::unknown, check_axes);
      return m ? new TableModel(std::move(*m)) : nullptr;
    };
    if (slot.has_sigma) {
      for (AstGroupRef tg : timing_group->subgroups()) {
        if (!matchesOcvSigma(tg, rf_i, slot_id))
          continue;
        const std::string_view el = tg->findAttrString(LibertyKw::sigma_type);
        const bool both = el.empty() || el == "early_and_late";
        const bool set_early = both || el == "early";
        const bool set_late = both || el == "late";
        if (!set_early && !set_late)
          continue;
        TableModel *model = readLvf(tg, time_scale_);
        if (set_early)
          models.setSigma(model, EarlyLate::early());
        if (set_late)
          models.setSigma(model, EarlyLate::late());
      }
    }
    if (slot.lvf[0])
      models.setStdDev(readLvf(slot.lvf[0], time_scale_));
    if (slot.lvf[1])
      models.setMeanShift(readLvf(slot.lvf[1], time_scale_));
    if (slot.lvf[2])
      models.setSkewness(readLvf(slot.lvf[2], 1.0F));
    return models;
  };

  bool found_model = false;
  timing_attrs.setOwnsModels(false);
  for (const RiseFall *rf : RiseFall::range()) {
    const size_t idx = rf->index();
    auto delay_model = readSlot(kDelaySlot, rf);
    auto slew_model = readSlot(kSlewSlot, rf);
    std::optional<TableModel> fallback_slew;

    if (delay_model || slew_model) {
      const bool has_delay = delay_model.has_value();
      const bool has_slew = slew_model.has_value();
      if (subgroups.slots[idx][kRetainDelaySlot].main
          && has_slew && slew_model->table())
        fallback_slew.emplace(slew_model->table(), slew_model->tblTemplate(),
                              slew_model->scaleFactorType(), rf);
      auto delay_models = buildModels(kDelaySlot, rf, std::move(delay_model));
      auto slew_models = buildModels(kSlewSlot, rf, std::move(slew_model));
      ReceiverModelPtr receiver_model =
        subgroups.has_recv_cap ? readReceiverCapacitance(timing_group, rf)
                               : nullptr;
      const AstGroupRef oc_group = subgroups.output_current[idx];
      OutputWaveforms *output_waveforms =
        oc_group ? readOutputWaveformsGroup(oc_group, rf) : nullptr;
      timing_attrs.setModel(
        rf, library_->makeGateTableModel(cell, std::move(delay_models),
                                         std::move(slew_models),
                                         std::move(receiver_model),
                                         output_waveforms));
      if (isGateTimingType(timing_attrs.timingType())) {
        if (!has_slew)
          warn(1210, timing_group, "missing {}_transition.", rf->name());
        if (!has_delay)
          warn(1211, timing_group, "missing cell_{}.", rf->name());
      }
      found_model = true;
    }

    if (auto retain_delay = readSlot(kRetainDelaySlot, rf)) {
      auto delay_models =
        buildModels(kRetainDelaySlot, rf, std::move(retain_delay));
      TableModels slew_models;
      if (auto retain_slew = readSlot(kRetainSlewSlot, rf))
        slew_models = buildModels(kRetainSlewSlot, rf, std::move(retain_slew));
      else if (fallback_slew)
        slew_models.setModel(std::move(*fallback_slew));
      timing_attrs.setRetainModel(
        rf, library_->makeGateTableModel(cell, std::move(delay_models),
                                         std::move(slew_models)));
      found_model = true;
    }

    if (auto check_model = readSlot(kConstrSlot, rf)) {
      timing_attrs.setModel(
        rf, library_->makeCheckTableModel(
              cell, buildModels(kConstrSlot, rf, std::move(check_model))));
      found_model = true;
    }
  }
  if (!found_model)
    warn(1311, timing_group, "no table models found in timing group.");
}

ReceiverModelPtr
LibertyReader::readReceiverCapacitance(AstGroupRef timing_group,
                                       const RiseFall *rf)
{
  static constexpr std::pair<std::string_view, int> kGroups[2][3] = {
    {{"receiver_capacitance_rise", 0},
     {"receiver_capacitance1_rise", 0},
     {"receiver_capacitance2_rise", 1}},
    {{"receiver_capacitance_fall", 0},
     {"receiver_capacitance1_fall", 0},
     {"receiver_capacitance2_fall", 1}},
  };
  ReceiverModelPtr receiver_model;
  for (const auto &[name, default_index] : kGroups[rf->index()]) {
    AstGroupRef cap_group = timing_group->findSubgroup(name);
    if (!cap_group)
      continue;
    auto model = readTableModelVal(cap_group, rf, TableTemplateType::delay,
                                   cap_scale_, ScaleFactorType::pin_cap);
    if (!model)
      continue;
    if (!ReceiverModel::checkAxes(&*model)) {
      warn(1219, cap_group, "unsupported model axis.");
      continue;
    }
    if (!receiver_model)
      receiver_model = std::make_shared<ReceiverModel>();
    const int index = cap_group->findAttrInt("segment").value_or(default_index);
    receiver_model->setCapacitanceModel(std::move(*model), index, rf);
  }
  return receiver_model;
}

static std::optional<size_t>
findSortedAxisIndex(const FloatSeq &axis, float value)
{
  auto it = std::lower_bound(axis.begin(), axis.end(), value);
  if (it != axis.end() && *it == value)
    return static_cast<size_t>(it - axis.begin());
  return std::nullopt;
}

OutputWaveforms *
LibertyReader::readOutputWaveformsGroup(AstGroupRef current_group,
                                        const RiseFall *rf)
{
  auto vector_groups = current_group->findSubgroups(LibertyKw::vector);
  if (vector_groups.empty())
    return nullptr;

  ccs_entries_buf_.clear();
  ccs_times_buf_.clear();
  ccs_currents_buf_.clear();

  const Units *units = library_->units();
  std::string_view cached_tmpl_name;
  TableTemplate *cached_tmpl = nullptr;
  const TableAxis *tmpl_axes[3]{};
  float axis_scales[3]{1.0F, 1.0F, 1.0F};
  bool axis1_is_slew = true;

  auto appendAxis = [&](const TableComplexAttrs &attrs, size_t k,
                        FloatSeq &buf) -> bool {
    if (attrs.idx[k] && readIndexValues(attrs.idx[k], axis_scales[k], buf))
      return true;
    if (const TableAxis *axis = tmpl_axes[k]) {
      buf.insert(buf.end(), axis->values().begin(), axis->values().end());
      return true;
    }
    return false;
  };

  for (AstGroupRef vector_group : vector_groups) {
    auto ref_time = vector_group->findAttrFloat(LibertyKw::reference_time);
    if (!ref_time) {
      warn(1224, vector_group, "vector reference_time not found.");
      continue;
    }
    if (!vector_group->hasFirstParam())
      continue;
    std::string_view tmpl_name = vector_group->firstParam();
    if (!cached_tmpl || cached_tmpl_name != tmpl_name) {
      TableTemplate *tmpl = findTableTemplateOrWarn(
        vector_group, tmpl_name, TableTemplateType::output_current);
      if (!tmpl)
        continue;
      cached_tmpl = tmpl;
      cached_tmpl_name = tmpl_name;
      tmpl_axes[0] = tmpl->axis1();
      tmpl_axes[1] = tmpl->axis2();
      tmpl_axes[2] = tmpl->axis3();
      axis1_is_slew = tmpl_axes[0]
        && tmpl_axes[0]->variable() == TableAxisVariable::input_net_transition;
      for (size_t k = 0; k < 3; ++k)
        axis_scales[k] = tmpl_axes[k]
          ? tableVariableUnit(tmpl_axes[k]->variable(), units)->scale()
          : 1.0F;
    }

    TableComplexAttrs attrs =
      findTableComplexAttrs(vector_group, report_, filename_);
    if (!attrs.values)
      continue;
    ccs_idx1_buf_.clear();
    ccs_idx2_buf_.clear();
    if (!appendAxis(attrs, 0, ccs_idx1_buf_)
        || !appendAxis(attrs, 1, ccs_idx2_buf_))
      continue;

    // ccs_times_buf_ and ccs_currents_buf_ stay lockstep-aligned per entry.
    const size_t sample_offset = ccs_times_buf_.size();
    appendAxis(attrs, 2, ccs_times_buf_);
    const size_t n_time = ccs_times_buf_.size() - sample_offset;
    appendFloatTable(attrs.values, vector_group,
                     ccs_idx1_buf_.size() * ccs_idx2_buf_.size(), n_time,
                     current_scale_, ccs_currents_buf_);

    if (ccs_idx1_buf_.size() != 1 || ccs_idx2_buf_.size() != 1) {
      warn(1223, vector_group, "vector index_1 and index_2 must have exactly one value.");
      ccs_times_buf_.resize(sample_offset);
      ccs_currents_buf_.resize(sample_offset);
      continue;
    }
    ccs_currents_buf_.resize(sample_offset + n_time);
    const float slew = axis1_is_slew ? ccs_idx1_buf_[0] : ccs_idx2_buf_[0];
    const float cap = axis1_is_slew ? ccs_idx2_buf_[0] : ccs_idx1_buf_[0];
    ccs_entries_buf_.push_back(CcsWaveformEntry{
      slew, cap, *ref_time * time_scale_,
      static_cast<uint32_t>(sample_offset), static_cast<uint32_t>(n_time)});
  }

  if (ccs_entries_buf_.empty())
    return nullptr;

  FloatSeq &slew_values = ccs_idx1_buf_;
  FloatSeq &cap_values = ccs_idx2_buf_;
  slew_values.clear();
  cap_values.clear();
  for (const CcsWaveformEntry &e : ccs_entries_buf_) {
    if (!std::isnan(e.slew))
      slew_values.push_back(e.slew);
    if (!std::isnan(e.cap))
      cap_values.push_back(e.cap);
  }
  auto internSortedAxis = [&](TableAxisVariable var, FloatSeq &vals) {
    std::sort(vals.begin(), vals.end());
    vals.erase(std::unique(vals.begin(), vals.end()), vals.end());
    return internTableAxis(var, vals);
  };
  TableAxisPtr slew_axis =
    internSortedAxis(TableAxisVariable::input_net_transition, slew_values);
  TableAxisPtr cap_axis = internSortedAxis(
    TableAxisVariable::total_output_net_capacitance, cap_values);
  const FloatSeq &slew_ax = slew_axis->values();
  const FloatSeq &cap_ax = cap_axis->values();
  const size_t cap_size = cap_ax.size();
  const size_t grid_size = slew_ax.size() * cap_size;

  FloatSeq ref_times(slew_ax.size(), 0.0F);
  ccs_grid_buf_.assign(grid_size, -1);
  bool already_in_order = (ccs_entries_buf_.size() == grid_size);
  for (size_t i = 0; i < ccs_entries_buf_.size(); ++i) {
    const CcsWaveformEntry &e = ccs_entries_buf_[i];
    const auto slew_idx = findSortedAxisIndex(slew_ax, e.slew);
    const auto cap_idx = findSortedAxisIndex(cap_ax, e.cap);
    if (!slew_idx || !cap_idx) {
      warn(1221, current_group, "output current waveform {:.2e} {:.2e} not found.",
           e.slew, e.cap);
      already_in_order = false;
      continue;
    }
    const size_t grid_idx = *slew_idx * cap_size + *cap_idx;
    ccs_grid_buf_[grid_idx] = static_cast<int32_t>(i);
    ref_times[*slew_idx] = e.ref_time;
    if (grid_idx != i)
      already_in_order = false;
  }

  std::vector<uint32_t> offsets(grid_size + 1);
  size_t total_samples = 0;
  for (size_t w = 0; w < grid_size; ++w) {
    offsets[w] = static_cast<uint32_t>(total_samples);
    if (const int32_t ei = ccs_grid_buf_[w]; ei >= 0)
      total_samples += ccs_entries_buf_[ei].length;
  }
  offsets[grid_size] = static_cast<uint32_t>(total_samples);

  auto packSamples = [&](const FloatSeq &src) -> FloatSeq {
    if (already_in_order)
      return src;
    FloatSeq dst(total_samples, 0.0F);
    float *out = dst.data();
    for (int32_t ei : ccs_grid_buf_) {
      if (ei < 0)
        continue;
      const CcsWaveformEntry &e = ccs_entries_buf_[ei];
      const float *in = src.data() + e.offset;
      out = std::copy(in, in + e.length, out);
    }
    return dst;
  };

  return new OutputWaveforms(std::move(slew_axis), std::move(cap_axis), rf,
                             std::move(offsets), packSamples(ccs_times_buf_),
                             packSamples(ccs_currents_buf_),
                             std::move(ref_times));
}

TableTemplate *
LibertyReader::findTableTemplateOrWarn(AstGroupRef group,
                                       std::string_view template_name,
                                       TableTemplateType template_type)
{
  TableTemplate *tbl_template =
    library_->findTableTemplate(template_name, template_type);
  if (!tbl_template)
    warn(1253, group, "table template {} not found.", template_name);
  return tbl_template;
}

std::pair<TablePtr, TableTemplate *>
LibertyReader::readTableAndTemplate(AstGroupRef table_group,
                                    TableTemplateType template_type,
                                    float scale)
{
  if (library_ && table_group->hasFirstParam()) {
    if (TableTemplate *tbl_template = findTableTemplateOrWarn(
          table_group, table_group->firstParam(), template_type))
      return {readTableModel(table_group, tbl_template, scale), tbl_template};
  }
  return {nullptr, nullptr};
}

std::optional<TableModel>
LibertyReader::readTableModelVal(AstGroupRef table_group,
                                 const RiseFall *rf,
                                 TableTemplateType template_type,
                                 float scale,
                                 ScaleFactorType scale_factor_type,
                                 bool (*check_axes)(const TableModel *))
{
  auto [table, tbl_template] =
    readTableAndTemplate(table_group, template_type, scale);
  if (!table)
    return std::nullopt;
  TableModel table_model(std::move(table), tbl_template, scale_factor_type, rf);
  if (check_axes && !check_axes(&table_model))
    warn(1251, table_group, "unsupported model axis.");
  return table_model;
}

TablePtr
LibertyReader::readTableModel(AstGroupRef table_group,
                              const TableTemplate *tbl_template,
                              float scale)
{
  TableComplexAttrs attrs =
    findTableComplexAttrs(table_group, report_, filename_);
  if (!attrs.values)
    return nullptr;

  auto readValues = [&](size_t rows, size_t cols) {
    FloatSeq table;
    table.reserve(std::max(rows, attrs.values->values().size()) * cols);
    appendFloatTable(attrs.values, table_group, rows, cols, scale, table);
    return table;
  };

  if (!tbl_template->axis1()) {
    if (tbl_template->axis2() || tbl_template->axis3())
      return nullptr;
    axis_values_buf_.clear();
    appendFloatTable(attrs.values, table_group, 1, 1, scale, axis_values_buf_);
    return library_->makeTable(
      axis_values_buf_.empty() ? 0.0F : axis_values_buf_[0]);
  }

  TableAxisPtr axis1 =
    makeTableAxisFromAttr(attrs.idx[0], tbl_template->axis1ptr());
  if (!tbl_template->axis2()) {
    FloatSeq values = readValues(1, axis1->size());
    return library_->makeTable(std::move(values), std::move(axis1));
  }

  TableAxisPtr axis2 =
    makeTableAxisFromAttr(attrs.idx[1], tbl_template->axis2ptr());
  if (!tbl_template->axis3()) {
    FloatSeq values = readValues(axis1->size(), axis2->size());
    return library_->makeTable(std::move(values), std::move(axis1),
                               std::move(axis2));
  }

  TableAxisPtr axis3 =
    makeTableAxisFromAttr(attrs.idx[2], tbl_template->axis3ptr());
  FloatSeq values = readValues(axis1->size() * axis2->size(), axis3->size());
  return library_->makeTable(std::move(values), std::move(axis1),
                             std::move(axis2), std::move(axis3));
}

static bool
checkAxisIncreasing(AstComplexAttrRef idx_attr,
                    const float *data,
                    size_t count,
                    Report *report,
                    std::string_view filename)
{
  bool increasing = true;
  for (size_t i = 1; i < count; ++i) {
    if (data[i] <= data[i - 1]) {
      report->fileWarn(1173, filename, idx_attr->line(),
                       "non-increasing table index values.");
      increasing = false;
    }
  }
  return increasing;
}

bool
LibertyReader::readIndexValues(AstComplexAttrRef idx_attr,
                               float scale,
                               FloatSeq &values)
{
  size_t start = values.size();
  readFloatSeq(idx_attr, 1.0F, values);
  if (values.size() == start) {
    warn(1177, idx_attr, "missing table index values.");
    return false;
  }
  checkAxisIncreasing(idx_attr, values.data() + start, values.size() - start,
                      report_, filename_);
  scaleFloats(values, scale, start);
  return true;
}

TableAxisPtr
LibertyReader::makeTableAxisFromAttr(AstComplexAttrRef index_attr,
                                     const TableAxisPtr &template_axis)
{
  if (!index_attr)
    return template_axis;
  const TableAxisVariable axis_var = template_axis->variable();
  const float scale = tableVariableUnit(axis_var, library_->units())->scale();
  const AstValRange vals = index_attr->values();
  const std::span<const float> raw =
    (vals.size() == 1 && vals[0]->isFloatSeq())
      ? vals[0]->floatSeq()
      : std::span<const float>{};
  if (raw.empty() || raw.size() > 16) {
    axis_values_buf_.clear();
    if (readIndexValues(index_attr, scale, axis_values_buf_))
      return internTableAxis(axis_var, axis_values_buf_);
    return template_axis;
  }

  auto promote = [&](size_t pos) noexcept -> uint8_t {
    const uint8_t slot = axis_mru_order_[pos];
    for (size_t j = pos; j > 0; --j)
      axis_mru_order_[j] = axis_mru_order_[j - 1];
    axis_mru_order_[0] = slot;
    return slot;
  };
  const uint8_t len = static_cast<uint8_t>(raw.size());
  const size_t bytes = raw.size_bytes();
  const uint32_t scale_bits = std::bit_cast<uint32_t>(scale);
  for (size_t pos = 0; pos < kAxisMruSize; ++pos) {
    const AxisMruEntry &e = axis_mru_[axis_mru_order_[pos]];
    if (e.len == len && e.var == axis_var && e.scale_bits == scale_bits
        && std::memcmp(e.raw_vals, raw.data(), bytes) == 0) {
      if (pos > 0)
        promote(pos);
      return e.axis;
    }
  }

  const bool strictly_increasing = checkAxisIncreasing(
    index_attr, raw.data(), raw.size(), report_, filename_);
  axis_values_buf_.assign(raw.begin(), raw.end());
  scaleFloats(axis_values_buf_, scale, 0);
  TableAxisPtr axis = internTableAxis(axis_var, axis_values_buf_);
  // Only cache valid axes so repeated non-increasing axes still warn.
  if (strictly_increasing) {
    AxisMruEntry &e = axis_mru_[promote(kAxisMruSize - 1)];
    e.var = axis_var;
    e.scale_bits = scale_bits;
    e.len = len;
    std::memcpy(e.raw_vals, raw.data(), bytes);
    e.axis = axis;
  }
  return axis;
}

////////////////////////////////////////////////////////////////

void
LibertyReader::makeTimingArcs(LibertyCell *cell,
                              std::string_view from_port_name,
                              LibertyPort *to_port,
                              LibertyPort *related_out_port,
                              bool one_to_one,
                              const TimingArcAttrsPtr &timing_attrs,
                              int timing_line)
{
  auto makeArc = [&](LibertyPort *from, LibertyPort *to) {
    builder_.makeTimingArcs(cell, from, to, related_out_port, timing_attrs);
  };
  PortNameBitIterator from_port_iter(cell, from_port_name, this, timing_line);
  const int from_size = from_port_iter.size();

  if (!to_port->hasMembers()) {
    while (from_port_iter.hasNext()) {
      LibertyPort *from_port = from_port_iter.next();
      if (from_port->direction()->isOutput()) {
        if (from_size == 1)
          warn(1212, timing_line, "timing group from output port.");
        else
          warn(1213, timing_line, "timing group from output port.");
      }
      makeArc(from_port, to_port);
    }
    return;
  }

  // Pair bus bits 1:1 (tail-aligned if sizes differ); a 1-bit source fans out below.
  if (one_to_one && from_size != 1) {
    LibertyPortMemberIterator to_port_iter(to_port);
    if (!to_port_iter.hasNext())
      return;
    const int to_size = to_port->size();
    if (from_size != to_size) {
      warn(1216, timing_line, "timing port {} and related port {} are different sizes.",
           from_port_name, to_port->name());
      for (int skip = from_size - to_size; skip > 0; --skip)
        from_port_iter.next();
      for (int skip = to_size - from_size; skip > 0; --skip)
        to_port_iter.next();
    }
    while (from_port_iter.hasNext() && to_port_iter.hasNext()) {
      LibertyPort *from_bit = from_port_iter.next();
      LibertyPort *to_bit = to_port_iter.next();
      if (from_bit->direction()->isOutput())
        warn(1215, timing_line, "timing group from output port.");
      makeArc(from_bit, to_bit);
    }
    return;
  }

  while (from_port_iter.hasNext()) {
    LibertyPort *from_port = from_port_iter.next();
    if (from_size == 1 && from_port->direction()->isOutput())
      warn(1214, timing_line, "timing group from output port.");
    LibertyPortMemberIterator to_port_iter(to_port);
    while (to_port_iter.hasNext())
      makeArc(from_port, to_port_iter.next());
  }
}

////////////////////////////////////////////////////////////////

LibertyPort *
LibertyReader::makePort(LibertyCell *cell,
                        std::string_view port_name)
{
  if (port_name.find_first_of("[]") == std::string_view::npos)
    return builder_.makePort(cell, port_name);
  std::string sta_name = portLibertyToSta(port_name);
  return builder_.makePort(cell, sta_name);
}

LibertyPort *
LibertyReader::makeBusPort(LibertyCell *cell,
                           std::string_view bus_name,
                           int from_index,
                           int to_index,
                           BusDcl *bus_dcl)
{
  if (bus_name.find_first_of("[]") == std::string_view::npos)
    return builder_.makeBusPort(cell, bus_name, from_index, to_index, bus_dcl);
  std::string sta_name = portLibertyToSta(bus_name);
  return builder_.makeBusPort(cell, sta_name, from_index, to_index, bus_dcl);
}

// Also used by LibExprReader::makeFuncExprPort.
LibertyPort *
libertyReaderFindPort(const LibertyCell *cell,
                      std::string_view port_name)
{
  LibertyPort *port = cell->findLibertyPort(port_name);
  if (!port) {
    const LibertyLibrary *library = cell->libertyLibrary();
    std::string escaped = escapeChars(port_name, library->busBrktLeft(),
                                      library->busBrktRight(), '\0', '\\');
    port = cell->findLibertyPort(escaped);
  }
  return port;
}

LibertyPort *
LibertyReader::findLibertyPortAttr(LibertyCell *cell,
                                   AstSimpleAttrRef attr)
{
  if (!attr)
    return nullptr;
  std::string_view port_name = attr->stringValue();
  LibertyPort *port = cell->findLibertyPort(port_name);
  if (!port)
    warn(1290, attr, "port {} not found.", port_name);
  return port;
}

////////////////////////////////////////////////////////////////

static bool
appendAstValFloats(AstValRef value,
                   float scale,
                   Report *report,
                   std::string_view filename,
                   int line,
                   FloatSeq &out)
{
  const size_t first = out.size();
  if (value->isFloatSeq()) {
    if (const std::span<const float> seq = value->floatSeq(); !seq.empty())
      out.insert(out.end(), seq.begin(), seq.end());
  }
  else if (value->isFloat()) {
    if (const auto [entry, valid] = value->floatValue(); valid)
      out.push_back(entry);
  }
  else if (value->isString()) {
    appendFloatList(value->stringValue(), out, [&](std::string_view tok) {
      report->fileWarn(1310, filename, line, "{} is not a float.", tok);
      return true;
    });
  }
  else
    return false;
  scaleFloats(out, scale, first);
  return true;
}

void
LibertyReader::appendFloatTable(AstComplexAttrRef values_attr,
                                AstGroupRef table_group,
                                size_t rows,
                                size_t cols,
                                float scale,
                                FloatSeq &table)
{
  size_t base = table.size();
  AstValRange values = values_attr->values();
  size_t num_rows = values.size();
  for (AstValRef value : values) {
    size_t row_start = table.size();
    if (!appendAstValFloats(value, 1.0F, report_, filename_,
                            values_attr->line(), table))
      warn(1258, values_attr, "{} is not a list of floats.",
           values_attr->name());
    size_t row_cols = table.size() - row_start;
    if (row_cols != cols) {
      warn(1259, values_attr, "{} row has {} columns but axis has {}.",
           table_group->type(), row_cols, cols);
      table.resize(row_start + cols, 0.0F);
    }
  }
  if (num_rows != rows) {
    if (rows == 0)
      warn(1260, values_attr, "{} missing axis values.", table_group->type());
    else
      warn(1261, values_attr, "{} has {} rows but axis has {}.",
           table_group->type(), num_rows, rows);
    if (num_rows < rows)
      table.resize(base + rows * cols, 0.0F);
  }
  scaleFloats(table, scale, base);
}

void
LibertyReader::readFloatSeq(AstComplexAttrRef attr,
                            float scale,
                            FloatSeq &values)
{
  AstValRange attr_values = attr->values();
  if (attr_values.empty())
    warn(1277, attr, "{} has no values.", attr->name());
  else {
    for (AstValRef value : attr_values)
      appendAstValFloats(value, scale, report_, filename_, attr->line(), values);
  }
}

FuncExpr *
LibertyReader::parseFunc(std::string_view func,
                         std::string_view attr_name,
                         const LibertyCell *cell,
                         int line)
{
  return parseFuncExpr(func, cell, filename_, line, attr_name, report_,
                       library_->funcExprPool());
}

FuncExpr *
LibertyReader::parseWhenCached(std::string_view when,
                               const LibertyCell *cell,
                               int line)
{
  if (when.empty())
    return nullptr;
  if (auto it = when_cache_.find(when); it != when_cache_.end())
    return it->second;
  FuncExpr *expr = parseFunc(when, "when", cell, line);
  if (expr)
    when_cache_.emplace(when, expr);
  return expr;
}

void
LibertyReader::visitVariable(std::string_view var_name,
                             float value,
                             int /*line*/)
{
  var_map_[std::string(var_name)] = value;
}

////////////////////////////////////////////////////////////////

PortNameBitIterator::PortNameBitIterator(LibertyCell *cell,
                                         std::string_view port_name,
                                         LibertyReader *visitor,
                                         int line) :
  cell_(cell),
  visitor_(visitor),
  line_(line)
{
  init(port_name);
}

void
PortNameBitIterator::init(std::string_view port_name)
{
  if (LibertyPort *port = libertyReaderFindPort(cell_, port_name)) {
    if (port->isBus())
      bit_iterator_ = new LibertyPortMemberIterator(port);
    else
      port_ = port;
    size_ = port->size();
    return;
  }
  LibertyLibrary *library = visitor_->library();
  bool is_bus, is_range, subscript_wild;
  std::string bus_name;
  int from, to;
  parseBusName(port_name, library->busBrktLeft(), library->busBrktRight(), '\\',
               is_bus, is_range, bus_name, from, to, subscript_wild);
  if (!is_range) {
    visitor_->warn(1294, line_, "port {} not found.", port_name);
    return;
  }
  size_ = std::abs(from - to) + 1;
  LibertyPort *port = libertyReaderFindPort(cell_, bus_name);
  if (port && !port->isBus()) {
    visitor_->warn(1293, line_, "port range {} of non-bus port {}.",
                   port_name, bus_name);
    return;
  }
  if (port && (!port->busIndexInRange(from) || !port->busIndexInRange(to))) {
    visitor_->warn(1292, line_, "port {} subscript out of range.", port_name);
    return;
  }
  range_from_ = from;
  range_to_ = to;
  range_bit_ = from;
  if (port)
    range_bus_port_ = port;
  else {
    range_bus_name_ = std::move(bus_name);
    findRangeBusNameNext();
  }
}

PortNameBitIterator::~PortNameBitIterator()
{
  delete bit_iterator_;
}

bool
PortNameBitIterator::hasNext()
{
  return port_
    || (bit_iterator_ && bit_iterator_->hasNext())
    || (range_bus_port_
        && ((range_from_ > range_to_)
            ? range_bit_ >= range_to_
            : range_bit_ <= range_to_))
    || (!range_bus_name_.empty() && range_name_next_);
}

LibertyPort *
PortNameBitIterator::next()
{
  if (port_)
    return std::exchange(port_, nullptr);
  if (bit_iterator_)
    return bit_iterator_->next();
  if (range_bus_port_) {
    LibertyPort *next = range_bus_port_->findLibertyBusBit(range_bit_);
    range_bit_ += (range_from_ > range_to_) ? -1 : 1;
    return next;
  }
  if (!range_bus_name_.empty()) {
    LibertyPort *next = range_name_next_;
    findRangeBusNameNext();
    return next;
  }
  return nullptr;
}

void
PortNameBitIterator::findRangeBusNameNext()
{
  const bool descending = range_from_ > range_to_;
  if (descending ? range_bit_ < range_to_ : range_bit_ > range_to_) {
    range_name_next_ = nullptr;
    return;
  }
  const LibertyLibrary *library = visitor_->library();
  const std::string bus_bit_name = range_bus_name_ + library->busBrktLeft()
    + std::to_string(range_bit_) + library->busBrktRight();
  range_name_next_ = libertyReaderFindPort(cell_, bus_bit_name);
  if (!range_name_next_)
    visitor_->warn(1295, line_, "port {} not found.", bus_bit_name);
  else
    range_bit_ += descending ? -1 : 1;
}

} // namespace sta
