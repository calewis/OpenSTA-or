// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Bit-exact characterization and cross-format parity tests for Liberty parsing
// and library loading (.lib, .lib.gz, .blib, .blib.gz, CCS/LVF/power/buses).

#include <gtest/gtest.h>
#include <fcntl.h>
#if defined(__unix__) || defined(__APPLE__)
#  include <sys/stat.h>
#endif
#include <tcl.h>
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include "Delay.hh"
#include "FuncExpr.hh"
#include "InternalPower.hh"
#include "LeakagePower.hh"
#include "Liberty.hh"
#include "LinearModel.hh"
#include "MinMax.hh"
#include "Network.hh"
#include "PortDirection.hh"
#include "PowerClass.hh"
#include "Report.hh"
#include "Sequential.hh"
#include "Sta.hh"
#include "StringUtil.hh"
#include "TableModel.hh"
#include "TimingArc.hh"
#include "TimingRole.hh"
#include "Transition.hh"
#include "Wireload.hh"
#include "liberty/LibertyAst.hh"
#include "liberty/LibertyBinaryWriter.hh"
#include "liberty/LibertyFloatParse.hh"
#include "liberty/LibertyParser.hh"

namespace sta {

// Deterministic 64-bit FNV-1a digest with compile-time type dispatch.
class ParityDigest64
{
public:
  static uint32_t floatBits(float f) noexcept
  {
    return std::isnan(f) ? 0x7fc00000U : std::bit_cast<uint32_t>(f);
  }

  template <typename... Ts>
  void feed(const Ts &...xs) { (feedOne(xs), ...); }

  template <typename Fn>
  void feedOpt(Fn &&query)
  {
    float v = 0.0f;
    bool ex = false;
    query(v, ex);
    feed(ex);
    if (ex)
      feed(v);
  }

  uint64_t value() const { return hash_; }

private:
  void addBytes(const void *data, size_t len)
  {
    const auto *p = static_cast<const uint8_t *>(data);
    for (size_t i = 0; i < len; ++i)
      hash_ = (hash_ ^ p[i]) * 1099511628211ULL;
  }
  void addU64(uint64_t v) { addBytes(&v, sizeof(v)); }
  void addString(std::string_view sv) { addU64(sv.size()); addBytes(sv.data(), sv.size()); }

  template <typename T>
  void feedOne(const T &x)
  {
    if constexpr (std::is_same_v<T, bool>)
      addU64(x ? 1ULL : 0ULL);
    else if constexpr (std::is_same_v<T, float>)
      addU64(floatBits(x));
    else if constexpr (std::is_unsigned_v<T>)
      addU64(x);
    else if constexpr (std::is_integral_v<T> || std::is_enum_v<T>)
      addU64(static_cast<uint64_t>(static_cast<int64_t>(x)));
    else if constexpr (std::is_convertible_v<T, std::string_view>)
      addString(x);
    else if constexpr (std::is_pointer_v<T>)
      addString(x ? std::string_view(x->name()) : std::string_view{});
    else
      static_assert(!sizeof(T *), "Unsupported ParityDigest64::feed type");
  }

  uint64_t hash_{14695981039346656037ULL};
};

class StatementDigestVisitor : public LibertyGroupVisitor
{
public:
  void begin(const LibertyGroup *g, LibertyGroup *) override
  {
    ++depth_;
    ++groups;
    digest_.feed("GB", g->line(), g->type());
    hashValues(g->params());
  }
  void end(const LibertyGroup *g, LibertyGroup *parent) override
  {
    digest_.feed("GE", g->type(), g->defineMap().size());
    for (const auto &[name, def] : g->defineMap())
      digest_.feed(name, def->line(), def->groupType(), def->valueType());
    if (--depth_ == 1 && parent != nullptr)
      parent->clear();
    else if (depth_ == 0)
      delete g;
  }
  void visitAttr(const LibertySimpleAttr *a) override
  {
    ++simple_attrs;
    digest_.feed("SA", a->line(), a->name());
    hashValue(&a->value());
  }
  void visitAttr(const LibertyComplexAttr *a) override
  {
    ++complex_attrs;
    digest_.feed("CA", a->line(), a->name());
    hashValues(a->values());
  }
  void visitVariable(LibertyVariable *v) override
  {
    ++variables;
    digest_.feed("VAR", v->line(), v->variable(), v->value());
  }
  uint64_t digest() const { return digest_.value(); }

  size_t groups{0}, simple_attrs{0}, complex_attrs{0}, variables{0};

private:
  void hashValues(const LibertyAttrValueSeq &vals)
  {
    digest_.feed(vals.size());
    for (const LibertyAttrValue *v : vals)
      hashValue(v);
  }
  void hashValue(const LibertyAttrValue *val)
  {
    if (val->isFloatSeq()) {
      const auto &seq = val->floatSeq();
      digest_.feed("FS", seq.size());
      for (float f : seq)
        digest_.feed(f);
    }
    else if (val->isFloat()) {
      auto [f, valid] = val->floatValue();
      digest_.feed("F", valid, f);
    }
    else
      digest_.feed("S", val->stringValue());
  }

  ParityDigest64 digest_;
  int depth_{0};
};

struct ParityDomCensus
{
  uint64_t digest{0}, ccs_post_v_digest{0};
  size_t cells{0}, arcs{0}, tables{0}, ccs_waveforms{0};
};

class ParityDomDigester
{
public:
  explicit ParityDomDigester(bool include_ccs_post_v) :
    include_ccs_post_v_(include_ccs_post_v)
  {
  }

  ParityDomCensus run(LibertyLibrary *lib)
  {
    hashLibrary(lib);
    census_.digest = digest_.value();
    census_.ccs_post_v_digest = ccs_post_v_digest_.value();
    return census_;
  }

private:
  void recordAxis(const TableAxis *axis)
  {
    if (!axis) { digest_.feed("AX0"); return; }
    const FloatSeq &vals = axis->values();
    digest_.feed("AX", axis->variable(), vals.size());
    for (float v : vals)
      digest_.feed(v);
  }

  void hashFuncExpr(const FuncExpr *e)
  {
    if (!e) { digest_.feed("FE0"); return; }
    digest_.feed("FE", e->op());
    if (e->op() == FuncExpr::Op::port)
      digest_.feed(e->port());
    else if (e->op() == FuncExpr::Op::not_)
      hashFuncExpr(e->left());
    else if (e->op() == FuncExpr::Op::and_ || e->op() == FuncExpr::Op::or_
             || e->op() == FuncExpr::Op::xor_) {
      hashFuncExpr(e->left());
      hashFuncExpr(e->right());
    }
  }

  void hashTable(const Table *tbl)
  {
    if (!tbl) { digest_.feed("T0"); return; }
    ++census_.tables;
    int ord = tbl->order();
    digest_.feed("T", ord);
    for (const TableAxis *ax : {tbl->axis1(), tbl->axis2(), tbl->axis3()})
      recordAxis(ax);
    if (ord == 0)
      digest_.feed(tbl->value(0, 0, 0));
    else if (const FloatSeq *vals = tbl->values()) {
      digest_.feed(vals->size());
      for (float v : *vals)
        digest_.feed(v);
    }
  }

  void hashTableModel(const TableModel *tm)
  {
    if (!tm) { digest_.feed("TM0"); return; }
    digest_.feed("TM", tm->scaleFactorType(), tm->rfIndex(), tm->tblTemplate());
    hashTable(tm->table().get());
  }

  void hashTableModels(const TableModels *tms)
  {
    if (!tms) { digest_.feed("TMS0"); return; }
    digest_.feed("TMS");
    for (const TableModel *tm : {tms->model(), tms->sigma(EarlyLate::early()),
                                 tms->sigma(EarlyLate::late()), tms->stdDev(),
                                 tms->meanShift(), tms->skewness()})
      hashTableModel(tm);
  }

  void hashOutputWaveforms(OutputWaveforms *ow, float vdd)
  {
    if (!ow) { digest_.feed("OW0"); return; }
    ++census_.ccs_waveforms;
    if (include_ccs_post_v_)
      ow->ensureVoltageWaveforms(vdd > 0.0f ? vdd : 1.0f);
    digest_.feed("OW", ow->rf()->index());
    const TableAxis *slew_ax = ow->slewAxis();
    const TableAxis *cap_ax = ow->capAxis();
    recordAxis(slew_ax);
    recordAxis(cap_ax);
    size_t ns = slew_ax ? slew_ax->size() : 0;
    size_t nc = cap_ax ? cap_ax->size() : 0;
    for (size_t i = 0; i < ns; ++i)
      digest_.feed(ow->referenceTime(slew_ax->axisValue(i)));
    if (ns < 2 || nc < 2)
      return;
    auto sample = [](const TableAxis *ax) {
      const FloatSeq &v = ax->values();
      return std::array<float, 3>{v.front(), 0.5f * (v.front() + v.back()), v.back()};
    };
    bool post_v = include_ccs_post_v_ && vdd > 0.0f;
    if (post_v)
      ccs_post_v_digest_.feed("OWV", ow->finalResistance());
    float v20 = 0.2f * vdd, v50 = 0.5f * vdd, v80 = 0.8f * vdd;
    for (float s : sample(slew_ax)) {
      for (float c : sample(cap_ax)) {
        float tb = ow->beginTime(s, c), te = ow->endTime(s, c);
        digest_.feed(tb, te);
        if (post_v) {
          float tm = 0.5f * (tb + te), t50 = ow->voltageTime(s, c, v50);
          ccs_post_v_digest_.feed(
            ow->timeCurrent(s, c, tb), ow->timeCurrent(s, c, tm),
            ow->timeCurrent(s, c, te), ow->voltageTime(s, c, v20), t50,
            ow->voltageTime(s, c, v80), ow->timeVoltage(s, c, t50),
            ow->voltageCurrent(s, c, v50));
          auto lin = ow->voltageCurrentLinear(s, c, v50, v20, v80);
          ccs_post_v_digest_.feed(lin.linear);
          if (lin.linear)
            ccs_post_v_digest_.feed(lin.current, lin.current_lo, lin.current_hi);
        }
      }
    }
  }

  void hashPort(const LibertyPort *p)
  {
    digest_.feed("P", p->name(), p->direction()->index(), p->isBus(),
                 p->isBundle(), p->fromIndex(), p->toIndex(),
                 p->pwrGndType(), p->voltageName(), p->scanSignalType(),
                 p->receiverModel() != nullptr);
    for (const RiseFall *rf : RiseFall::range()) {
      for (const MinMax *mm : MinMax::range())
        digest_.feedOpt([&](float &v, bool &e) { p->capacitance(rf, mm, v, e); });
      digest_.feedOpt([&](float &v, bool &e) { p->minPulseWidth(rf, v, e); });
    }
    for (const MinMax *mm : MinMax::range()) {
      digest_.feedOpt([&](float &v, bool &e) { p->slewLimit(mm, v, e); });
      digest_.feedOpt([&](float &v, bool &e) { p->capacitanceLimit(mm, v, e); });
      digest_.feedOpt([&](float &v, bool &e) { p->fanoutLimit(mm, v, e); });
    }
    digest_.feedOpt([&](float &v, bool &e) { p->fanoutLoad(v, e); });
    digest_.feedOpt([&](float &v, bool &e) { p->minPeriod(v, e); });
    digest_.feed(
      p->isClock(), p->isRegClk(), p->isRegOutput(), p->isCheckClk(),
      p->isClockGateClock(), p->isClockGateEnable(), p->isClockGateTest(),
      p->isClockGateOut(), p->isPllFeedback(), p->isolationCellData(),
      p->isolationCellEnable(), p->levelShifterData(), p->isSwitch(), p->isPad(),
      p->pulseClkTrigger() ? p->pulseClkTrigger()->index() : -1,
      p->pulseClkSense() ? p->pulseClkSense()->index() : -1,
      p->relatedGroundPort(), p->relatedPowerPort());
    hashFuncExpr(p->function());
    hashFuncExpr(p->tristateEnable());
    if (p->hasMembers()) {
      for (LibertyPortMemberIterator it(p); it.hasNext();)
        hashPort(it.next());
    }
  }

  void hashTimingModel(const TimingModel *m, float vdd)
  {
    if (const auto *gm = dynamic_cast<const GateTableModel *>(m)) {
      digest_.feed("GTM", gm->receiverModel() != nullptr);
      hashTableModels(gm->delayModels());
      hashTableModels(gm->slewModels());
      hashOutputWaveforms(gm->outputWaveforms(), vdd);
    }
    else if (const auto *cm = dynamic_cast<const CheckTableModel *>(m)) {
      digest_.feed("CTM");
      hashTableModels(cm->checkModels());
    }
    else if (const auto *gl = dynamic_cast<const GateLinearModel *>(m)) {
      float d = 0.0f, s = 0.0f;
      gl->gateDelay(nullptr, 0.0f, 1e-12f, d, s);
      digest_.feed("GLM", d, s);
    }
    else if (const auto *cl = dynamic_cast<const CheckLinearModel *>(m)) {
      digest_.feed("CLM", delayAsFloat(cl->checkDelay(
        nullptr, 0.0f, 0.0f, 0.0f, MinMax::max(), PocvMode::scalar)));
    }
    else
      digest_.feed("M0");
  }

  void hashTimingArcSet(const TimingArcSet *as, float vdd)
  {
    digest_.feed("AS", as->from(), as->to(), as->relatedOut(),
                 as->role()->to_string(), as->timingType(), as->isCondDefault());
    hashFuncExpr(as->cond());
    digest_.feed(as->sdfCond(), as->sdfCondStart(), as->sdfCondEnd(),
                 as->modeName(), as->modeValue(), as->ocvArcDepth(),
                 as->arcs().size());
    for (const TimingArc *arc : as->arcs()) {
      ++census_.arcs;
      digest_.feed("A", arc->fromEdge()->index(), arc->toEdge()->index());
      hashTimingModel(arc->model(), vdd);
      if (const auto *rgm = dynamic_cast<const GateTableModel *>(arc->retainModel())) {
        digest_.feed("RGTM");
        hashTableModels(rgm->delayModels());
        hashTableModels(rgm->slewModels());
      }
    }
  }

  void hashCell(LibertyCell *cell, float vdd)
  {
    ++census_.cells;
    digest_.feed("C", cell->name(), cell->area(), cell->footprint(),
                 cell->userFunctionClass(), cell->dontUse(), cell->isMacro(),
                 cell->isMemory(), cell->isPad(), cell->isClockCell(),
                 cell->isLevelShifter(), cell->levelShifterType(),
                 cell->isIsolationCell(), cell->alwaysOn(),
                 cell->switchCellType(), cell->interfaceTiming(),
                 cell->isClockGateLatchPosedge(), cell->isClockGateLatchNegedge(),
                 cell->isClockGateOther(), cell->isSequential(),
                 cell->isBuffer(), cell->isInverter(), cell->ocvArcDepth());
    if (cell->isBuffer() || cell->isInverter()) {
      LibertyPort *in_p = nullptr, *out_p = nullptr;
      cell->bufferPorts(in_p, out_p);
      digest_.feed(in_p, out_p);
    }
    digest_.feedOpt([&](float &v, bool &e) { cell->leakagePower(v, e); });
    for (LibertyCellPortIterator it(cell); it.hasNext();)
      hashPort(it.next());
    digest_.feed(cell->sequentials().size());
    for (const Sequential &s : cell->sequentials()) {
      digest_.feed(s.isRegister());
      hashFuncExpr(s.clock());
      hashFuncExpr(s.data());
      hashFuncExpr(s.clear());
      hashFuncExpr(s.preset());
      digest_.feed(s.clearPresetOutput(), s.clearPresetOutputInv(),
                   s.output(), s.outputInv());
    }
    digest_.feed(cell->timingArcSets().size());
    for (const TimingArcSet *as : cell->timingArcSets())
      hashTimingArcSet(as, vdd);
    digest_.feed(cell->internalPowers().size());
    for (const InternalPower &ip : cell->internalPowers()) {
      digest_.feed("IP", ip.port(), ip.relatedPort(), ip.relatedPgPin());
      hashFuncExpr(ip.when());
      for (const RiseFall *rf : RiseFall::range())
        hashTableModel(ip.model(rf).model());
    }
    for (LibertyCellPortBitIterator it(cell); it.hasNext();) {
      const auto &pp = cell->internalPowers(it.next());
      digest_.feed(pp.size());
      for (const InternalPower *p : pp)
        digest_.feed(p->relatedPort());
    }
    digest_.feed(cell->leakagePowers().size());
    for (const LeakagePower &lp : cell->leakagePowers()) {
      digest_.feed("LP", lp.relatedPgPort());
      hashFuncExpr(lp.when());
      digest_.feed(lp.power());
    }
    if (cell->testCell()) {
      digest_.feed("TC");
      hashCell(cell->testCell(), vdd);
    }
  }

  void hashLibrary(LibertyLibrary *lib)
  {
    digest_.feed("LIB", lib->name(), lib->delayModelType(),
                 lib->nominalProcess(), lib->nominalVoltage(),
                 lib->nominalTemperature(), lib->defaultInputPinCap(),
                 lib->defaultOutputPinCap(), lib->defaultBidirectPinCap(),
                 lib->slewDerateFromLibrary());
    for (const RiseFall *rf : RiseFall::range())
      digest_.feed(lib->inputThreshold(rf), lib->outputThreshold(rf),
                   lib->slewLowerThreshold(rf), lib->slewUpperThreshold(rf));
    TableTemplateSeq tmpls = lib->tableTemplates();
    digest_.feed(tmpls.size());
    for (const TableTemplate *t : tmpls) {
      digest_.feed(t->name(), t->type());
      recordAxis(t->axis1());
      recordAxis(t->axis2());
      recordAxis(t->axis3());
    }
    BusDclSeq buses = lib->busDcls();
    digest_.feed(buses.size());
    for (const BusDcl *b : buses)
      digest_.feed(b->name(), b->from(), b->to());
    float supply = 0.0f;
    bool exists = false;
    lib->supplyVoltage("VDD", supply, exists);
    float vdd = (exists && supply > 0.0f) ? supply : lib->nominalVoltage();
    for (LibertyCellIterator it(lib); it.hasNext();)
      hashCell(it.next(), vdd);
  }

  bool include_ccs_post_v_;
  ParityDigest64 digest_;
  ParityDigest64 ccs_post_v_digest_;
  ParityDomCensus census_;
};

static std::string
readFileBytes(const std::string &path)
{
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

static std::string
gzipCompressBytes(std::string_view input, int level = Z_DEFAULT_COMPRESSION)
{
  std::string out;
  z_stream zs{};
  if (deflateInit2(&zs, level, Z_DEFLATED, 16 + MAX_WBITS, 8,
                   Z_DEFAULT_STRATEGY) == Z_OK) {
    out.assign(deflateBound(&zs, static_cast<uLong>(input.size())) + 64, '\0');
    zs.next_in = reinterpret_cast<Bytef *>(const_cast<char *>(input.data()));
    zs.avail_in = static_cast<uInt>(input.size());
    zs.next_out = reinterpret_cast<Bytef *>(out.data());
    zs.avail_out = static_cast<uInt>(out.size());
    int ret = deflate(&zs, Z_FINISH);
    size_t written = out.size() - zs.avail_out;
    deflateEnd(&zs);
    if (ret == Z_STREAM_END)
      out.resize(written);
    else
      out.clear();
  }
  return out;
}

class ParityTempFile
{
public:
  explicit ParityTempFile(std::string_view suffix)
  {
    static std::atomic<int> counter{0};
    const char *dir = std::getenv("TMPDIR");
    path_ = std::string((dir && dir[0]) ? dir : "/tmp") + "/sta_liberty_parity_"
      + std::to_string(getpid()) + "_" + std::to_string(++counter)
      + std::string(suffix);
  }
  ParityTempFile(const ParityTempFile &) = delete;
  ParityTempFile &operator=(const ParityTempFile &) = delete;
  ParityTempFile(ParityTempFile &&o) noexcept : path_(std::move(o.path_)) { o.path_.clear(); }
  ~ParityTempFile() { if (!path_.empty()) std::remove(path_.c_str()); }
  const std::string &path() const { return path_; }
  const char *c_str() const { return path_.c_str(); }

private:
  std::string path_;
};

static ParityTempFile
writeTempFile(std::string_view content, std::string_view suffix = ".lib")
{
  ParityTempFile f(suffix);
  std::ofstream out(f.path(), std::ios::binary);
  EXPECT_TRUE(out.is_open()) << f.path();
  out.write(content.data(), static_cast<std::streamsize>(content.size()));
  EXPECT_TRUE(out.good()) << f.path();
  return f;
}

static ParityTempFile
writeTempGzip(std::string_view content, std::string_view suffix = ".lib.gz")
{
  std::string gz = gzipCompressBytes(content);
  EXPECT_FALSE(gz.empty());
  return writeTempFile(gz, suffix);
}

class ParityAttrCaptureVisitor : public LibertyGroupVisitor
{
public:
  void begin(const LibertyGroup *g, LibertyGroup *) override
  {
    if (g->type() == "cell" && g->hasFirstParam())
      cell_lines[g->firstParam()] = g->line();
  }
  void end(const LibertyGroup *g, LibertyGroup *p) override { if (!p) delete g; }
  void visitAttr(const LibertySimpleAttr *a) override
  {
    simple_attrs[a->name()].push_back(a->stringValue());
  }
  void visitAttr(const LibertyComplexAttr *a) override
  {
    auto &dst = complex_attrs[a->name()].emplace_back();
    dst.reserve(a->values().size());
    for (const LibertyAttrValue *v : a->values())
      dst.push_back(v->stringValue());
  }
  void visitVariable(LibertyVariable *) override {}

  std::map<std::string, int> cell_lines;
  std::map<std::string, std::vector<std::string>> simple_attrs;
  std::map<std::string, std::vector<std::vector<std::string>>> complex_attrs;
};

static constexpr size_t kChunkBoundary = 262144;
static constexpr std::string_view kPgPins =
  "    pg_pin(VDD) { pg_type : primary_power ; voltage_name : VDD ; }\n"
  "    pg_pin(VSS) { pg_type : primary_ground ; voltage_name : VSS ; }\n";

static std::string
parityLibHeader(std::string_view name, bool full_units = false)
{
  std::string out = "library(" + std::string(name)
    + ") {\n  delay_model : table_lookup ; time_unit : \"1ns\" ;\n"
      "  voltage_unit : \"1V\" ; current_unit : \"1mA\" ; "
      "capacitive_load_unit(1, pf) ;\n";
  if (full_units) {
    out += "  pulling_resistance_unit : \"1kohm\" ; leakage_power_unit : \"1nW\" ;\n"
           "  nom_process : 1.0 ; nom_temperature : 25.0 ; nom_voltage : 1.0 ;\n"
           "  voltage_map(VDD, 1.0) ; voltage_map(VSS, 0.0) ;\n"
           "  slew_lower_threshold_pct_rise : 20 ; slew_upper_threshold_pct_rise : 80 ;\n"
           "  slew_lower_threshold_pct_fall : 20 ; slew_upper_threshold_pct_fall : 80 ;\n"
           "  input_threshold_pct_rise : 50 ; input_threshold_pct_fall : 50 ;\n"
           "  output_threshold_pct_rise : 50 ; output_threshold_pct_fall : 50 ;\n";
  }
  return out;
}

static std::string
parityWrapLib(std::string_view name, std::string_view body, bool full_units = false)
{
  return parityLibHeader(name, full_units) + std::string(body) + "\n}\n";
}

static std::string
parityMinCell(std::string_view name, std::string_view extra = "")
{
  return "  cell(" + std::string(name)
    + ") { area : 1.0 ; pin(A) { direction : input ; } " + std::string(extra) + "}\n";
}

static std::string
padToOffset(std::string_view prefix, size_t offset,
            std::string_view mid, std::string_view tail, char fill = 'x')
{
  EXPECT_LT(prefix.size() + mid.size(), offset);
  std::string out;
  out.reserve(offset + tail.size());
  return out.append(prefix)
            .append(offset - prefix.size() - mid.size(), fill)
            .append(mid)
            .append(tail);
}

static std::string
comprehensiveLib(std::string_view lib_name = "parity_comprehensive")
{
  std::string body = R"LIB(
  default_fanout_load : 1.0 ; default_max_transition : 1.5 ;
  my_wl_var = 0.05 ; define(custom_meta, cell, string) ;
  operating_conditions(typ) { process : 1.0 ; temperature : 25.0 ; voltage : 1.0 ; tree_type : balanced_tree ; }
  default_operating_conditions : typ ;
  wire_load("wl_small") { resistance : 0.001 ; capacitance : 0.002 ; slope : 0.1 ; fanout_length(1, my_wl_var) ; fanout_length(2, 0.12) ; }
  type(bus4) { base_type : array ; data_type : bit ; bit_width : 4 ; bit_from : 3 ; bit_to : 0 ; downto : true ; }
  lu_table_template(delay_2x2) { variable_1 : input_net_transition ; variable_2 : total_output_net_capacitance ; index_1("0.01, 0.10") ; index_2("0.001, 0.010") ; }
  lu_table_template(check_2x2) { variable_1 : constrained_pin_transition ; variable_2 : related_pin_transition ; index_1("0.01, 0.10") ; index_2("0.01, 0.10") ; }
  power_lut_template(pwr_2x2) { variable_1 : input_transition_time ; variable_2 : total_output_net_capacitance ; index_1("0.01, 0.10") ; index_2("0.001, 0.010") ; }
  output_current_template(ccs_vec) { variable_1 : input_net_transition ; variable_2 : total_output_net_capacitance ; variable_3 : time ; }
  cell(TIE1) { area : 1.0 ; cell_footprint : "tie1" ;
)LIB" + std::string(kPgPins) + R"LIB(    pin(Y) { direction : output ; function : 1 ; related_power_pin : VDD ; related_ground_pin : VSS ; } }
  cell(INV_CCS) { area : 2.5 ; cell_footprint : "inv" ; cell_leakage_power : 1.25 ;
)LIB" + std::string(kPgPins) + R"LIB(    leakage_power() { when : "!A" ; related_pg_pin : VDD ; value : 1.1 ; }
    leakage_power() { when : "A" ; related_pg_pin : VDD ; value : 1.4 ; }
    pin(A) { direction : input ; capacitance : 0.002 ; rise_capacitance : 0.0021 ; fall_capacitance : 0.0019 ; max_transition : 0.5 ;
      ccsn_first_stage() { is_needed : true ; stage_type : both ; miller_cap_rise : 0.0005 ;
        output_voltage_rise() { vector(ccs_vec) { index_1("0.01") ; index_2("0.001") ; index_3("0.0, 0.1") ; values("0.0, 1.0") ; } } }
      ecsm_capacitance() { values("0.002, 0.0021") ; } }
    pin(Y) { direction : output ; function : "!A" ; max_capacitance : 0.05 ; related_power_pin : VDD ; related_ground_pin : VSS ;
      timing() { related_pin : "A" ; timing_sense : negative_unate ;
        cell_rise(delay_2x2) { index_1("0.01, 0.10") ; index_2("0.001, 0.010") ;
          values("0.020, 0.050", \
                 "0.040, 0.085") ; }
        ocv_sigma_cell_rise(delay_2x2) { sigma_type : early_and_late ; values("0.001, 0.002", "0.002, 0.004") ; }
        ocv_std_dev_cell_rise(delay_2x2) { values("0.0015, 0.0025", "0.0025, 0.0045") ; }
        ocv_mean_shift_cell_rise(delay_2x2) { values("0.0005, 0.0006", "0.0007, 0.0008") ; }
        ocv_skewness_cell_rise(delay_2x2) { values("0.10, 0.12", "0.14, 0.16") ; }
        rise_transition(delay_2x2) { index_1("0.01, 0.10") ; index_2("0.001, 0.010") ; values("0.015, 0.045", "0.030, 0.075") ; }
        receiver_capacitance1_rise(delay_2x2) { values("0.0018, 0.0019", "0.0020, 0.0021") ; }
        receiver_capacitance2_rise(delay_2x2) { values("0.0021, 0.0022", "0.0023, 0.0024") ; }
        output_current_rise() {
          vector(ccs_vec) { reference_time : 0.005 ; index_1("0.01") ; index_2("0.001") ; index_3("0.006, 0.015, 0.025, 0.040, 0.060") ; values("0.000, 0.030, 0.060, 0.020, 0.000") ; }
          vector(ccs_vec) { reference_time : 0.005 ; index_1("0.01") ; index_2("0.010") ; index_3("0.006, 0.025, 0.055, 0.090, 0.140") ; values("0.000, 0.110, 0.160, 0.060, 0.000") ; }
          vector(ccs_vec) { reference_time : 0.050 ; index_1("0.10") ; index_2("0.001") ; index_3("0.051, 0.065, 0.080, 0.100, 0.130") ; values("0.000, 0.025, 0.050, 0.018, 0.000") ; }
          vector(ccs_vec) { reference_time : 0.050 ; index_1("0.10") ; index_2("0.010") ; index_3("0.051, 0.080, 0.120, 0.170, 0.230") ; values("0.000, 0.095, 0.140, 0.055, 0.000") ; } }
        cell_fall(delay_2x2) { values("0.018, 0.046", "0.036, 0.078") ; }
        fall_transition(delay_2x2) { values("0.014, 0.042", "0.028, 0.070") ; }
        output_current_fall() {
          vector(ccs_vec) { reference_time : 0.005 ; index_1("0.01") ; index_2("0.001") ; index_3("0.006, 0.014, 0.024, 0.038, 0.056") ; values("0.000, -0.032, -0.064, -0.022, 0.000") ; }
          vector(ccs_vec) { reference_time : 0.005 ; index_1("0.01") ; index_2("0.010") ; index_3("0.006, 0.024, 0.052, 0.086, 0.132") ; values("0.000, -0.115, -0.170, -0.062, 0.000") ; }
          vector(ccs_vec) { reference_time : 0.050 ; index_1("0.10") ; index_2("0.001") ; index_3("0.051, 0.064, 0.078, 0.096, 0.124") ; values("0.000, -0.028, -0.054, -0.019, 0.000") ; }
          vector(ccs_vec) { reference_time : 0.050 ; index_1("0.10") ; index_2("0.010") ; index_3("0.051, 0.078, 0.115, 0.162, 0.220") ; values("0.000, -0.100, -0.150, -0.058, 0.000") ; } } }
      internal_power() { related_pin : "A" ; related_pg_pin : VDD ;
        rise_power(pwr_2x2) { values("0.001, 0.002", "0.003, 0.004") ; }
        fall_power(pwr_2x2) { values("0.0012, 0.0022", "0.0032, 0.0042") ; } } } }
  cell(DFF_BUS) { area : 8.0 ;
)LIB" + std::string(kPgPins) + R"LIB(    ff_bank(IQ, IQN, 4) { clocked_on : "CLK" ; next_state : "D" ; }
    pin(CLK) { direction : input ; clock : true ; capacitance : 0.004 ; min_pulse_width_high : 0.05 ; min_pulse_width_low : 0.06 ; }
    bus(D) { bus_type : bus4 ; direction : input ; capacitance : 0.0015 ;
      timing() { related_pin : "CLK" ; timing_type : setup_rising ;
        rise_constraint(check_2x2) { values("0.02, 0.03", "0.04, 0.05") ; }
        fall_constraint(check_2x2) { values("0.021, 0.031", "0.041, 0.051") ; } }
      internal_power() { related_pin : "CLK" ; related_pg_pin : VDD ; when : "CLK" ;
        rise_power(pwr_2x2) { values("0.0005, 0.0006", "0.0007, 0.0008") ; }
        fall_power(pwr_2x2) { values("0.0004, 0.0005", "0.0006, 0.0007") ; } } }
    bus(Q) { bus_type : bus4 ; direction : output ; function : "IQ" ;
      timing() { related_pin : "CLK" ; timing_type : rising_edge ;
        cell_rise(delay_2x2) { values("0.05, 0.08", "0.07, 0.11") ; }
        rise_transition(delay_2x2) { values("0.02, 0.04", "0.03, 0.06") ; }
        cell_fall(delay_2x2) { values("0.048, 0.076", "0.068, 0.106") ; }
        fall_transition(delay_2x2) { values("0.019, 0.039", "0.029, 0.059") ; } } } }
)LIB";
  return parityWrapLib(lib_name, body, true);
}

struct ParityReadOutcome
{
  LibertyLibrary *lib{nullptr};
  ParityDomCensus dom;
  std::string warnings;
  bool hasWarning(std::string_view sub) const { return warnings.find(sub) != std::string::npos; }
};

enum ParityFormatFlags : unsigned {
  kFmtGzip = 1u << 0,
  kFmtBlib = 1u << 1,
  kFmtBlibGzip = 1u << 2,
  kFmtPostV = 1u << 3,
  kFmtWarns = 1u << 4,
  kFmtAll = kFmtGzip | kFmtBlib | kFmtBlibGzip,
};

class LibertyParityTest : public ::testing::Test
{
protected:
  void SetUp() override
  {
    interp_ = Tcl_CreateInterp();
    initSta();
    sta_ = new Sta;
    Sta::setSta(sta_);
    sta_->makeComponents();
    sta_->setTclInterp(interp_);
  }

  void TearDown() override
  {
    deleteAllMemory();
    sta_ = nullptr;
    if (interp_) {
      Tcl_DeleteInterp(interp_);
      interp_ = nullptr;
    }
  }

  LibertyLibrary *loadLib(const std::string &path)
  {
    sta_->clear();
    sta_->network()->clear();
    return sta_->readLiberty(path, false);
  }

  StatementDigestVisitor scanStatements(std::string_view filename)
  {
    StatementDigestVisitor vis;
    parseLibertyFile(filename, &vis, sta_->report());
    return vis;
  }

  ParityReadOutcome evalLib(const std::string &path, bool post_v = false)
  {
    sta_->report()->redirectStringBegin();
    LibertyLibrary *lib = loadLib(path);
    const char *w = sta_->report()->redirectStringEnd();
    std::string warns = w ? w : "";
    constexpr std::string_view kTag = "<LIB>";
    for (size_t pos = 0; (pos = warns.find(path, pos)) != std::string::npos;) {
      warns.replace(pos, path.size(), kTag);
      pos += kTag.size();
    }
    ParityDomCensus dom = lib ? ParityDomDigester(post_v).run(lib) : ParityDomCensus{};
    return {lib, dom, std::move(warns)};
  }

  ParityTempFile writeTempBlib(const std::string &lib_path,
                               std::string_view suffix = ".blib")
  {
    ParityTempFile f(suffix);
    writeLibertyBinary(lib_path.c_str(), f.c_str(), sta_->report());
    return f;
  }

  template <typename CheckFn>
  void checkAllFormats(std::string_view lib_text, std::string_view tag,
                       unsigned flags, CheckFn &&check_outcome)
  {
    const bool post_v = (flags & kFmtPostV) != 0;
    const bool check_warns = (flags & kFmtWarns) != 0;
    std::string pfx = "_" + std::string(tag);
    ParityTempFile lib_f = writeTempFile(lib_text, pfx + ".lib");
    ParityReadOutcome ref = evalLib(lib_f.path(), post_v);
    { SCOPED_TRACE(lib_f.path()); check_outcome(ref); }
    auto verify = [&](const std::string &path) {
      SCOPED_TRACE(path);
      ParityReadOutcome cur = evalLib(path, post_v);
      check_outcome(cur);
      EXPECT_EQ(cur.dom.digest, ref.dom.digest);
      if (post_v) {
        EXPECT_EQ(cur.dom.ccs_post_v_digest, ref.dom.ccs_post_v_digest);
      }
      if (check_warns) {
        EXPECT_EQ(cur.warnings, ref.warnings);
      }
    };
    if (flags & kFmtGzip)
      verify(writeTempGzip(lib_text, pfx + ".lib.gz").path());
    if (flags & (kFmtBlib | kFmtBlibGzip)) {
      ParityTempFile blib_f = writeTempBlib(lib_f.path(), pfx + ".blib");
      if (flags & kFmtBlib)
        verify(blib_f.path());
      if (flags & kFmtBlibGzip)
        verify(writeTempGzip(readFileBytes(blib_f.path()), pfx + ".blib.gz").path());
    }
  }

  Sta *sta_{nullptr};
  Tcl_Interp *interp_{nullptr};
};

TEST_F(LibertyParityTest, SyntheticTextGzipBlibParity)
{
  const std::string text = comprehensiveLib();
  checkAllFormats(text, "comp", kFmtAll | kFmtPostV,
                  [](const ParityReadOutcome &r) {
    ASSERT_NE(r.lib, nullptr);
    EXPECT_EQ(r.dom.cells, 3u);
    EXPECT_GT(r.dom.ccs_waveforms, 0u);
  });
  ParityTempFile lib_f = writeTempFile(text, "_stmt.lib");
  ParityTempFile gz_f = writeTempGzip(text, "_stmt.lib.gz");
  ParityTempFile blib_f = writeTempBlib(lib_f.path(), "_stmt.blib");
  StatementDigestVisitor s_lib = scanStatements(lib_f.path());
  StatementDigestVisitor s_gz = scanStatements(gz_f.path());
  StatementDigestVisitor s_blib = scanStatements(blib_f.path());
  EXPECT_GT(s_lib.groups, 20u);
  EXPECT_EQ(s_lib.digest(), s_gz.digest());
  EXPECT_EQ(s_lib.groups, s_blib.groups);
  EXPECT_EQ(s_lib.simple_attrs, s_blib.simple_attrs);
  EXPECT_EQ(s_lib.complex_attrs, s_blib.complex_attrs);
  EXPECT_EQ(s_lib.variables, s_blib.variables);
}

TEST_F(LibertyParityTest, RepoAsap7SmallTextAndBlibParity)
{
  const std::string lib_path = "test/asap7_small.lib.gz";
  ParityReadOutcome ref = evalLib(lib_path, true);
  ASSERT_NE(ref.lib, nullptr);
  EXPECT_GE(ref.dom.cells, 4u);
  EXPECT_GT(ref.dom.tables, 0u);
  ParityReadOutcome cur = evalLib(writeTempBlib(lib_path, "_asap7.blib").path(), true);
  ASSERT_NE(cur.lib, nullptr);
  EXPECT_EQ(cur.dom.digest, ref.dom.digest);
  EXPECT_EQ(cur.dom.ccs_post_v_digest, ref.dom.ccs_post_v_digest);
  EXPECT_EQ(cur.dom.cells, ref.dom.cells);
  EXPECT_EQ(cur.dom.arcs, ref.dom.arcs);
  EXPECT_EQ(cur.dom.tables, ref.dom.tables);
}

TEST_F(LibertyParityTest, EdgeCaseParserSemantics)
{
  ParityTempFile inc_f = writeTempFile("\n" + parityMinCell("INC_CELL"), "_inc.lib");
  ParityTempFile main_f = writeTempFile(
    parityWrapLib("edge_cases",
                  "  comment : \"keep\\.dot and \\\njoin_line\" ;\n"
                  "  cell(POS_AREA) { area : +1.0 ; pin(A) { direction : input ; } }\n"
                  "  include_file(" + inc_f.path() + ") ;\n"
                  + parityMinCell("AFTER_INC")),
    "_main.lib");

  LibertyLibrary *lib = loadLib(main_f.path());
  ASSERT_NE(lib, nullptr);
  LibertyCell *pos = lib->findLibertyCell("POS_AREA");
  ASSERT_NE(pos, nullptr);
  EXPECT_FLOAT_EQ(pos->area(), 1.0f);
  EXPECT_NE(lib->findLibertyCell("INC_CELL"), nullptr);
  EXPECT_NE(lib->findLibertyCell("AFTER_INC"), nullptr);

  ParityAttrCaptureVisitor cv;
  parseLibertyFile(main_f.path(), &cv, sta_->report());
  EXPECT_EQ(cv.simple_attrs["comment"],
            (std::vector<std::string>{"keep\\.dot and join_line"}));
  EXPECT_EQ(cv.simple_attrs["area"], (std::vector<std::string>{"1", "1", "1"}));
  EXPECT_LT(cv.cell_lines["POS_AREA"], cv.cell_lines["INC_CELL"]);
  EXPECT_LT(cv.cell_lines["INC_CELL"], cv.cell_lines["AFTER_INC"]);

  ParityTempFile bad_pm = writeTempFile(
    parityWrapLib("bad_pm", "  cell(C) { area : +-1.0 ; pin(A) { direction : input ; } }\n"),
    "_bad_pm.lib");
  EXPECT_THROW(loadLib(bad_pm.path()), Exception);
}

TEST_F(LibertyParityTest, CcsCeffAndPrimaDelayParity)
{
  ParityTempFile lib_file = writeTempFile(comprehensiveLib(), "_dcalc.lib");
  ParityTempFile blib_file = writeTempBlib(lib_file.path(), "_dcalc.blib");
  ParityTempFile verilog_file = writeTempFile(
    "module top(in1, out1); input in1; output out1; wire n1;\n"
    "  INV_CCS u1(.A(in1), .Y(n1)); INV_CCS u2(.A(n1), .Y(out1));\n"
    "endmodule\n",
    "_dcalc.v");

  struct Metrics
  {
    float rise_arrival{0.0f}, fall_arrival{0.0f};
    float internal_power{0.0f}, leakage_power{0.0f};
  };

  auto runCalc = [&](const std::string &lib_path, const char *calc,
                     Metrics &out) {
    SCOPED_TRACE(lib_path);
    TearDown();
    SetUp();
    ASSERT_NE(sta_->readLiberty(lib_path, false), nullptr);
    ASSERT_TRUE(sta_->readVerilog(verilog_file.path()));
    ASSERT_TRUE(sta_->linkDesign("top", true));
    sta_->setArcDelayCalc(calc);
    Network *net = sta_->network();
    Pin *in_pin = net->findPin("in1");
    Pin *out_pin = net->findPin("out1");
    ASSERT_NE(in_pin, nullptr);
    ASSERT_NE(out_pin, nullptr);
    sta_->setInputSlew(net->port(in_pin), RiseFallBoth::riseFall(),
                       MinMaxAll::all(), 0.02e-9f, sta_->cmdSdc());
    sta_->updateTiming(true);
    PowerResult total, seq, comb, clk, macro, pad;
    sta_->power(sta_->cmdScene(), total, seq, comb, clk, macro, pad);
    out = {
      delayAsFloat(sta_->arrival(out_pin, RiseFallBoth::rise(), MinMax::max())),
      delayAsFloat(sta_->arrival(out_pin, RiseFallBoth::fall(), MinMax::max())),
      total.internal(),
      total.leakage()};
  };

  constexpr auto float_bits = &ParityDigest64::floatBits;
  for (const char *calc : {"ccs_ceff", "prima"}) {
    SCOPED_TRACE(calc);
    Metrics lib, blib;
    ASSERT_NO_FATAL_FAILURE(runCalc(lib_file.path(), calc, lib));
    ASSERT_NO_FATAL_FAILURE(runCalc(blib_file.path(), calc, blib));
    EXPECT_GT(lib.rise_arrival, 0.0f);
    EXPECT_GT(lib.fall_arrival, 0.0f);
    EXPECT_GT(lib.leakage_power, 0.0f);
    EXPECT_EQ(float_bits(lib.rise_arrival), float_bits(blib.rise_arrival));
    EXPECT_EQ(float_bits(lib.fall_arrival), float_bits(blib.fall_arrival));
    EXPECT_EQ(float_bits(lib.internal_power), float_bits(blib.internal_power));
    EXPECT_EQ(float_bits(lib.leakage_power), float_bits(blib.leakage_power));
  }
}

TEST_F(LibertyParityTest, InternalPowerAndCrossCellGuard)
{
  ParityTempFile f = writeTempFile(parityWrapLib("reg_ipwr", R"LIB(
  lu_table_template(t1x1) { variable_1 : input_net_transition ; variable_2 : total_output_net_capacitance ; index_1("0.01") ; index_2("0.01") ; }
  type(bus4) { base_type : array ; data_type : bit ; bit_width : 4 ; bit_from : 3 ; bit_to : 0 ; }
  power_lut_template(pwr_1d) { variable_1 : input_transition_time ; index_1("0.01") ; }
  cell(BUS_CELL) {
    bus(D) { bus_type : bus4 ; direction : input ; capacitance : 0.01 ; }
    pin(Y) { direction : output ;
      timing() { related_pin : "D[0]" ; related_output_pin : NO_SUCH_OUT ;
        cell_rise(t1x1) { values("0.1") ; } rise_transition(t1x1) { values("0.05") ; } }
      internal_power() { related_pin : "D" ; related_pg_pin : NO_SUCH_PG ; rise_power(pwr_1d) { values("0.01") ; } }
      internal_power() { related_pin : "NO_SUCH_REL" ; when : "NO_SUCH_WHEN" ; rise_power(pwr_1d) { values("0.01") ; } } } }
  cell(OTHER_CELL) { pin(P0) { direction : input ; } pin(P1) { direction : output ; } }
)LIB"), "_reg_ipwr.lib");
  ParityReadOutcome res = evalLib(f.path());
  ASSERT_NE(res.lib, nullptr);
  EXPECT_FALSE(res.hasWarning("Warning 1228:"));
  EXPECT_TRUE(res.hasWarning("Warning 1290:"));
  EXPECT_TRUE(res.hasWarning("Warning 1306:"));

  LibertyCell *bc = res.lib->findLibertyCell("BUS_CELL");
  LibertyCell *oc = res.lib->findLibertyCell("OTHER_CELL");
  ASSERT_TRUE(bc && oc);
  LibertyPort *y = bc->findLibertyPort("Y");
  LibertyPort *p0 = oc->findLibertyPort("P0"), *p1 = oc->findLibertyPort("P1");
  ASSERT_TRUE(y && p0 && p1);
  EXPECT_EQ(bc->internalPowers().size(), 2u);
  EXPECT_EQ(bc->internalPowers(y).size(), 2u);
  EXPECT_TRUE(bc->internalPowers(p0).empty());
  EXPECT_TRUE(bc->internalPowers(p1).empty());
  EXPECT_TRUE(oc->internalPowers(y).empty());
}

TEST_F(LibertyParityTest, LexerTokenAndExprParity)
{
  // 1. Digit-colon token longest-match across chunk boundary.
  {
    std::string text = padToOffset(
      parityLibHeader("reg_lex") + R"LIB(
  wire_load(1.0:nom) { resistance : 1.0 ; capacitance : 1.0 ; area : 0.1 ; slope : 1.0 ; fanout_length(1, 1.0) ; }
  default_wire_load : 1.0:nom ;
  cell(123:bar) { area : 1.0 ; cell_footprint : 1e5:x ;
    pin(0:a) { direction : input ; } pin(1e-5:bar) { direction : input ; } pin(1.:bar) { direction : output ; } }
  /* )LIB",
      kChunkBoundary - 3, " */\n  cell(",
      "987:chunk_tok) { area : 1.0 ; pin(A) { direction : input ; } }\n}\n");
    checkAllFormats(text, "dc", kFmtBlib, [](const ParityReadOutcome &r) {
      ASSERT_NE(r.lib, nullptr);
      LibertyCell *c1 = r.lib->findLibertyCell("123:bar");
      ASSERT_NE(c1, nullptr);
      EXPECT_EQ(c1->footprint(), "1e5:x");
      for (const char *p : {"0:a", "1e-5:bar", "1.:bar"})
        EXPECT_NE(c1->findLibertyPort(p), nullptr) << p;
      EXPECT_NE(r.lib->findLibertyCell("987:chunk_tok"), nullptr);
      EXPECT_NE(r.lib->findWireload("1.0:nom"), nullptr);
    });
    for (const char *bad : {"1e+5:bar", ".5:bar", "123:"})
      EXPECT_THROW(loadLib(writeTempFile(parityWrapLib("bad_dc", parityMinCell(bad)),
                                         "_bad_dc.lib").path()), Exception) << bad;
  }

  // 2. Single-character '0'/'1' expr_term parity.
  {
    struct FuncCase { const char *pin, *rhs, *expected; };
    constexpr FuncCase kCases[] = {
      {"Y_1XA", "1^A", "1^A"},           {"Y_0XA", "0^A", "0^A"},
      {"Y_1X0", "1^0", "1^0"},           {"Y_P1XA", "(1^A)", "1^A"},
      {"Y_N0XA", "!0^A", "!0^A"},        {"Y_AX1", "A ^ 1", "A^1"},
      {"Y_PAX0", "(A)^0", "A^0"},        {"Y_APX1", "A'^1", "!A^1"},
      {"Y_AX1X0", "A ^ 1^0", "(A^1)^0"}, {"Y_1X0XA", "1^0^A", "(1^0)^A"},
      {"Y_P0", "(0)", "0"},              {"Y_N1", "!1", "!1"},
    };
    std::string body =
      "  cell(CHAR01_A) { area : 1.0 ; cell_footprint : 1/2 ;\n"
      "    my_attr(A 1^A) ; my_attr(1^A 0^B) ; my_attr(10^A) ;\n"
      "    pin(A) { direction : input ; } pin(B) { direction : input ; }\n";
    for (const auto &c : kCases)
      body += "    pin(" + std::string(c.pin) + ") { direction : output ; function : " + c.rhs + " ; }\n";
    body += "  }\n" + parityMinCell("CHAR01_B", "cell_footprint : A / 2 ; ")
      + parityMinCell("CHAR01_C", "cell_footprint : 0-1/2 ; ");
    std::string text = parityWrapLib("reg_char01", body);

    ParityAttrCaptureVisitor av;
    parseLibertyFile(writeTempFile(text, "_char01_vis.lib").path(), &av, sta_->report());
    EXPECT_EQ(av.simple_attrs["area"][0], "1");
    EXPECT_EQ(av.simple_attrs["cell_footprint"], (std::vector<std::string>{"1/2", "A/2", "0-1/2"}));
    EXPECT_EQ(av.complex_attrs["my_attr"],
              (std::vector<std::vector<std::string>>{{"A", "1^A"}, {"1^A", "0^B"}, {"1", "0^A"}}));

    checkAllFormats(text, "char01", kFmtBlib, [&](const ParityReadOutcome &r) {
      ASSERT_NE(r.lib, nullptr);
      LibertyCell *ca = r.lib->findLibertyCell("CHAR01_A");
      ASSERT_NE(ca, nullptr);
      for (const auto &c : kCases) {
        LibertyPort *p = ca->findLibertyPort(c.pin);
        ASSERT_TRUE(p && p->function()) << c.pin;
        EXPECT_EQ(p->function()->to_string(), c.expected) << c.pin;
      }
    });

    for (const char *bad : {"pin(Y) { direction : output ; function : A^1 ; }",
                            "cell_footprint : A/2 ;",
                            "pin(Y) { direction : output ; function : 1^A^0 ; }",
                            "pin(Y) { direction : output ; function : 2^A ; }"}) {
      ParityTempFile bad_f = writeTempFile(
        parityWrapLib("bad_c01", parityMinCell("C_BAD", bad)), "_bad_c01.lib");
      ParityTempFile bad_b("_bad_c01.blib");
      EXPECT_THROW(loadLib(bad_f.path()), Exception) << bad;
      EXPECT_THROW(writeLibertyBinary(bad_f.c_str(), bad_b.c_str(), sta_->report()),
                   Exception) << bad;
    }
  }

  // 3. '!' handling in pin, bus, mixed, and hierarchical names.
  {
    const std::pair<const char *, std::vector<std::string>> kBangCases[] = {
      {"A/B!C", {"A/B", "!C"}},           {"A[0]_B!C", {"A[0]_B", "!C"}},
      {"A/B!0", {"A/B", "!0"}},           {"A/B!1^C", {"A/B", "!1^C"}},
      {"A/B!-1", {"A/B", "!-1"}},         {"A/B!.1", {"A/B", "!0.1"}},
      {"_A/B!C", {"_A/B", "!C"}},         {"A[0]_B!A[0]_B!", {"A[0]_B", "!A[0]_B!"}},
      {"A/B[0]_C!D", {"A/B[0]_C", "!D"}}, {"A/B!+C", {"A/B!+C"}},
      {"A/B!/C/D", {"A/B!/C/D"}},         {"A/B!!C", {"A/B!", "!C"}},
      {"A![0]_B!C", {"A![0]_B", "!C"}},
    };
    std::string attrs;
    std::vector<std::vector<std::string>> expected;
    for (const auto &[expr, exp] : kBangCases) {
      attrs += " my_attr(" + std::string(expr) + ") ;";
      expected.push_back(exp);
    }
    std::string text = parityWrapLib(
      "reg_bang",
      "  cell(C_BANG) { area : 1.0 ; pin(U1!/Z) { direction : output ; }\n"
      "    pin(U1!.Z) { direction : input ; } pin(A![0]) { direction : input ; }\n"
      "    pin(A![0]_B!) { direction : input ; } }\n"
      + parityMinCell("HNAME_BANG", attrs));

    ParityAttrCaptureVisitor cv;
    parseLibertyFile(writeTempFile(text, "_reg_bang_vis.lib").path(), &cv, sta_->report());
    EXPECT_EQ(cv.complex_attrs["my_attr"], expected);

    checkAllFormats(text, "bang", kFmtBlib, [](const ParityReadOutcome &r) {
      ASSERT_NE(r.lib, nullptr);
      LibertyCell *c = r.lib->findLibertyCell("C_BANG");
      ASSERT_NE(c, nullptr);
      EXPECT_EQ(c->findLibertyPort("A"), nullptr);
      EXPECT_EQ(c->findLibertyPort("U1"), nullptr);
      for (const char *p : {"U1!/Z", "U1!.Z", "A!\\[0\\]", "A!\\[0\\]_B!"})
        EXPECT_NE(c->findLibertyPort(p), nullptr) << p;
    });
  }
}

TEST_F(LibertyParityTest, BlibEmptyStringsAndScalarFloatFastPath)
{
  const std::string lib_text = parityWrapLib("reg_blib_empty_and_scalar", R"LIB(
  default_input_pin_cap : 0.01 ;
  comment : "" ; bus_naming_style : "" ; default_operating_conditions : "" ;
  type(bus_empty_from) { base_type : array ; data_type : bit ; bit_width : 4 ; bit_from : "" ; bit_to : 3 ; }
  type(bus_frac_from) { base_type : array ; data_type : bit ; bit_width : 4 ; bit_from : 3.5 ; bit_to : 0 ; }
  lu_table_template(scalar_0d) {}
  lu_table_template(tbl_1d_1) { variable_1 : input_net_transition ; index_1("0.02") ; }
  lu_table_template(tbl_2d_1x1) { variable_1 : input_net_transition ; variable_2 : total_output_net_capacitance ; index_1("0.02") ; index_2("0.005") ; }
  output_current_template(ccs_vec) { variable_1 : input_net_transition ; variable_2 : total_output_net_capacitance ; variable_3 : time ; }
  cell(EMPTY_STR_CELL) { area : "" ; cell_footprint : "" ; cell_leakage_power : "" ; dont_use : "" ;
)LIB" + std::string(kPgPins) + R"LIB(    leakage_power() { when : "" ; related_pg_pin : VDD ; value : 1.5 ; }
    pin(A) { direction : input ; capacitance : "" ; pin_func_type : "" ; }
    pin(Y_OUT) { direction : output ; function : "" ; three_state : "" ; related_power_pin : VDD ; related_ground_pin : VSS ;
      timing() { related_pin : "A" ; when : "" ; sdf_cond : "" ; sdf_cond_start : "" ; sdf_cond_end : "" ; mode("", "mval") ;
        cell_rise(scalar_0d) { values("0.125") ; } rise_transition(scalar_0d) { values(0.25) ; }
        cell_fall(tbl_1d_1) { index_1("0.03") ; values("0.375") ; }
        fall_transition(tbl_2d_1x1) { index_1("0.04") ; index_2("0.006") ; values("0.5") ; } } }
    pin(Y_NODIR) { direction : "" ; } }
  cell(NUMERIC_SCALAR_CELL) { area : 0.0 ; cell_footprint : 1.0 ;
    pin(A) { direction : input ; capacitance : 0.002 ; }
    pin(HI) { direction : output ; function : 1 ; }
    pin(LO) { direction : output ; function : 0 ; }
    pin(Y) { direction : output ; function : "!A" ;
      timing() { related_pin : "A" ; timing_sense : negative_unate ;
        cell_rise(tbl_2d_1x1) { index_1(0.05) ; index_2(0.007) ; values(0.625) ; }
        rise_transition(tbl_1d_1) { index_1(0.05) ; values(0.15) ; }
        output_current_rise() { vector(ccs_vec) { reference_time : 0.005 ; index_1("0.02") ; index_2("0.005") ; index_3("0.010") ; values("0.075") ; } }
        cell_fall(tbl_2d_1x1) { index_1("0.05") ; index_2("0.007") ; values("0.55") ; }
        fall_transition(tbl_1d_1) { index_1("0.05") ; values("0.14") ; }
        output_current_fall() { vector(ccs_vec) { reference_time : 0.005 ; index_1(0.02) ; index_2(0.005) ; index_3(0.010) ; values(-0.040) ; } } } } })LIB",
    true);

  checkAllFormats(lib_text, "blib_empty", kFmtAll | kFmtWarns,
                  [](const ParityReadOutcome &out) {
    ASSERT_NE(out.lib, nullptr);
    for (const char *w : {"Warning 1165:", "Warning 1144:", "Warning 1240:"})
      EXPECT_FALSE(out.hasWarning(w)) << w << "\n" << out.warnings;
    for (const char *w : {"Warning 1280:", "Warning 1248:"})
      EXPECT_TRUE(out.hasWarning(w)) << w << "\n" << out.warnings;

    BusDcl *bus = out.lib->findBusDcl("bus_empty_from");
    ASSERT_NE(bus, nullptr);
    EXPECT_EQ(bus->from(), 0);
    EXPECT_EQ(bus->to(), 3);
    EXPECT_EQ(out.lib->findBusDcl("bus_frac_from"), nullptr);

    LibertyCell *ec = out.lib->findLibertyCell("EMPTY_STR_CELL");
    LibertyCell *nc = out.lib->findLibertyCell("NUMERIC_SCALAR_CELL");
    ASSERT_TRUE(ec && nc);
    float lkg = -1.0f;
    bool lkg_ex = false;
    ec->leakagePower(lkg, lkg_ex);
    EXPECT_FLOAT_EQ(ec->area(), 0.0f);
    EXPECT_EQ(ec->footprint(), "");
    EXPECT_TRUE(lkg_ex && lkg == 0.0f);
    LibertyPort *pa = ec->findLibertyPort("A");
    LibertyPort *py = ec->findLibertyPort("Y_OUT");
    LibertyPort *pnodir = ec->findLibertyPort("Y_NODIR");
    ASSERT_TRUE(pa && py && pnodir);
    EXPECT_FLOAT_EQ(pa->capacitance(), 0.0f);
    EXPECT_EQ(py->direction(), PortDirection::output());
    EXPECT_EQ(py->function(), nullptr);
    EXPECT_EQ(py->tristateEnable(), nullptr);
    EXPECT_EQ(pnodir->direction(), PortDirection::unknown());
    ASSERT_EQ(ec->timingArcSets().size(), 1u);
    const TimingArcSet *as = ec->timingArcSets()[0];
    EXPECT_EQ(as->cond(), nullptr);
    EXPECT_TRUE(as->sdfCond().empty() && as->sdfCondStart().empty()
                && as->sdfCondEnd().empty());

    EXPECT_FLOAT_EQ(nc->area(), 0.0f);
    EXPECT_EQ(nc->footprint(), "1");
    LibertyPort *hi = nc->findLibertyPort("HI");
    LibertyPort *lo = nc->findLibertyPort("LO");
    ASSERT_TRUE(hi && hi->function() && lo && lo->function());
    EXPECT_EQ(hi->function()->op(), FuncExpr::Op::one);
    EXPECT_EQ(lo->function()->op(), FuncExpr::Op::zero);

    ASSERT_EQ(nc->timingArcSets().size(), 1u);
    unsigned seen = 0;
    for (const TimingArc *arc : nc->timingArcSets()[0]->arcs()) {
      auto *gm = dynamic_cast<const GateTableModel *>(arc->model());
      ASSERT_TRUE(gm && gm->outputWaveforms());
      Table raw = gm->outputWaveforms()->currentWaveformRaw(0.02e-9f, 0.005e-12f);
      ASSERT_EQ(raw.order(), 1);
      ASSERT_EQ(raw.axis1()->size(), 1u);
      EXPECT_FLOAT_EQ(raw.axis1()->axisValue(0), 0.010e-9f);
      bool rise = (arc->toEdge() == Transition::rise());
      EXPECT_FLOAT_EQ(raw.value(0), rise ? 0.075e-3f : -0.040e-3f);
      seen |= rise ? 1u : 2u;
    }
    EXPECT_EQ(seen, 3u);
  });
}

TEST_F(LibertyParityTest, CcsNanIndexWarns1221)
{
  const std::string lib_text = parityWrapLib("reg_ccs_nan", R"LIB(
  lu_table_template(s0) {}
  output_current_template(ccs_vec) { variable_1 : input_net_transition ; variable_2 : total_output_net_capacitance ; variable_3 : time ; }
  cell(CCS_NAN) { pin(A) { direction : input ; }
    pin(Y) { direction : output ; function : "A" ;
      timing() { related_pin : "A" ; timing_sense : positive_unate ;
        cell_rise(s0) { values("0.1") ; } rise_transition(s0) { values("0.05") ; }
        output_current_rise() {
          vector(ccs_vec) { reference_time : 0.005 ; index_1("0.05") ; index_2("0.005") ; index_3("0.010, 0.020") ; values("0.0, 0.04") ; }
          vector(ccs_vec) { reference_time : 0.005 ; index_1("nan") ; index_2("0.005") ; index_3("0.010, 0.020") ; values("0.0, 0.05") ; }
          vector(ccs_vec) { reference_time : 0.005 ; index_1("0.02") ; index_2("0.005") ; index_3("0.010, 0.020") ; values("0.0, 0.06") ; } } } } })LIB",
    true);
  checkAllFormats(lib_text, "ccs_nan", kFmtBlib | kFmtWarns,
                  [](const ParityReadOutcome &r) {
    ASSERT_NE(r.lib, nullptr);
    EXPECT_TRUE(r.hasWarning("Warning 1221:")) << r.warnings;
    EXPECT_EQ(r.dom.ccs_waveforms, 1u);
  });
}

TEST_F(LibertyParityTest, GetAttrFloatNumericVariables)
{
  struct Probe { const char *wl; float fanout, expect; };
  struct Case { const char *tag, *vars; std::vector<Probe> probes; };
  const Case cases[] = {
    {"numvar", "  \"1\" = 10.0 ; \"2\" = 20.0 ; \"2.5\" = 99.0 ; \"\" = 5.0 ;\n",
     {{"wl_numvar", 1.0f, 15.5f}, {"wl_numvar", 10.0f, 20.0f},
      {"wl_float_fmt", 5.0f, 7.5f}, {"wl_float_fmt", 10.0f, 99.0f},
      {"wl_quoted", 1.0f, 15.5f}, {"wl_empty", 0.0f, 20.0f},
      {"wl_empty", 1.0f, 20.5f}}},
    {"novar", "",
     {{"wl_numvar", 1.0f, 2.0f}, {"wl_float_fmt", 5.0f, 7.5f},
      {"wl_quoted", 1.0f, 2.0f}, {"wl_empty", 0.0f, 2.0f}}},
  };
  constexpr std::string_view kWlBody = R"LIB(
  wire_load("wl_numvar") { resistance : 1.0 ; capacitance : 1.0 ; slope : 0.5 ; fanout_length(1, 2) ; }
  wire_load("wl_float_fmt") { resistance : 1.0 ; capacitance : 1.0 ; slope : 0.5 ; fanout_length(1.0, 2.5) ; fanout_length(5, 7.5) ; }
  wire_load("wl_quoted") { resistance : 1.0 ; capacitance : 1.0 ; slope : 0.5 ; fanout_length("1", "2") ; }
  wire_load("wl_empty") { resistance : 1.0 ; capacitance : 1.0 ; slope : 0.5 ; fanout_length("", 2) ; }
  default_wire_load : "wl_numvar" ;
  cell(BUF) { pin(A) { direction : input ; capacitance : 0.01 ; } }
)LIB";

  for (const Case &tc : cases) {
    SCOPED_TRACE(tc.tag);
    checkAllFormats(parityWrapLib("reg_numvar_wl",
                                  std::string(tc.vars) + std::string(kWlBody), true),
                    tc.tag, kFmtGzip | kFmtBlib | kFmtWarns,
                    [&](const ParityReadOutcome &res) {
      ASSERT_NE(res.lib, nullptr);
      EXPECT_EQ(res.warnings, "");
      for (const Probe &pr : tc.probes) {
        const Wireload *wl = res.lib->findWireload(pr.wl);
        ASSERT_NE(wl, nullptr) << pr.wl;
        float cap = 0.0f, rval = 0.0f;
        wl->findWireload(pr.fanout, nullptr, cap, rval);
        EXPECT_FLOAT_EQ(cap, pr.expect * 1e-12f) << pr.wl;
        EXPECT_FLOAT_EQ(rval, pr.expect * 1e3f) << pr.wl;
      }
    });
  }
}

TEST_F(LibertyParityTest, ChunkBoundariesAndBlockComments)
{
  const std::string hdr = parityLibHeader("reg_bounds");

  // 1. Quoted float list + expr op across 256 KiB chunk refill.
  {
    std::string pre = hdr
      + "  lu_table_template(t2x2) { variable_1 : input_net_transition ; "
        "variable_2 : total_output_net_capacitance ; "
        "index_1(\"0.01, 0.10\") ; index_2(\"0.01, 0.10\") ; }\n"
        "  cell(C_UAF) { pin(A) { direction : input ; }\n"
        "    pin(Y) { direction : output ; timing() { related_pin : A ; /* ";
    std::string tail = std::string("\"0.1, 0.2\"") + std::string(350, ' ')
      + "+ \"0.3\", \"0.4, 0.5\") ; }\n"
        "  rise_transition(t2x2) { values(\"0.1, 0.2\", \"0.3, 0.4\") ; } } } }\n"
        "  /* " + std::string(270000, 'Z') + " */\n}\n";
    ParityReadOutcome res = evalLib(writeTempFile(
      padToOffset(pre, kChunkBoundary - 400, " */\n  cell_rise(t2x2) { values(", tail),
      "_reg_uaf.lib").path());
    ASSERT_NE(res.lib, nullptr);
    EXPECT_FALSE(res.hasWarning("ZZZZZZZZ"));
    EXPECT_FALSE(res.hasWarning("has 3 rows"));
    EXPECT_TRUE(res.hasWarning("0.2+0.3 is not a float"));
  }

  // 2. Unquoted >256B identifier crossing 256 KiB chunk boundary.
  {
    std::string long_name = "CELL_" + std::string(295, 'A');
    std::string text = padToOffset(
      hdr + "  /* ", kChunkBoundary - 256, " */\n  cell(",
      long_name + ") { area : 1.0 ; cell_footprint : " + long_name
      + " ; pin(A) { direction : input ; } }\n}\n");
    checkAllFormats(text, "reg_long", kFmtBlib, [&](const ParityReadOutcome &r) {
      ASSERT_NE(r.lib, nullptr);
      LibertyCell *c = r.lib->findLibertyCell(long_name);
      ASSERT_NE(c, nullptr);
      EXPECT_EQ(c->footprint(), long_name);
    });
  }

  // 3. Spaced include_file near 256 KiB boundary.
  {
    ParityTempFile inc_f = writeTempFile(parityMinCell("INC_C"), "_reg_inc.lib");
    LibertyLibrary *lib = loadLib(writeTempFile(
      padToOffset(hdr + "  /* ", kChunkBoundary - 16, " */\n",
                  "include_file      (" + inc_f.path() + ");\n}\n"),
      "_reg_main_inc.lib").path());
    ASSERT_NE(lib, nullptr);
    EXPECT_NE(lib->findLibertyCell("INC_C"), nullptr);
  }

  // 4. Block-comment '*' at exact byte 262143 (*/, **/, *\n*/, chunk guard).
  for (const char *payload : {"*/", "**/", "*\n*/"}) {
    std::string text = padToOffset(
      hdr + "  /* ", kChunkBoundary - 1, "",
      std::string(payload) + "\n" + parityMinCell("AFTER_CMT") + "}\n");
    ASSERT_EQ(text[kChunkBoundary - 1], '*');
    checkAllFormats(text, "reg_cmt", kFmtBlib, [](const ParityReadOutcome &r) {
      ASSERT_NE(r.lib, nullptr);
      EXPECT_NE(r.lib->findLibertyCell("AFTER_CMT"), nullptr);
    });
  }
  std::string mid = " */\n" + parityMinCell("MUST_NOT_DROP") + "  /* ";
  std::string nodrop = padToOffset(
    hdr + "  /* ", kChunkBoundary - 1, "",
    "*" + mid + std::string(kChunkBoundary - mid.size() + 20u, 'y')
    + "*/\n" + parityMinCell("SURVIVING_CELL") + "}\n");
  ASSERT_EQ(nodrop[kChunkBoundary - 1], '*');
  ASSERT_EQ(nodrop[kChunkBoundary], ' ');
  checkAllFormats(nodrop, "reg_nodrop", kFmtGzip | kFmtBlib,
                  [](const ParityReadOutcome &r) {
    ASSERT_NE(r.lib, nullptr);
    EXPECT_NE(r.lib->findLibertyCell("MUST_NOT_DROP"), nullptr);
    EXPECT_NE(r.lib->findLibertyCell("SURVIVING_CELL"), nullptr);
  });
}

#if defined(__unix__) || defined(__APPLE__)
template <typename Fn>
static decltype(auto)
withFifoWriter(const std::string &fifo, std::string_view payload,
               size_t chunk_bytes, Fn &&reader)
{
  struct JoinGuard { std::thread &t; ~JoinGuard() { t.join(); } };
  std::thread writer([&fifo, payload, chunk_bytes]() {
    int fd = ::open(fifo.c_str(), O_WRONLY);
    if (fd >= 0) {
      for (size_t off = 0; off < payload.size();) {
        size_t n = chunk_bytes ? std::min(chunk_bytes, payload.size() - off)
                               : payload.size() - off;
        ssize_t w = ::write(fd, payload.data() + off, n);
        if (w <= 0)
          break;
        off += static_cast<size_t>(w);
      }
      ::close(fd);
    }
  });
  JoinGuard guard{writer};
  return reader();
}
#endif

TEST_F(LibertyParityTest, FifoStreamingAndConcatGzip)
{
  const std::string lib_text = parityWrapLib("reg_fifo", parityMinCell("FIFO_C1"));
  ParityTempFile src_lib = writeTempFile(lib_text, "_reg_fifo.lib");
  std::string blib_bytes = readFileBytes(writeTempBlib(src_lib.path(), "_reg_fifo.blib").path());
  ASSERT_GT(blib_bytes.size(), 32u);
  std::string text_gz = gzipCompressBytes(lib_text);
  std::string blib_gz = gzipCompressBytes(blib_bytes);
  ASSERT_FALSE(text_gz.empty() || blib_gz.empty());

#if defined(__unix__) || defined(__APPLE__)
  struct FifoCase { const char *tag; std::string_view bytes; size_t chunk; };
  for (const FifoCase &fc : {FifoCase{"text", lib_text, 16},
                             FifoCase{"text_gzip", text_gz, 0},
                             FifoCase{"binary", blib_bytes, 0},
                             FifoCase{"binary_gzip", blib_gz, 0}}) {
    SCOPED_TRACE(fc.tag);
    ParityTempFile fifo(std::string("_reg_fifo_") + fc.tag + ".pipe");
    ASSERT_EQ(::mkfifo(fifo.c_str(), 0600), 0);
    LibertyLibrary *lib = withFifoWriter(
      fifo.path(), fc.bytes, fc.chunk, [&] { return loadLib(fifo.path()); });
    ASSERT_NE(lib, nullptr);
    EXPECT_NE(lib->findLibertyCell("FIFO_C1"), nullptr);
    EXPECT_GT(withFifoWriter(fifo.path(), fc.bytes, fc.chunk,
                             [&] { return scanStatements(fifo.path()).groups; }), 0u);
  }
#endif

  auto corruptCrc = [](std::string gz) {
    gz[gz.size() - 5] ^= 0xff;  // High byte of RFC 1952 CRC32 (before 4-byte ISIZE).
    return gz;
  };
  EXPECT_THROW(loadLib(writeTempFile(corruptCrc(blib_gz), "_bad_crc.blib.gz").path()), Exception);
  EXPECT_THROW(loadLib(writeTempFile(corruptCrc(text_gz), "_bad_crc.lib.gz").path()), Exception);

  // End member 1 at kChunkBoundary - 1 so member 2's 0x1f 0x8b straddles the chunk boundary.
  const std::string prefix = parityLibHeader("reg_concat") + "  /* ";
  const std::string suffix = " */\n";
  constexpr size_t kTarget = kChunkBoundary - 1;
  // Seed for 18B gzip wrapper + 4x5B DEFLATE stored-block headers; loop adjusts.
  size_t fill_len = kTarget - (18 + 4 * 5) - prefix.size() - suffix.size();
  std::string m1_gz;
  for (int i = 0; i < 4 && m1_gz.size() != kTarget; ++i) {
    m1_gz = gzipCompressBytes(prefix + std::string(fill_len, 'a') + suffix, Z_NO_COMPRESSION);
    ASSERT_FALSE(m1_gz.empty());
    fill_len = fill_len + kTarget - m1_gz.size();
  }
  ASSERT_EQ(m1_gz.size(), kTarget);
  std::string m2_gz = gzipCompressBytes(parityMinCell("CONCAT_BOUNDARY") + "}\n");
  ASSERT_FALSE(m2_gz.empty());
  LibertyLibrary *lib = loadLib(writeTempFile(m1_gz + m2_gz, "_reg_concat.lib.gz").path());
  ASSERT_NE(lib, nullptr);
  EXPECT_NE(lib->findLibertyCell("CONCAT_BOUNDARY"), nullptr);
}

TEST(LibertyFloatParseTest, BitExactnessAgainstStrtof)
{
  auto bits = [](float f) { return std::bit_cast<uint32_t>(f); };
  const char *edge_cases[] = {
    "0", "-0", "0.0", "-0.0", "0.0000000000000000", "1", "-1",
    "0.5", "0.1", "0.01", "0.001", "0.123456789", "1.23456789e-12",
    "9.999999e+20", "1e-22", "1e+22", "1e-23", "1e+23", "1e-38", "1e-45",
    "3.4028234663852886e+38", "1.1754943508222875e-38",
    "16777215", "16777216", "16777217", "16777218", "33554433",
    "1.000000059604644775390625", "999999999999999", "9999999999999999",
    ".5", "-.25", "1.", "1.e3", "0000000000000000000001.25",
    "0.00000000000000000000125", "1e-400", "1e+400",
  };
  for (const char *s : edge_cases) {
    std::string_view sv(s);
    const char *p = sv.data();
    float got = 0.0f;
    if (parseFloatClinger<false>(p, p + sv.size(), got)) {
      EXPECT_EQ(p, sv.data() + sv.size()) << s;
      EXPECT_EQ(bits(got), bits(std::strtof(s, nullptr))) << s;
    }
  }
  for (const char *bad : {"", ".", "-", "+", "1e", "1e+", "1e-", "nan",
                          "inf", "1.2x", "+-1.0", "abc"}) {
    std::string_view sv(bad);
    const char *p = sv.data();
    float got = 0.0f;
    EXPECT_FALSE(parseFloatClinger<false>(p, p + sv.size(), got)) << bad;
  }

  // Deterministic randomized check across 100,000 decimal floats.
  uint64_t rng = 0x9e3779b97f4a7c15ULL;
  auto nextU64 = [&]() noexcept {
    rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
    return rng * 0x2545f4914f6cdd1dULL;
  };
  size_t fast_hits = 0;
  char buf[64];
  for (int i = 0; i < 100000; ++i) {
    uint64_t r = nextU64(), mant = nextU64();
    int digits = 1 + static_cast<int>((r >> 1) % 15);
    int frac = static_cast<int>((r >> 6) % static_cast<uint64_t>(digits + 1));
    int len = 0;
    if (r & 1U)
      buf[len++] = '-';
    for (int d = 0; d < digits; ++d) {
      if (d == digits - frac && frac > 0)
        buf[len++] = '.';
      buf[len++] = static_cast<char>('0' + (mant % 10));
      mant /= 10;
    }
    if ((r >> 20) & 1U)
      len += std::snprintf(buf + len, sizeof(buf) - len, "e%d",
                           static_cast<int>((r >> 12) % 45) - 22);
    else
      buf[len] = '\0';
    const char *p = buf;
    float got = 0.0f;
    if (parseFloatClinger<false>(p, buf + len, got)) {
      ++fast_hits;
      ASSERT_EQ(bits(got), bits(std::strtof(buf, nullptr))) << buf;
    }
  }
  EXPECT_GT(fast_hits, 90000u);

  // Verify appendFloatList delimiters, fallback, and abort rollback.
  std::vector<float> out;
  EXPECT_TRUE(appendFloatList(" 0.1, -0.25 , {1e-3, 16777217} ", out));
  const char *exp[] = {"0.1", "-0.25", "1e-3", "16777217"};
  ASSERT_EQ(out.size(), 4u);
  for (size_t i = 0; i < 4; ++i)
    EXPECT_EQ(bits(out[i]), bits(std::strtof(exp[i], nullptr))) << exp[i];
  EXPECT_FALSE(appendFloatList("0.1, bad_tok, 0.2", out));
  EXPECT_EQ(out.size(), 4u);
}

TEST_F(LibertyParityTest, ThreadedGzipMultiChunkParity)
{
  std::string body;
  body.reserve(900000);
  for (int i = 0; i < 1200; ++i)
    body += "  /* " + std::string(640, 'm') + " */\n"
      + parityMinCell("TH_CELL_" + std::to_string(i));
  std::string full_lib = parityWrapLib("threaded_gz_parity", body);
  ASSERT_GT(full_lib.size(), 3 * kChunkBoundary);

  size_t split = full_lib.size() / 2;
  ParityReadOutcome ref = evalLib(writeTempFile(full_lib, "_th_plain.lib").path());
  ParityReadOutcome gz_res = evalLib(writeTempGzip(full_lib, "_th_multi.lib.gz").path());
  ParityReadOutcome concat_res = evalLib(writeTempFile(
    gzipCompressBytes(std::string_view(full_lib).substr(0, split))
    + gzipCompressBytes(std::string_view(full_lib).substr(split)),
    "_th_concat.lib.gz").path());
  ASSERT_TRUE(ref.lib && gz_res.lib && concat_res.lib);
  EXPECT_EQ(ref.dom.cells, 1200u);
  EXPECT_EQ(gz_res.dom.digest, ref.dom.digest);
  EXPECT_EQ(concat_res.dom.digest, ref.dom.digest);

  // Clean worker thread shutdown on mid-stream syntax error.
  std::string bad_lib = full_lib;
  bad_lib.insert(bad_lib.size() - 4, "  bad_syntax !!! ;\n");
  EXPECT_THROW(loadLib(writeTempGzip(bad_lib, "_th_bad_syn.lib.gz").path()), Exception);
}

TEST(LibertyAstArenaTest, BasicInsertionLookupAndReset)
{
  EXPECT_EQ(lookupLibertyKw("library"), LibertyKw::library);
  EXPECT_EQ(lookupLibertyKw("cell_rise"), LibertyKw::cell_rise);
  EXPECT_EQ(lookupLibertyKw("values"), LibertyKw::values);
  EXPECT_EQ(lookupLibertyKw("nonexistent_kw"), LibertyKw::unknown);
  EXPECT_EQ(lookupLibertyKw(""), LibertyKw::unknown);

  LibertyAstArena arena;
  auto pushStrVal = [&](std::string_view s) {
    AstStrSpan sp = arena.pushString(s);
    uint32_t off = static_cast<uint32_t>(arena.vals().size());
    arena.pushVal({sp.off, sp.len, 0.0F, AstValKind::str});
    return off;
  };
  uint32_t root_id = arena.beginGroup(
    LibertyKw::library, arena.pushString("library"), pushStrVal("test_lib"), 1, 1);
  arena.markLibraryHeader();

  uint32_t cell_id = arena.beginGroup(
    LibertyKw::cell, arena.pushString("cell"), pushStrVal("INV_X1"), 1, 10);
  arena.addSimpleAttr(cell_id, LibertyKw::unknown, arena.pushString("area"),
                      {0, 0, 2.5F, AstValKind::f32}, 11);
  arena.addSimpleAttr(cell_id, LibertyKw::unknown, arena.pushString("area"),
                      {0, 0, 3.25F, AstValKind::f32}, 12);
  arena.floatBuf().insert(arena.floatBuf().end(), {0.1F, 0.2F});
  uint32_t v_off = static_cast<uint32_t>(arena.vals().size());
  arena.pushVal({0, 2, 0.0F, AstValKind::f32_seq});
  arena.addComplexAttr(cell_id, LibertyKw::values, arena.pushString("values"), v_off, 1, 13);
  arena.attachChild(root_id, cell_id);

  AstGroupRef root = arena.groupRef(root_id);
  EXPECT_EQ(root->firstParam(), "test_lib");
  EXPECT_TRUE(root->oneGroupOnly());
  AstGroupRef cell = root->findSubgroup(LibertyKw::cell);
  ASSERT_TRUE(static_cast<bool>(cell));
  EXPECT_EQ(cell->firstParam(), "INV_X1");
  EXPECT_EQ(cell->findAttrFloat("area"), std::optional<float>(3.25F));
  AstComplexAttrRef vals = cell->findComplexAttr(LibertyKw::values);
  ASSERT_TRUE(static_cast<bool>(vals) && vals->values().size() == 1u);
  EXPECT_TRUE(vals->values()[0]->isFloatSeq());
  EXPECT_EQ(vals->values()[0]->floatSeq().size(), 2u);

  arena.resetToLibrary();
  EXPECT_EQ(arena.groupRef(root_id)->firstParam(), "test_lib");
  EXPECT_TRUE(arena.groupRef(root_id)->empty());
  EXPECT_TRUE(arena.simples().empty() && arena.complexes().empty()
              && arena.floatBuf().empty());
}

TEST_F(LibertyParityTest, FlatParserTextAndBlibParity)
{
  class FlatDigestVisitor : public LibertyAstVisitor
  {
  public:
    explicit FlatDigestVisitor(LibertyAstArena &arena) : arena_(arena) {}
    bool shouldSkipGroup(std::string_view type) const override
    {
      return type.starts_with("ecsm_") || type.starts_with("ccsn_");
    }
    void beginGroup(uint32_t gid, uint32_t pid) override
    {
      if (pid == kAstNoIdx)
        root_name = std::string(arena_.groupRef(gid)->firstParam());
    }
    void endGroup(uint32_t gid, uint32_t pid) override
    {
      AstGroupRef g = arena_.groupRef(gid);
      if (pid == 0 && g->kw() == LibertyKw::cell) {
        ++cell_count;
        walkCell(g);
        arena_.resetToLibrary();
      }
    }
    void visitVariable(std::string_view name, float value, int) override
    {
      vars.emplace_back(std::string(name), value);
    }

    std::string root_name;
    size_t cell_count{0}, float_count{0}, skipped_seen{0};
    ParityDigest64 float_digest;
    std::vector<std::pair<std::string, float>> vars;

  private:
    void walkCell(AstGroupRef g)
    {
      if (shouldSkipGroup(g->type()))
        ++skipped_seen;
      if (g->kw() == LibertyKw::cell_rise) {
        if (AstComplexAttrRef vals = g->findComplexAttr(LibertyKw::values)) {
          for (AstValRef v : vals->values()) {
            if (v->isFloatSeq()) {
              for (float f : v->floatSeq()) { float_digest.feed(f); ++float_count; }
            }
          }
        }
      }
      for (AstGroupRef sub : g->subgroups())
        walkCell(sub);
    }
    LibertyAstArena &arena_;
  };

  ParityTempFile text_f = writeTempFile(comprehensiveLib(), "_flat_text.lib");
  ParityTempFile blib_f = writeTempBlib(text_f.path(), "_flat_bin.blib");
  LibertyAstArena text_arena, blib_arena;
  FlatDigestVisitor tv(text_arena), bv(blib_arena);
  parseLibertyFileFlat(text_f.path(), text_arena, &tv, sta_->report());
  parseLibertyFileFlat(blib_f.path(), blib_arena, &bv, sta_->report());

  EXPECT_EQ(tv.root_name, "parity_comprehensive");
  EXPECT_EQ(bv.root_name, "parity_comprehensive");
  EXPECT_EQ(tv.cell_count, 3u);
  EXPECT_EQ(bv.cell_count, 3u);
  EXPECT_EQ(tv.skipped_seen, 0u);
  EXPECT_EQ(bv.skipped_seen, 0u);
  EXPECT_EQ(tv.float_count, 8u);
  EXPECT_EQ(bv.float_count, 8u);
  EXPECT_EQ(tv.float_digest.value(), bv.float_digest.value());
  EXPECT_EQ(tv.vars, bv.vars);
  ASSERT_EQ(tv.vars.size(), 1u);
  EXPECT_EQ(tv.vars[0].first, "my_wl_var");
  EXPECT_FLOAT_EQ(tv.vars[0].second, 0.05F);
}

} // namespace sta
