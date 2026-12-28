#include "Digitizer.h"

#include "Replay.h"
#include "TFile.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "TTreeReaderValue.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>

namespace hycal_raw {
namespace {

using Json = nlohmann::json;

Json readJson(const fs::path &path)
{
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot read " + path.string());
    return Json::parse(file);
}

double readNumber(const std::string &field)
{
    std::size_t end = 0;
    const double number = std::stod(field, &end);
    if (end != field.size() || !std::isfinite(number))
        throw std::runtime_error("Invalid calibration value " + field);
    return number;
}

std::string binName(int bin)
{
    if (bin == kEnergyBins) return "all_energy";
    std::string name = "E" + std::to_string(kEnergyEdges[bin]);
    if (bin == kEnergyBins - 1) return name + "_plus";
    return name + "_" + std::to_string(kEnergyEdges[bin + 1]);
}

std::uint64_t scramble(std::uint64_t key)
{
    key += 0x9e3779b97f4a7c15ULL;
    key = (key ^ (key >> 30)) * 0xbf58476d1ce4e5b9ULL;
    key = (key ^ (key >> 27)) * 0x94d049bb133111ebULL;
    return key ^ (key >> 31);
}

// Each random contribution has its own index. A change in thread order
// therefore has no effect on the generated waveforms.
double gaussian(std::uint64_t key, int index)
{
    const std::uint64_t first = key + 2 * std::uint64_t(index);
    const double u = (double(scramble(first) >> 11) + 0.5) * 0x1p-53;
    const double v = (double(scramble(first + 1) >> 11) + 0.5) * 0x1p-53;
    return std::sqrt(-2.0 * std::log(u)) * std::cos(6.283185307179586 * v);
}

double mainIntegral(const fdec::WaveResult &result)
{
    int best = -1;
    for (int i = 0; i < result.npeaks; ++i) {
        if (best < 0 || result.peaks[i].height > result.peaks[best].height)
            best = i;
    }
    return best < 0 ? 0.0 : result.peaks[best].integral;
}

} // namespace

Digitizer::Digitizer(const Settings &settings, const fs::path &replayDatabase)
    : seed_(settings.seed),
      pipeline_(prad2::PipelineBuilder().set_database_dir(replayDatabase.string())
                                       .set_run_number(settings.run).build())
{
    loadModules(settings);
    gains_ = prad2::LoadGainCorrTimeSeries(pipeline_.run_cfg, settings.run);
    const auto bowl = readJson(settings.bowlTable);
    if (!bowl.is_object()) throw std::runtime_error("Invalid waveform bowl table");
    for (auto &module : modules_) {
        if (module.calibration <= 0.0) continue;
        const auto table = bowl.find(module.detector->name);
        if (table == bowl.end()) continue;
        for (int cell = 0; cell < 25; ++cell) {
            const auto row = table->find("y" + std::to_string(cell / 5));
            if (row == table->end()) continue;
            const double value = row->value("x" + std::to_string(cell % 5), 0.0);
            if (!std::isfinite(value) || value <= -1.0)
                throw std::runtime_error("Invalid bowl correction for " + module.detector->name);
            module.positionResponse[cell] = value;
        }
    }
    loadTemplates(settings);
    const auto &nnls = pipeline_.daq_cfg.wave_cfg.nnls_deconv;
    if (nnls.enabled && !nnls.template_file.empty()) {
        const auto file = settings.repo / "database" / nnls.template_file;
        pulseStore_.LoadFromFile(file.string(), pipeline_.daq_cfg.wave_cfg);
    }
}

bool Digitizer::usesModule(int index) const
{
    return modules_.at(index).calibration > 0.0;
}

void Digitizer::loadModules(const Settings &settings)
{
    analysis::Replay replay;
    replay.LoadHyCalMap(pipeline_.hycal_map_path);
    const auto mapping = readJson(settings.mapping);
    std::map<std::string, Module *> active;
    std::set<int> indices, moduleIds;
    indexById_.fill(-1);

    for (const auto &row : mapping) {
        const int index = row.at("mc_index");
        const std::string name = row.at("name");
        // Array order is unchanged: index 576 is W1, not its X-mirrored neighbor W34.
        if (row.at("viewer_index").get<int>() != index ||
            std::abs(row.at("mc_x").get<double>() - row.at("viewer_x").get<double>()) > 1.0 ||
            std::abs(row.at("mc_y").get<double>() - row.at("viewer_y").get<double>()) > 1.0)
            throw std::runtime_error("Expected original module order and left-handed XY in MC mapping");
        auto &module = modules_.at(index);
        module.detector = pipeline_.hycal.module_by_name(name);
        if (!indices.insert(index).second || !module.detector ||
            !moduleIds.insert(module.detector->id).second ||
            std::abs(module.detector->x - row.at("viewer_x").get<double>()) > 0.001 ||
            std::abs(module.detector->y - row.at("viewer_y").get<double>()) > 0.001)
            throw std::runtime_error("MC mapping does not match HyCal module " + name);
        if (!module.detector->is_pwo4()) continue;

        module.calibration = pipeline_.hycal.GetCalibConstant(module.detector->id);
        if (!(module.calibration > 0.0))
            throw std::runtime_error("Invalid replay calibration for " + name);
        std::tie(module.crate, module.slot, module.channel) = replay.moduleLocation(module.detector->id);
        indexById_.at(module.detector->id - 1000) = index;
        active.emplace(name, &module);
    }
    if (indices.size() != kModules) throw std::runtime_error("Incomplete MC mapping");

    const auto energyPath = settings.parameters / "best_parameters.csv";
    std::ifstream energy(energyPath);
    std::string line;
    auto readLine = [&]() {
        if (!std::getline(energy, line)) return false;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        return true;
    };
    if (!readLine() || line != "module,C_real,C_sim,C_sim_over_C_real,sigma_I_1GeV,sigma_E_equiv_1GeV_MeV")
        throw std::runtime_error("Invalid energy table " + energyPath.string());
    std::set<std::string> seen;
    while (readLine()) {
        std::array<std::string, 6> field;
        std::istringstream row(line);
        for (auto &value : field) {
            if (!std::getline(row, value, ','))
                throw std::runtime_error("Incomplete energy calibration row");
        }
        if (row.peek() != EOF || line.back() == ',' || !seen.insert(field[0]).second)
            throw std::runtime_error("Invalid energy calibration row for " + field[0]);
        auto &module = *active.at(field[0]);
        module.calibrationRatio = readNumber(field[3]);
        module.energySmear = readNumber(field[5]);
        if (!(module.calibrationRatio > 0.0) || module.energySmear < 0.0)
            throw std::runtime_error("Invalid energy calibration for " + field[0]);
    }
    if (seen.size() != active.size()) throw std::runtime_error("Incomplete energy table");

    const auto timing = readJson(settings.parameters / "best_seed_timing.json");
    const auto policy = readJson(settings.parameters / "all_event_timing_model.json");
    if (policy.at("run") != settings.run || policy.at("energy_edges_MeV") != Json(kEnergyEdges))
        throw std::runtime_error("Timing model run or energy grid does not match this preset");
    for (const auto &[name, module] : active) {
        const auto &base = timing.at(name);
        // The saved delta includes the common 130 ns delay before ADC sampling.
        module->timeOffset = base.at("delta_wave_ns_before_ADC_offset").get<double>() - 130.0;
        module->timeSmear = base.at("sigma_t_ns");
        if (!std::isfinite(module->timeOffset) || !(module->timeSmear >= 0.0 && module->timeSmear <= 1.2))
            throw std::runtime_error("Invalid reference timing values for " + name);
        const auto &saved = policy.at("modules").at(name);
        module->pooled = saved.at("pooled");
        module->splitOffset = saved.value("split_offset", false);
        for (int bin = 0; bin <= kEnergyBins; ++bin) {
            const auto &cell = saved.at("bins").at(binName(bin));
            const double sigma = cell.at("sigma_t_ns");
            const double delta = cell.value("delta_shift_ns", 0.0);
            if (!(sigma >= 0.0 && sigma <= 1.2) || !(std::abs(delta) <= 1.2))
                throw std::runtime_error("Invalid timing bin for " + name);
            module->binSmear[bin] = sigma;
            module->binOffset[bin] = delta;
        }
    }
}

void Digitizer::loadTemplates(const Settings &settings)
{
    std::map<std::string, Json> pedestals;
    for (const auto &row : readJson(settings.pedestals))
        pedestals.emplace(row.at("name").get<std::string>(), row);

    std::unique_ptr<TFile> file(TFile::Open(settings.templates.c_str(), "READ"));
    if (!file || file->IsZombie() || file->TestBit(TFile::kRecovered))
        throw std::runtime_error("Cannot open " + settings.templates.string());
    auto *tree = file->Get<TTree>("templates");
    if (!tree) throw std::runtime_error("Missing waveform template tree");
    TTreeReader reader(tree);
    TTreeReaderValue<int> id(reader, "module_id"), valid(reader, "valid");
    TTreeReaderArray<float> shape(reader, "shape"), spread(reader, "shape_sigma");
    while (reader.Next()) {
        if (!*valid || *id < 1000 || *id >= 1000 + kModules || indexById_[*id - 1000] < 0) continue;
        if (shape.GetSize() != kTemplatePoints || spread.GetSize() != kTemplatePoints)
            throw std::runtime_error("Unexpected waveform template length");
        Template pulse;
        for (int i = 0; i < kTemplatePoints; ++i) {
            if (!std::isfinite(shape[i]) || spread[i] < 0.0f)
                throw std::runtime_error("Invalid waveform template for module " + std::to_string(*id));
            pulse.shape[i] = shape[i];
            pulse.spread[i] = std::isfinite(spread[i]) ? spread[i] : 0.0f;
        }
        if (!shapes_.emplace(*id, pulse).second)
            throw std::runtime_error("Duplicate waveform template for module " + std::to_string(*id));
    }
    if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd || shapes_.empty())
        throw std::runtime_error("Cannot read native waveform templates");

    // Use the average PbWO4 shape and the RMS template spread when a module
    // has no measured template, following the optimized digitizer.
    std::array<double, kTemplatePoints> sum{}, variance{};
    for (const auto &[id, pulse] : shapes_) {
        for (int i = 0; i < kTemplatePoints; ++i) {
            sum[i] += pulse.shape[i];
            variance[i] += pulse.spread[i] * pulse.spread[i];
        }
    }
    Template fallback;
    for (int i = 0; i < kTemplatePoints; ++i) {
        fallback.shape[i] = sum[i] / shapes_.size();
        fallback.spread[i] = std::sqrt(variance[i] / shapes_.size());
    }
    for (const auto &module : modules_) {
        if (!(module.calibration > 0.0)) continue;
        auto [p, inserted] = shapes_.try_emplace(module.detector->id, fallback);
        if (inserted) std::cout << "Using pooled template for " << module.detector->name << '\n';
        auto &pulse = p->second;
        const auto &pedestal = pedestals.at(module.detector->name);
        pulse.pedestal = pedestal.at("ped_mean");
        pulse.pedestalSpread = pedestal.at("ped_mean_sigma");
        pulse.noise = pedestal.at("rms_mean");
        pulse.noiseSpread = pedestal.at("rms_sigma");
        for (auto &sigma : pulse.spread) sigma *= 0.50;
    }
}

void Digitizer::makePulse(const Hit &hit, const Module &module, std::uint64_t eventKey,
                          double timeSmear, double extraOffset, double integralScale,
                          prad2::RawEventData &raw,
                          fdec::WaveAnalyzer &analyzer) const
{
    const auto key = scramble(eventKey + module.detector->id);
    const float energyRandom = gaussian(key, 5400);
    const double energy = hit.energy / module.calibrationRatio +
        module.energySmear * std::sqrt(hit.energy / 1000.0) * energyRandom;
    if (!(energy > 0.0)) return;
    const double targetIntegral = integralScale * energy / module.calibration;
    float first = hit.time;
    first += module.timeOffset + extraOffset + timeSmear * gaussian(key, 5401);
    const double t0 = first + 130.0 + module.detector->time_offset;
    const auto &pulse = shapes_.at(module.detector->id);
    const double pedestal = pulse.pedestal + pulse.pedestalSpread * gaussian(key, 5000);
    const double rms = std::max(0.0, pulse.noise + pulse.noiseSpread * gaussian(key, 5001));
    std::array<double, kSamples> adcShape{}, baseline{};
    auto knot = [&](int index) {
        return pulse.shape[index] + pulse.spread[index] * gaussian(key, index);
    };
    for (int k = 0; k < kSamples; ++k) {
        const double x = (4.0 * k - t0 + 8.0) * 10.0;
        baseline[k] = pedestal + rms * gaussian(key, 5100 + k);
        if (x < 0.0 || x > kTemplatePoints - 1) continue;
        const int i = std::min(int(x), kTemplatePoints - 2);
        adcShape[k] = (1.0 - (x - i)) * knot(i) + (x - i) * knot(i + 1);
    }

    const int channel = raw.nch;
    auto *adc = raw.samples[channel];
    analyzer.SetChannelKey(module.crate, module.slot, module.channel);
    auto analyze = [&](double amplitude) {
        for (int k = 0; k < kSamples; ++k)
            adc[k] = std::lround(std::clamp(baseline[k] + amplitude * adcShape[k], 0.0, 4095.0));
        fdec::WaveResult result{};
        analyzer.Analyze(adc, kSamples, result);
        return result;
    };
    const double peak = *std::max_element(adcShape.begin(), adcShape.end());
    if (!(peak > 0.0) || !(pedestal < 4095.0)) return;
    const double maxAmplitude = (4095.0 - pedestal) / peak;
    const double probe = std::min(512.0, maxAmplitude);
    const double slope = mainIntegral(analyze(probe)) / probe;
    if (!(slope > 0.0)) return;
    double amplitude = std::clamp(targetIntegral / slope, 0.0, maxAmplitude);
    auto result = analyze(amplitude);
    for (int retry = 0; retry < 3; ++retry) {
        const double integral = mainIntegral(result);
        if (integral <= 0.0 || std::abs(integral - targetIntegral) <= 1.0) break;
        const double trial = std::clamp(amplitude * targetIntegral / integral, 0.0, maxAmplitude);
        if (std::abs(trial - amplitude) < 0.001) break;
        amplitude = trial;
        result = analyze(amplitude);
    }
    raw.module_id[channel] = module.detector->id;
    raw.module_type[channel] = prad2::MOD_PbWO4;
    raw.nsamples[channel] = kSamples;
    raw.gain_factor[channel] = 1.0f;
    raw.ped_mean[channel] = result.ped.mean;
    raw.ped_rms[channel] = result.ped.rms;
    raw.ped_nused[channel] = result.ped.nused;
    raw.ped_quality[channel] = result.ped.quality;
    raw.ped_slope[channel] = result.ped.slope;
    raw.npeaks[channel] = std::min(result.npeaks, fdec::MAX_PEAKS);
    for (int k = 0; k < fdec::MAX_PEAKS; ++k) {
        const fdec::Peak peakResult = k < raw.npeaks[channel] ? result.peaks[k] : fdec::Peak{};
        raw.peak_height[channel][k] = peakResult.height;
        raw.peak_time[channel][k] = peakResult.time;
        raw.peak_integral[channel][k] = peakResult.integral;
        raw.peak_quality[channel][k] = peakResult.quality;
    }
    ++raw.nch;
}

void Digitizer::findPulseCorrections(const prad2::RawEventData &raw, fdec::HyCalCluster &cluster,
                              std::array<int, kModules> &bins,
                              std::array<double, kModules> &integralScale) const
{
    cluster.Clear();
    const auto &gains = gains_.GetCorr(raw.event_num);
    for (int j = 0; j < raw.nch; ++j) {
        const auto *module = pipeline_.hycal.module_by_id(raw.module_id[j]);
        const auto cut = pipeline_.hycal_time_cuts.at(module->index);
        const auto gain = gains.ModuleGain(module->id, pipeline_.run_cfg.gain_ref_pmt);
        int best = -1;
        for (int k = 0; k < raw.npeaks[j]; ++k) {
            const float time = raw.peak_time[j][k] - module->time_offset;
            if (!(time > cut.lo && time < cut.hi)) continue;
            if (pipeline_.hycal_cluster_cfg.seed_time_window > 0)
                cluster.AddHit(module->index, module->energize(raw.peak_integral[j][k] * gain), time);
            else if (best < 0 || raw.peak_height[j][k] > raw.peak_height[j][best])
                best = k;
        }
        if (best >= 0)
            cluster.AddHit(module->index, module->energize(raw.peak_integral[j][best] * gain),
                           raw.peak_time[j][best] - module->time_offset);
    }
    cluster.FormClusters();
    std::vector<fdec::HyCalCluster::RecoResult> clusters;
    cluster.ReconstructMatched(clusters);

    std::array<double, kModules> priorities{};
    for (const auto &result : clusters) {
        const auto &hit = result.hit;
        if (hit.center_id <= 1000 || hit.center_id >= 1000 + kModules ||
            !std::isfinite(hit.energy) || hit.energy < 0.0) continue;
        const int bin = std::upper_bound(kEnergyEdges.begin(), kEnergyEdges.end(), hit.energy)
                        - kEnergyEdges.begin() - 1;
        const auto *seed = pipeline_.hycal.module_by_id(hit.center_id);
        const int index = indexById_[hit.center_id - 1000];
        if (!seed || index < 0) continue;
        const int x = std::clamp(int(std::floor(5.0 * (0.5 + (hit.x - seed->x) / seed->size_x))), 0, 4);
        const int y = std::clamp(int(std::floor(5.0 * (0.5 + (hit.y - seed->y) / seed->size_y))), 0, 4);
        // The table stores a response bias, so invert it before generating ADC.
        const double scale = 1.0 / (1.0 + modules_[index].positionResponse[5 * y + x]);
        for (const auto &member : result.cluster->hits) {
            if (member.index < 0 || member.index >= pipeline_.hycal.module_count() || !(member.energy > 0.0)) continue;
            const int id = pipeline_.hycal.module(member.index).id;
            if (id <= 1000 || id >= 1000 + kModules) continue;
            const int index = indexById_[id - 1000];
            if (index < 0) continue;
            const double priority = hit.energy + (id == hit.center_id ? 1.0e10 : 0.0);
            if (bins[index] < 0 || priority > priorities[index]) {
                bins[index] = bin;
                integralScale[index] = scale;
                priorities[index] = priority;
            }
        }
    }
}

void Digitizer::generate(const Event &event, prad2::RawEventData &raw,
                         fdec::WaveAnalyzer &analyzer, fdec::HyCalCluster &cluster,
                         fdec::Fadc250FwAnalyzer &firmware) const
{
    const auto key = scramble(event.inputIndex + 1 + (std::uint64_t(seed_) << 32));
    raw.nch = 0;
    for (const auto &hit : event.hits) {
        const auto &module = modules_[hit.index];
        makePulse(hit, module, key, module.timeSmear, 0.0, 1.0, raw, analyzer);
    }

    // A preliminary cluster determines the timing policy. Reuse the same
    // random numbers if its energy bin changes the waveform timing.
    std::array<int, kModules> bins;
    bins.fill(-1);
    std::array<double, kModules> integralScale;
    integralScale.fill(1.0);
    if (raw.nch) findPulseCorrections(raw, cluster, bins, integralScale);
    for (const auto &hit : event.hits) {
        if (bins[hit.index] < 0) continue;
        const auto &module = modules_[hit.index];
        const int bin = bins[hit.index];
        if (module.binSmear[module.pooled ? kEnergyBins : bin] == module.timeSmear &&
            module.binOffset[module.splitOffset ? bin : kEnergyBins] == 0.0 &&
            integralScale[hit.index] == 1.0) continue;

        raw.nch = 0;
        for (const auto &pulse : event.hits) {
            const auto &m = modules_[pulse.index];
            const int b = bins[pulse.index];
            const double sigma = b < 0 ? m.timeSmear : m.binSmear[m.pooled ? kEnergyBins : b];
            const double delta = b < 0 ? 0.0 : m.binOffset[m.splitOffset ? b : kEnergyBins];
            makePulse(pulse, m, key, sigma, delta, integralScale[pulse.index], raw, analyzer);
        }
        break;
    }

    // The same firmware-mode emulation used by replay_rawdata -p.
    for (int j = 0; j < raw.nch; ++j) {
        fdec::DaqWaveResult result{};
        firmware.Analyze(raw.samples[j], raw.nsamples[j], raw.ped_mean[j], result);
        raw.daq_npeaks[j] = std::min(result.npeaks, fdec::MAX_PEAKS);
        for (int k = 0; k < fdec::MAX_PEAKS; ++k) {
            const fdec::DaqPeak peak = k < raw.daq_npeaks[j] ? result.peaks[k] : fdec::DaqPeak{};
            raw.daq_peak_vp[j][k] = peak.vpeak;
            raw.daq_peak_integral[j][k] = peak.integral;
            raw.daq_peak_time[j][k] = peak.time_ns;
            raw.daq_peak_cross[j][k] = peak.cross_sample;
            raw.daq_peak_pos[j][k] = peak.peak_sample;
            raw.daq_peak_coarse[j][k] = peak.coarse;
            raw.daq_peak_fine[j][k] = peak.fine;
            raw.daq_peak_quality[j][k] = peak.quality;
        }
    }
}

} // namespace hycal_raw
