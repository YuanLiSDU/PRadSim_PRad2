#ifndef HYCAL_RAW_DIGITIZER_H
#define HYCAL_RAW_DIGITIZER_H

#include "EventData.h"
#include "Fadc250FwAnalyzer.h"
#include "PipelineBuilder.h"
#include "PulseTemplateStore.h"
#include "WaveAnalyzer.h"
#include "gain_factor.h"

#include <array>
#include <cstdint>
#include <filesystem>
#include <map>
#include <vector>

namespace hycal_raw {

namespace fs = std::filesystem;
constexpr int kModules = 1728;
constexpr int kSamples = 100;
constexpr int kTemplatePoints = 4081;
constexpr int kEnergyBins = 19;
constexpr std::array<int, kEnergyBins> kEnergyEdges = {
    0, 125, 250, 500, 1000, 1500, 2000, 2500, 3000, 3500,
    4000, 4500, 5000, 5500, 6000, 6500, 7000, 7500, 8000
};

struct Module {
    const fdec::Module *detector = nullptr;
    double calibration = 0.0;
    double calibrationRatio = 1.0;
    double energySmear = 0.0;
    int crate = 0;
    int slot = 0;
    int channel = 0;
    double timeOffset = 0.0;
    double timeSmear = 0.0;
    bool pooled = false;
    bool splitOffset = false;
    std::array<double, 25> positionResponse{};
    std::array<double, kEnergyBins + 1> binSmear{};
    std::array<double, kEnergyBins + 1> binOffset{};
};

struct Hit {
    int index;
    float energy;
    float time;
};

struct Event {
    std::uint64_t inputIndex;
    std::vector<Hit> hits;
};

struct Template {
    std::array<float, kTemplatePoints> shape{};
    std::array<float, kTemplatePoints> spread{};
    double pedestal = 0.0;
    double pedestalSpread = 0.0;
    double noise = 0.0;
    double noiseSpread = 0.0;
};

struct Settings {
    int run;
    int seed;
    fs::path repo;
    fs::path mapping;
    fs::path parameters;
    fs::path templates;
    fs::path pedestals;
    fs::path bowlTable;
};

// Run-level inputs are read once and shared by the output workers.
class Digitizer {
public:
    Digitizer(const Settings &settings, const fs::path &replayDatabase);
    bool usesModule(int index) const;
    const prad2::Pipeline &pipeline() const { return pipeline_; }
    const fdec::PulseTemplateStore &pulseStore() const { return pulseStore_; }

    void generate(const Event &event, prad2::RawEventData &raw,
                  fdec::WaveAnalyzer &analyzer, fdec::HyCalCluster &cluster,
                  fdec::Fadc250FwAnalyzer &firmware) const;

private:
    void loadModules(const Settings &settings);
    void loadTemplates(const Settings &settings);
    void makePulse(const Hit &hit, const Module &module, std::uint64_t eventKey,
                   double timeSmear, double extraOffset, double integralScale,
                   prad2::RawEventData &raw,
                   fdec::WaveAnalyzer &analyzer) const;
    void findPulseCorrections(const prad2::RawEventData &raw, fdec::HyCalCluster &cluster,
                        std::array<int, kModules> &bins,
                        std::array<double, kModules> &integralScale) const;

    int seed_;
    prad2::Pipeline pipeline_;
    fdec::PulseTemplateStore pulseStore_;
    prad2::GainCorrTimeSeries gains_;
    std::array<Module, kModules> modules_{};
    std::array<int, kModules> indexById_{};
    std::map<int, Template> shapes_;
};

} // namespace hycal_raw

#endif
