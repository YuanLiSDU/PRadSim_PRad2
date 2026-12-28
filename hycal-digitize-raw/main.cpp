#include "Digitizer.h"

#include "EventData_io.h"
#include "RfTime.h"
#include "TdcDecoder.h"
#include "TBranch.h"
#include "TFile.h"
#include "TLeaf.h"
#include "TROOT.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>

using namespace hycal_raw;
using Json = nlohmann::json;

namespace {

struct Options {
    fs::path input, output, repo, parameters, bowlTable;
    std::string beam, tree = "T";
    int threads = 4;
    int seed = 493;
    std::size_t limit = 0;
    std::size_t eventsPerFile = 5000;
    double minEnergy = 0.0;
    double maxEnergy = std::numeric_limits<double>::infinity();
    bool syntheticRf = true;
};

struct InputFields {
    std::string energy, time;
    std::string energyType, timeType;
};

void usage()
{
    std::cout << R"(Usage: hycal_digitize --beam 2.2|3.5 --input FILE_OR_DIR --output NEW_DIR [options]
  --threads N              Number of parallel output workers (default 4)
  --max-events N           Maximum events written after the energy cut (0 = all)
  --min-energy-mev E       Lower limit on total simulated energy deposition
  --max-energy-mev E       Upper limit on total simulated energy deposition
  --events-per-file N      Maximum entries in each output ROOT (default 5000)
  --seed N                 Random seed (default 493)
  --tree NAME              Simulation TTree name (default T)
  --repo DIR               Override the prad2evviewer directory used at build time
  --parameters DIR         Override the beam preset parameter directory
  --bowl-table FILE        Override best_bowl.json (use {} as the control table)
  --synthetic-rf           Write fixed RF-A words (default)
  --no-synthetic-rf        Leave the RF TDC banks empty
)";
}

long long integer(const std::string &value)
{
    std::size_t end = 0;
    const long long result = std::stoll(value, &end);
    if (end != value.size() || result < 0)
        throw std::runtime_error("Expected a nonnegative integer: " + value);
    return result;
}

int countOption(const std::string &value)
{
    const auto count = integer(value);
    if (count > std::numeric_limits<int>::max())
        throw std::runtime_error("Integer is too large: " + value);
    return static_cast<int>(count);
}

double energyOption(const std::string &value)
{
    std::size_t end = 0;
    const double result = std::stod(value, &end);
    if (end != value.size() || !std::isfinite(result) || result < 0.0)
        throw std::runtime_error("Expected a nonnegative energy in MeV: " + value);
    return result;
}

Options parse(int argc, char **argv)
{
    Options options;
    for (int i = 1; i < argc; ++i) {
        const std::string flag = argv[i];
        if (flag == "--synthetic-rf") {
            options.syntheticRf = true;
            continue;
        }
        if (flag == "--no-synthetic-rf") {
            options.syntheticRf = false;
            continue;
        }
        if (++i == argc) throw std::runtime_error("Value missing for " + flag);
        const std::string value = argv[i];
        if (flag == "--beam") options.beam = value;
        else if (flag == "--input") options.input = value;
        else if (flag == "--output") options.output = value;
        else if (flag == "--repo") options.repo = value;
        else if (flag == "--parameters") options.parameters = value;
        else if (flag == "--bowl-table") options.bowlTable = value;
        else if (flag == "--tree") options.tree = value;
        else if (flag == "--threads") options.threads = countOption(value);
        else if (flag == "--seed") options.seed = countOption(value);
        else if (flag == "--max-events") options.limit = integer(value);
        else if (flag == "--events-per-file") options.eventsPerFile = countOption(value);
        else if (flag == "--min-energy-mev") options.minEnergy = energyOption(value);
        else if (flag == "--max-energy-mev") options.maxEnergy = energyOption(value);
        else throw std::runtime_error("Unknown option " + flag);
    }
    if ((options.beam != "2.2" && options.beam != "3.5") || options.input.empty() ||
        options.output.empty() || options.threads < 1 || options.eventsPerFile == 0 ||
        options.minEnergy > options.maxEnergy)
        throw std::runtime_error("Check --beam, --input, --output, and the event and energy limits. See --help.");
    return options;
}

std::unique_ptr<TFile> openRoot(const fs::path &path, const char *mode)
{
    std::unique_ptr<TFile> file(TFile::Open(path.c_str(), mode));
    if (!file || file->IsZombie() || file->TestBit(TFile::kRecovered))
        throw std::runtime_error("Cannot open ROOT file " + path.string());
    return file;
}

std::vector<fs::path> inputFiles(const fs::path &input)
{
    if (fs::is_regular_file(input)) return {input};
    std::vector<fs::path> paths;
    for (const auto &file : fs::recursive_directory_iterator(input)) {
        if (file.is_regular_file() && file.path().extension() == ".root")
            paths.push_back(file.path());
    }
    std::sort(paths.begin(), paths.end());
    if (paths.empty()) throw std::runtime_error("No ROOT input files in " + input.string());
    return paths;
}

// Accept the PRadSim names and the lower-case names used by standalone files.
InputFields getFields(TTree &tree)
{
    auto find = [&](std::initializer_list<const char *> names) -> TLeaf * {
        for (const char *name : names) {
            if (auto *leaf = tree.GetLeaf(name)) return leaf;
        }
        throw std::runtime_error("Missing branch " + std::string(*names.begin()));
    };
    auto *energy = find({"HC.ModuleEdep", "moduleEdep", "ModuleEdep"});
    auto *time = find({"HC.ModuleFirstTime", "moduleFirstTime", "ModuleFirstTime"});
    auto elementType = [](TLeaf *leaf) {
        std::string type = leaf->GetBranch()->GetClassName();
        if (type == "vector<float>" || type == "std::vector<float>") return std::string("Float_t");
        if (type == "vector<double>" || type == "std::vector<double>") return std::string("Double_t");
        return std::string(leaf->GetTypeName());
    };
    return {energy->GetBranch()->GetName(), time->GetBranch()->GetName(),
            elementType(energy), elementType(time)};
}

template<class Energy, class Time, class Consumer>
void readEvents(TTree &tree, const InputFields &fields, const Digitizer &digitizer,
                const Options &options, std::uint64_t &read, std::uint64_t &written, Consumer consume)
{
    TTreeReader reader(&tree);
    TTreeReaderArray<Energy> energy(reader, fields.energy.c_str());
    TTreeReaderArray<Time> time(reader, fields.time.c_str());
    for (Long64_t entry = 0; entry < tree.GetEntries(); ++entry) {
        if (options.limit && written == options.limit) break;
        if (!reader.Next() || energy.GetSize() != kModules || time.GetSize() != kModules)
            throw std::runtime_error("Expected arrays of 1728 MC modules at entry " + std::to_string(entry));
        Event event{read++, {}};
        double totalEnergy = 0.0;
        for (int i = 0; i < kModules; ++i) {
            const double deposit = energy[i];
            if (!std::isfinite(deposit) || deposit < 0.0 || deposit > std::numeric_limits<float>::max())
                throw std::runtime_error("Invalid deposited energy at entry " + std::to_string(entry));
            totalEnergy += deposit;
        }
        if (totalEnergy < options.minEnergy || totalEnergy > options.maxEnergy) continue;
        for (int i = 0; i < kModules; ++i) {
            if (!digitizer.usesModule(i) || energy[i] == 0.0) continue;
            const double firstTime = time[i];
            if (!std::isfinite(firstTime) || firstTime < 0.0 || firstTime > std::numeric_limits<float>::max())
                throw std::runtime_error("Invalid first time at entry " + std::to_string(entry));
            event.hits.push_back({i, float(energy[i]), float(firstTime)});
        }
        ++written;
        consume(std::move(event));
    }
}

void prepareReplayDatabase(const Settings &settings, const fs::path &directory)
{
    fs::create_directories(directory);
    for (const auto &entry : fs::directory_iterator(settings.repo / "database"))
        fs::create_symlink(entry.path(), directory / entry.path().filename());
}

std::string outputName(int run, std::size_t part)
{
    std::ostringstream name;
    name << "prad_" << std::setfill('0') << std::setw(6) << run
         << '.' << std::setw(5) << part << "_raw.root";
    return name.str();
}

void writeSideTrees(TFile &file)
{
    TTree scalers("scalers", "PRad2 DSC2 scaler readouts");
    TTree epics("epics", "PRad2 EPICS slow control");
    TTree runinfo("runinfo", "PRad2 control events / DAQ config");
    auto scaler = std::make_unique<prad2::RawScalerData>();
    auto epicsRow = std::make_unique<prad2::RawEpicsData>();
    auto runinfoRow = std::make_unique<prad2::RawRunInfo>();
    prad2::SetScalerWriteBranches(&scalers, *scaler);
    prad2::SetEpicsWriteBranches(&epics, *epicsRow);
    prad2::SetRunInfoWriteBranches(&runinfo, *runinfoRow);
    for (auto *tree : {&scalers, &epics, &runinfo}) {
        file.cd();
        if (tree->Write() <= 0) throw std::runtime_error("Cannot write side tree");
        tree->SetDirectory(nullptr);
    }
}

void writeRaw(const fs::path &path, const std::vector<Event> &batch, std::size_t begin, std::size_t end,
              std::uint64_t firstEventNumber, const Digitizer &digitizer, bool syntheticRf)
{
    auto temporary = path;
    temporary += ".part";
    try {
        auto file = openRoot(temporary, "CREATE");
        TTree tree("events", "PRad2 raw events");
        auto raw = std::make_unique<prad2::RawEventData>();
        prad2::SetRawWriteBranches(&tree, *raw, true);
        const auto &pipe = digitizer.pipeline();
        fdec::WaveAnalyzer analyzer(pipe.daq_cfg.wave_cfg);
        analyzer.SetTemplateStore(&digitizer.pulseStore());
        fdec::Fadc250FwAnalyzer firmware(pipe.daq_cfg.fadc250_fw);
        fdec::HyCalCluster cluster(pipe.hycal);
        cluster.SetConfig(pipe.hycal_cluster_cfg);
        cluster.SetProfile(pipe.hycal_profile);
        raw->trigger_bits = prad2::TBIT_sum;
        if (syntheticRf) {
            raw->tdc_roc_tags = {tdc::RF_ROC_TAG};
            for (int pulse = 1; pulse <= 3; ++pulse) {
                const auto count = std::lround(pulse * prad2::RF_DIV_NS / tdc::TDC_LSB_NS);
                raw->tdc_words.push_back((std::uint32_t(tdc::RF_SLOT) << 27) |
                                         (std::uint32_t(tdc::RF_CH_A) << 19) | std::uint32_t(count));
            }
            raw->tdc_nwords = {static_cast<std::uint32_t>(raw->tdc_words.size())};
        }
        for (std::size_t i = begin; i < end; ++i) {
            const auto eventNumber = firstEventNumber + (i - begin);
            if (eventNumber > std::uint64_t(std::numeric_limits<int>::max()))
                throw std::runtime_error("Synthetic event number exceeds the raw schema");
            raw->event_num = static_cast<int>(eventNumber);
            digitizer.generate(batch[i], *raw, analyzer, cluster, firmware);
            if (tree.Fill() < 0) throw std::runtime_error("Cannot fill raw event");
        }
        file->cd();
        if (tree.Write() <= 0) throw std::runtime_error("Cannot write raw events");
        tree.SetDirectory(nullptr);
        writeSideTrees(*file);
        file->Close();
        if (file->TestBit(TFile::kWriteError)) throw std::runtime_error("ROOT write failed");
        fs::rename(temporary, path);
    } catch (...) {
        std::error_code ignored;
        fs::remove(temporary, ignored);
        throw;
    }
}

int run(Options options)
{
    ROOT::EnableThreadSafety();
    const auto package = fs::read_symlink("/proc/self/exe").parent_path();
    if (options.repo.empty()) {
        std::ifstream location(package / "viewer_repo.txt");
        std::string path;
        if (!std::getline(location, path) || path.empty())
            throw std::runtime_error("Cannot locate prad2evviewer. Specify --repo.");
        options.repo = path;
    }
    options.repo = fs::canonical(options.repo);
    const auto inputs = inputFiles(fs::canonical(options.input));
    const std::string preset = options.beam == "2.2" ? "2p2GeV" : "3p5GeV";
    const auto data = package / "data";
    const auto parameters = options.parameters.empty() ? data / preset : fs::absolute(options.parameters);
    const auto bowl = options.bowlTable.empty() ? parameters / "best_bowl.json" : fs::absolute(options.bowlTable);
    const Settings settings{options.beam == "2.2" ? 25255 : 24692, options.seed,
                            options.repo, data / "mc_mapping.json", parameters,
                            data / preset / "templates.root", data / "pedestal.json", bowl};
    if (!fs::create_directories(options.output))
        throw std::runtime_error("Choose a new output directory " + options.output.string());
    const auto database = fs::absolute(options.output / "replay_database");
    prepareReplayDatabase(settings, database);
    fs::copy_file(bowl, options.output / "waveform_bowl.json");
    fs::copy_file(settings.mapping, options.output / "mc_mapping.json");
    const Digitizer digitizer(settings, database);

    // Buffer one group of shards so each ROOT file has its own writer.
    // Shard boundaries and random seeds do not depend on thread count.
    const std::size_t batchSize = options.eventsPerFile * std::min(options.threads, 24);
    std::vector<Event> batch;
    batch.reserve(batchSize);
    std::uint64_t read = 0, written = 0;
    std::size_t nextFile = 0;
    auto flush = [&]() {
        if (batch.empty()) return;
        const int parts = (batch.size() + options.eventsPerFile - 1) / options.eventsPerFile;
        std::exception_ptr failure;
        #pragma omp parallel for num_threads(options.threads) schedule(dynamic)
        for (int part = 0; part < parts; ++part) {
            const auto path = options.output / outputName(settings.run, nextFile + part);
            try {
                const std::size_t begin = part * options.eventsPerFile;
                const std::size_t end = std::min(begin + options.eventsPerFile, batch.size());
                const std::uint64_t firstEventNumber = written - batch.size() + begin + 1;
                writeRaw(path, batch, begin, end, firstEventNumber, digitizer, options.syntheticRf);
            } catch (...) {
                #pragma omp critical
                {
                    if (!failure) failure = std::current_exception();
                }
            }
        }
        if (failure) std::rethrow_exception(failure);
        nextFile += parts;
        batch.clear();
        std::cout << "Read " << read << ", wrote " << written << " events in " << nextFile
                  << " raw files" << std::endl;
    };
    auto consume = [&](Event event) {
        batch.push_back(std::move(event));
        if (batch.size() == batchSize) flush();
    };

    for (const auto &path : inputs) {
        if (options.limit && written >= options.limit) break;
        try {
            auto input = openRoot(path, "READ");
            auto *tree = input->Get<TTree>(options.tree.c_str());
            if (!tree) throw std::runtime_error("Missing TTree " + options.tree);
            const auto field = getFields(*tree);
            if (field.energyType == "Float_t" && field.timeType == "Float_t")
                readEvents<float, float>(*tree, field, digitizer, options, read, written, consume);
            else if (field.energyType == "Double_t" && field.timeType == "Double_t")
                readEvents<double, double>(*tree, field, digitizer, options, read, written, consume);
            else if (field.energyType == "Float_t" && field.timeType == "Double_t")
                readEvents<float, double>(*tree, field, digitizer, options, read, written, consume);
            else if (field.energyType == "Double_t" && field.timeType == "Float_t")
                readEvents<double, float>(*tree, field, digitizer, options, read, written, consume);
            else throw std::runtime_error("Energy and time arrays must be Float_t or Double_t");
        } catch (const std::exception &error) {
            throw std::runtime_error(path.string() + ": " + error.what());
        }
    }
    flush();
    std::ofstream summary(options.output / "summary.json");
    summary << Json{{"status", "complete"}, {"beam_GeV", options.beam}, {"reference_run", settings.run},
                    {"seed", settings.seed}, {"read_entries", read}, {"written_entries", written},
                    {"raw_files", nextFile}, {"synthetic_rf", options.syntheticRf}, {"input", options.input.string()},
                    {"first_event_number", written ? 1 : 0}, {"last_event_number", written},
                    {"trigger_bits", prad2::TBIT_sum},
                    {"parameter_directory", settings.parameters.string()},
                    {"waveform_bowl_table", bowl.string()},
                    {"module_order", "original G/W order; W1 at MC index 576"},
                    {"module_position_frame", "left-handed XY"},
                    {"min_total_module_edep_MeV", options.minEnergy},
                    {"max_total_module_edep_MeV", std::isfinite(options.maxEnergy) ? Json(options.maxEnergy) : Json(nullptr)}
                    }.dump(2) << '\n';
    summary.close();
    if (!summary) throw std::runtime_error("Could not write summary.json");
    std::cout << "Done " << options.output << " (" << written << " events)\n";
    return 0;
}

} // namespace

int main(int argc, char **argv)
{
    if (argc == 1 || (argc == 2 && std::string(argv[1]) == "--help")) {
        usage();
        return argc == 1 ? 2 : 0;
    }
    try {
        return run(parse(argc, argv));
    } catch (const std::exception &error) {
        std::cerr << "hycal_digitize: " << error.what() << '\n';
        return 1;
    }
}
