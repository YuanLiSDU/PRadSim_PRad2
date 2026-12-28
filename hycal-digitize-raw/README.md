# HyCal simulation digitization

`hycal_digitize` reads PRadSim ROOT files, simulates HyCal ADC waveforms, and writes ROOT files in the format produced by `prad2ana_replay_rawdata -p`. It runs on Linux or WSL with a built copy of `prad2evviewer` and the ROOT environment used for that build. The package includes parameter presets and waveform templates for 2.2 GeV and 3.5 GeV.

## Build and run

Activate the ROOT environment for your viewer build. Set `viewer` to the path of the built viewer checkout. Build the digitizer against that checkout before running it.

```bash
source /path/to/root/bin/thisroot.sh
viewer=/path/to/prad2evviewer
cd hycal-digitize-raw
bash build.sh "$viewer"

./hycal_digitize --beam 2.2 --repo "$viewer" \
    --input /path/to/simulation.root \
    --output "$PWD/raw_digitized_2p2" \
    --threads 12 --max-events 10000
```

The input can be a single ROOT file or a directory. ROOT files in a directory tree are read in sorted path order. Keep simulation inputs and digitizer outputs in separate directories. The default tree is `T`. Build PRadSim from a revision that writes `HC.ModuleFirstTime` alongside `HC.ModuleEdep`. The energy and time branches can be named `HC.ModuleEdep` and `HC.ModuleFirstTime`, or `moduleEdep` and `moduleFirstTime`. Each entry contains the deposited energy and first deposition time for 1728 modules in PRadSim order, in MeV and ns respectively. The program accepts float and double branches.

- `--beam` selects the parameter preset.
- `--min-energy-mev` and `--max-energy-mev` filter events by total energy deposited across the modules before digitization.
- `--max-events` limits the number of events written after the energy cut. The default, 0, writes all passing events.
- `--events-per-file` defaults to 5000. Output names follow the pattern `prad_025255.00000_raw.root`.
- `--seed` defaults to 493. With the same input order and seed, changing the thread count leaves the generated event content reproducible.
- `--repo` selects the viewer checkout. If omitted, the program reads the local path recorded by `build.sh` in `viewer_repo.txt`.
- `--parameters DIR` loads a custom parameter set for the selected beam preset.
- `--bowl-table FILE` overrides the waveform response correction table. Use a JSON file containing `{}` to disable this correction.
- Use a new output directory. After a successful run, `summary.json` records the number of events read and written.

## Output and reconstruction

The `events` tree contains 100 valid ADC samples per waveform, along with pedestal values, software pulse peaks, and firmware-emulated peaks. The digitizer generates PbWO₄ channels in the calibrated set. PbGlass, Veto, LMS, and GEM channels are left empty. Event numbering starts at 1 and continues across output files. Events rejected by the energy cut do not consume event numbers. Each event sets the Total Sum trigger bit (256) for standard PRad2 reconstruction. Other non-HyCal fields are zero or empty. The `scalers`, `epics`, and `runinfo` trees retain their standard branches and contain zero entries.

By default, the output contains three fixed-phase RF A TDC hits so that standard reconstruction can calculate `cl_dt_rf`. Use `--no-synthetic-rf` to leave the RF TDC banks empty. Timestamps are zero.

The output directory includes a `replay_database` directory whose entries link to the viewer database, and `waveform_bowl.json`, a copy of the waveform response correction table used for the run. To reconstruct with the same calibration as real data, point the replay program to that viewer's database.

```bash
raw="$PWD/raw_digitized_2p2"
export PRAD2_DATABASE_DIR="$viewer/database"
mkdir -p "${raw}_recon"
"$viewer/build/bin/prad2ana_replay_recon" "$raw" -o "${raw}_recon" -j 8 -m 0
```

## Source files

- `main.cpp` parses the command line, reads the simulation tree, and writes batches of ROOT files in parallel.
- `Digitizer.cpp` loads templates and parameters, generates ADC samples from the templates and pedestal, uses preliminary cluster energy to select timing parameters, and records software and firmware-emulated peaks.
- `Digitizer.h` defines simulated hits, events, per-module parameters, and waveform templates.
