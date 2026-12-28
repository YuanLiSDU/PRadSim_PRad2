## PRad Geant4 Simulation Package

Geant4 simulation package for Jefferson Lab experiment PRad.

### Instructions:
This package is developed with [ROOT](https://root.cern.ch/) and [Geant4](http://geant4.cern.ch/).

The digitization part also depends on the [EVIO](https://coda.jlab.org/drupal/content/event-io-evio) package and [PRadAnalyzer](https://github.com/JeffersonLab/PRadAnalyzer) package.

### Geometry configurations

Run from the repository root so the `database/` paths resolve:

```sh
./build/PRadSim run_prad2.mac
./build/PRadSim run_x17.mac
./build/PRadSim run_prad2_bot.mac
./build/PRadSim run_x17_bot.mac
```

The coordinate origin is the PRad2 target center. Both modes use the same fixed
GEM, HyCal and vacuum-window survey coordinates:

| Component | Default z (mm) |
| --- | ---: |
| PRad2 target | 0 |
| X17 target | -1280.942 |
| GEM 0 / GEM 1 | 5407 / 5807 |
| HyCal PbWO4 front surface | 6225.522 |
| Vacuum tank downstream end | 5125 |

The X17 target position is derived from the fixed HyCal front surface minus
the original X17 target-to-HyCal distance of 7506.464 mm.

Existing survey coordinates convert as `z_new = z_old + 2911 mm`. Apply this
translation to custom gun positions, geometry-position commands and analysis
coordinates; existing ROOT files retain their original frame. The cosmic-ray
source center has been translated to z = 6.5 m. The supplied beam-on-target
macros and the default point gun start at global z = -2000 mm, upstream of both
default target positions. Explicit `/pradsim/gun/pos` settings override this default;
keep the gun upstream when overriding the target position.
Moving `/pradsim/det/z/target` does not move the downstream apparatus. Explicit
GEM/HyCal position commands still override their respective positions, and the
HyCal response receives the actual crystal-front coordinate.

Select the geometry in the macro before all other detector commands:

```text
/pradsim/det/config prad2
```

Choices are `prad2` (alias `prad`), `x17`, `drad`, and `test`. Selection resets
all detector parameters to that mode's defaults. The macro overrides the
initial `--conf` selection. All detector commands are restricted to the state
before `/run/initialize`; no live geometry switching is supported.

Each of the four `run_*.mac` examples documents every project detector command,
its choices/units and mode restrictions, plus generator and event settings.
The ordinary examples use `file` input; replace `output/prad2_events.dat` or
`output/x17_events.dat` with an existing PRad-format event file. The `_bot`
examples use a `point` electron beam incident on the target.
They start with 100 events; edit `/run/beamOn` for larger samples. The X17
ordinary example is a transport example, not an X17 signal generator.

The following commands require the **current** detector config to be `x17`:

```text
/pradsim/det/tube CFRPTube_PRadWin
/pradsim/det/shielding false
```

Tube choices are `CFRPTube_PRadWin` (default), `CFRPTube`, and `HeBag`.
The X17 target chamber extends to the fixed vacuum tank; its downstream tube
and optional GEM shielding follow the X17 implementation. The PRad2
scintillators and housing are built only in `prad` mode. Target material,
radius and length remain configurable; `x17_geometry.mac` demonstrates a
1 micrometer tantalum target. PRad2 keeps its aluminum pipe and small window.
PRad2 target-area scintillator recording is controlled by
`/pradsim/det/sensitive/scintillator true|false` (default `true`); disabling
recording leaves the scintillator geometry in place. This option is rejected
in other modes.

This stage selects geometry only: X17 uses the existing PRad event generator.
X17 three-particle file input will be merged separately. `drad` and `test`
remain available. Legacy `PRadRec` uses a configurable target-relative HyCal
front position, described below.

### ROOT position coordinates

Simulation positions are written in a left-handed, target-centered frame (mm):

```text
X_output = -X_Geant4
Y_output =  Y_Geant4
Z_output =  Z_Geant4 - Z_target_center
```

This applies to detector hit positions, `Xout/Yout/Zout`, vertex `VX/VY/VZ`,
`GUN.X/Y/Z`, and optional `TR.X/Y/Z`. Geometry, transport and macro inputs stay
in Geant4's right-handed global frame. Energy, time, momentum magnitude and
angles are unchanged; `Theta/Phi` still describe the Geant4 momentum direction.
If a left-handed azimuth is needed, use `atan2(sin(Phi), -cos(Phi))`.

The origin is read from the actual target container, including target-position
overrides. X17's HyCal crystal front is at 7506.464 mm in output, while its
global geometry Z remains 6225.522 mm. Tree user info `PositionFrame` records
the position convention; `PositionZFrame` retains the Z-origin description.
Existing ROOT files are not rewritten.

### Module order and digitizers

`HC.ModuleEdep`, `HC.ModuleTrackL`, `HC.ModuleFirstTime`, and detector IDs retain
the original order in `database/hycal_module.txt`: 576 PbGlass modules followed
by 1152 PbWO4 modules. Coordinate reflection never permutes those arrays.
W1 is MC index 576 at output `(X,Y)=(-342.705,+342.375)` mm; W34 is index 609
at `(+342.705,+342.375)` mm. G1 is index 0 at `(-543.435,+562.575)` mm.

Both digitizers preserve these names/indices and use left-handed module XY
without another reflection. Legacy `PRadDig` loads and validates the explicit
module order. `hycal-digitize-raw` uses the generated mapping; check or rebuild it
from the simulation database with:

```sh
python3 database/generate_hycal_mapping.py --check
python3 database/generate_hycal_mapping.py
```

The old waveform mapping renamed W1 to W34 across the horizontal axis. Re-run
waveform digitization to correct previously produced raw files; reflecting
position fields alone does not fix their channel assignments. Input energy/time
arrays from older simulation files remain usable because their order did not change.

Legacy EVIO does not carry the simulation target position. When running
`PRadRec`, set its target-relative PbWO4 front Z explicitly if the default
PRad2 distance is not appropriate:

```sh
./build/PRadRec --hycal-z=6225.522 --mc-nonlinearity=0 /path/to/prad2.evio
./build/PRadRec --hycal-z=7506.464 --mc-nonlinearity=0 /path/to/x17.evio
```

Its reconstructed X/Y already use the left-handed module coordinates. The
examples disable the optional MC nonlinearity tables, which are absent from
this checkout. Omit that flag to apply a supplied table; missing tables now
produce an error rather than an empty output reported as success. Module
calibration from `config/hycal.conf` remains enabled; its variable syntax is
`${...}`, as required by the linked PRadAnalyzer library.

### HyCal waveform digitization

The [HyCal waveform digitizer](hycal-digitize-raw/README.md) converts
PRadSim events to PRad2 raw ROOT files with simulated ADC samples. Build it
against a separate `prad2evviewer` checkout. The existing EVIO digitization
program is available in `digitization/`.

### Authors:
Chao Peng, Mexime Levillain, Chao Gu

### Acknowledge:
* [A. Gramolin](https://github.com/gramolin) for [ESEPP](https://github.com/gramolin/esepp) and moller event generator.
* M. Meziane for his radiative correction codes.
* Authors of [ROOT](https://root.cern.ch/).
* Authors of [Geant4](http://geant4.cern.ch/).
* Authors of [EVIO](https://coda.jlab.org/drupal/content/event-io-evio).
