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
coordinates; existing ROOT files retain their original frame. The supplied
beam-on-target macro and the default point-gun position have been translated.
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
remain available. The standalone legacy `PRadRec` program retains its separate
reconstruction geometry and is not updated by this geometry merge.

### ROOT position coordinates

All written position Z values are relative to the actual target center:
`z_output = z_world - z_target`. This includes detector `Z`, `Zout`,
vertex `VZ`, generator `GUN.Z`, and optional tracking `TR.Z`. Units remain mm;
X/Y, momenta, energy and time are unchanged. The tree user-info entry
`PositionZFrame` identifies this convention. Existing ROOT files are unchanged.

Geometry and gun-position commands still use the global configuration frame.
For the default X17 geometry, the HyCal front is therefore at 7506.464 mm in
target-relative output, while its configured global position is 6225.522 mm.
The output origin follows `/pradsim/det/z/target` overrides automatically.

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
