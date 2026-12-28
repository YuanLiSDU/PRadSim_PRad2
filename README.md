## PRad Geant4 Simulation Package

Geant4 simulation package for Jefferson Lab experiment PRad.

### Instructions:
This package is developed with [ROOT](https://root.cern.ch/) and [Geant4](http://geant4.cern.ch/).

The digitization part also depends on the [EVIO](https://coda.jlab.org/drupal/content/event-io-evio) package and [PRadAnalyzer](https://github.com/JeffersonLab/PRadAnalyzer) package.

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
