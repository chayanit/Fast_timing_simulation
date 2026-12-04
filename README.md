# Fast timing simulation: hexagonal scintillator tiles with SiPM readout

Geant4 simulation (`SipmScint`) of the SND@LHC fast timing layer. A charged particle
crosses one or more hexagonal plastic scintillator tiles (EJ-200 or EJ-204). The
scintillation and Cherenkov light is tracked optically to the SiPMs, and for every
event the program writes the detected photons, their arrival times and the light-path
information to a ROOT ntuple.

What can be simulated:

- **Geometry:** one tile, or a honeycomb of planes × rings; adjustable tile size and
  thickness; EJ-200 / EJ-204 per plane.
- **Readout:** a strip of 8 SiPMs on the top face, or one SiPM glued into a pocket
  ("socket") at the centre.
- **Reflectors:** sides wrapped in Teflon, a specular sheet or white paint, with an
  optional thin air film. Top/bottom faces covered by a flat mirror, 3M ESR, aluminium
  or Teflon, in contact or behind an air gap.
- **Optics:** rise and decay times, Birks quenching, measured n(λ), self-absorption and
  re-emission, surface roughness, and the PDE curve of the Hamamatsu S14160-3050HS.
  Every setting can be changed from a macro.
- **Extras:** a tungsten converter in front of the tiles, a scoring plane for shower
  multiplicity, and a photon-arrival map of the tile face.

---

## 1. Requirements

| Package | Version used | Needed for |
|---|---|---|
| Geant4 | 11.4.0, built with Qt/OpenGL and multithreading | the simulation |
| CMake | ≥ 3.16 | building |
| C++ compiler | C++17 | building |
| ROOT | any recent version (`hadd`) | merging the per-thread output files |
| Python 3 + `numpy`, `uproot`, `matplotlib` | — | the scripts in `analysis/` |
| TOFHIR code (`createWaveformsFromNtuple.py`, `DeltaT_timing_resolution.py`) | — | only for the timing step of `analysis/run_Chilean_team_allround.sh` |

Set up the environment before building or running, e.g.

```bash
source /path/to/geant4-install/bin/geant4.sh
source /path/to/root/bin/thisroot.sh
```

## 2. Build

```bash
git clone https://gitlab.cern.ch/schuetha/Fast_timing_simulation.git fast_timing_simulation
cd fast_timing_simulation
mkdir build && cd build
cmake ..
make -j$(nproc)
```

CMake copies `macros/` and `data/` into `build/`, so you can run everything from
inside `build/`. **Re-run `cmake ..` after you add or edit a macro**, otherwise
`build/macros/` keeps the old copy.

## 3. Run

### Interactive (OpenGL viewer)

```bash
cd build
./SipmScint
```

This loads `macros/geometry/single_cell.mac` and `macros/physics/physics_reference.mac`,
initialises the run and opens the viewer with `macros/vis/vis.mac`. Interactive mode
uses a single thread. At the `Idle>` prompt:

```
/gun/particle mu-
/gun/energy 10 GeV
/run/beamOn 10
```

To view a different geometry, change the geometry macro in `SipmScint.cc`
(interactive section) and rebuild.

### Batch (multithreaded)

```bash
cd build
./SipmScint macros/runs/single_cell/batch.mac
hadd -f my_run.root sipm_bar_t*.root      # merge the per-thread files
```

- Batch mode uses up to 16 threads (the number of cores, capped at 16).
- **Output:** each thread writes `sipm_bar_t<N>.root` in the current folder. The next
  run **overwrites** these files, so merge or rename them first.
- **Physics list:** the default is `FTFP_BERT_EMZ` plus optical physics. To use another
  list without recompiling, set `PHYSLIST`:
  `PHYSLIST=FTFP_BERT ./SipmScint macros/...`
- **Reproducibility:** add `/random/setSeeds <a> <b>` to the macro.

### Macro order rules

1. Commands that change geometry and optics must come **before** `/run/initialize`.
   These are `/sipm/det/*`, `/sipm/socket/*`, `/sipm/optics/*`, `/sipm/tungsten/*`,
   `/sipm/map/*` and `/process/optical/*`.
2. `/sipm/gun/*` commands exist only **after** `/run/initialize`.
3. If the same command appears twice, the last value wins. That is why every run macro
   first executes a geometry macro and `physics_reference.mac`, and then overrides
   individual settings.

---

## 4. Macro (configuration) files

All macros are in `macros/`, grouped by role:

```
macros/
├── geometry/   which detector is built (planes, rings, tile thickness, scintillator)
├── physics/    every optical/physics setting with its default value and source
├── vis/        OpenGL visualisation
├── tools/      small helpers (overlap check, quick test, tungsten snippet)
└── runs/       complete, ready-to-run studies (geometry + physics + beam + beamOn)
    ├── single_cell/
    ├── tungsten/
    ├── Chilean_team_hex20/
    └── baseline_strip/
```

The **building blocks** (`geometry/`, `physics/`, `vis/`, `tools/`) are used by the
others through `/control/execute`. The **files in `runs/`** are the ones you pass to
`./SipmScint`. Each macro starts with a header that says what it sets up, how many
events it runs and the exact command to run it.

### 4.1 `geometry/`: detector layout

Each file sets the honeycomb (planes × rings), plane spacing, tile thickness and the
scintillator of every plane. Tile size, reflectors and readout are set in the run
macro.

| File (old name) | Layout | Scintillator | Use |
|---|---|---|---|
| `single_cell.mac` (`config_single.mac`) | 1 plane × 1 cell, 10 mm thick | EJ-204 | debugging, single-tile studies; the base of most run macros |
| `testbeam_2024.mac` (`config_testbeam.mac`) | 3 planes × 7 cells (1 ring), 50 mm spacing, 10 mm thick | P1, P2 EJ-200; P3 EJ-204 | October 2024 test beam |
| `thick_20mm.mac` (`config_thick.mac`) | 3 planes × 7 cells, 60 mm spacing, **20 mm** thick | EJ-204 | thick-tile timing comparison |
| `full_plane.mac` (`config_fullplane.mac`) | 4 planes × 271 cells (9 rings), 50 mm spacing, 10 mm thick | EJ-204 | full SND@HL-LHC plane (**very slow** with optical photons) |

### 4.2 `physics/`: optical properties

| File | Content |
|---|---|
| `physics_reference.mac` | Every optics setting with its **default** value and source: the Cherenkov / Birks / rise-time / decay switches; yield, rise and decay time, Birks kB and attenuation length for EJ-200 and EJ-204; dispersion and self-absorption; face roughness; PDE scale; glue and SiPM-window index; side and face reflectivities; face air gap. Measured alternatives are kept as commented `ALT` lines. Run macros execute this file and then override what they need. |

### 4.3 `vis/` and `tools/`

| File | Content |
|---|---|
| `vis/vis.mac` | OpenGL viewer and volume colours. Tracks are coloured by charge: negative green, positive blue, neutral (photons) red. Only μ± and e± are drawn; to see the optical photons too, for one event, run `/vis/filtering/trajectories/particleFilter-0/active false`. Interactive mode loads it automatically. |
| `tools/check_overlap.mac` | Builds the single cell and runs `/geometry/test/run`. Use it after any geometry change. |
| `tools/quick_run.mac` | 100 events with the geometry already loaded (for an interactive session). |
| `tools/tungsten_enable.mac` | Snippet with every `/sipm/tungsten/*` knob (enable, thickness in X0, gap, margin, X0 in mm). Execute it after a geometry macro and before `/run/initialize`. |

### 4.4 `runs/`: ready-to-run studies

All of these use 10 GeV μ⁻ spread uniformly over the tile face unless stated otherwise.

**`runs/single_cell/`**: one tile, 15 mm side unless noted

| File | Set-up |
|---|---|
| `batch.mac` | 15 mm side, EJ-204, 8-SiPM strip on top, top/bottom ESR. 10 000 events. A grid-scan variant is in the comments. Prints a warning (`Face02`) because ESR is placed in contact with the tile; set `/sipm/det/faceGap` for a foil laid on the tile. |
| `socket_single_muon_3x3_mm2.mac` | 10 mm side, one SiPM in a centre pocket, 4.2 × 3.0 mm package with 3 × 3 mm active area. 250 000 events. |
| `socket_single_muon_4_2x3_mm2.mac` | Same, but with the full 4.2 × 3.0 mm active area. 250 000 events. |
| `photon_map.mac` | Bare EJ-200 tile without SiPMs. Gun default (150 GeV μ⁺) on a 1 mm grid, all grid points fired in each event; records where and when photons reach the top face (`/sipm/map/*`). Input for `analysis/pair_scan.py`. |

**`runs/tungsten/`**: tungsten converter in front of the tiles

| File | Set-up |
|---|---|
| `tungsten_1X0_electrons.mac` | Test-beam honeycomb (`testbeam_2024.mac`), 1 X0 W, 200 GeV e⁻ on a 2 cm² disk. 2000 events. |
| `tungsten_3X0_electrons.mac` | Single cell, 3 X0 W (≈ 10.5 mm), 200 GeV e⁻ on a 2 cm² disk. 2000 events. |
| `tungsten_4_857X0_electrons.mac` | Single cell, 4.857 X0 W (≈ 17 mm), 3 GeV e⁻, scoring plane on (charged multiplicity and transverse positions). 2000 events. |
| `tungsten_single_muon.mac` | Single cell, 3 X0 W, 150 GeV μ⁻. Quick sanity check / visualisation. 200 events. |

**`runs/Chilean_team_hex20/`**: Chilean_team prototype, a 2 cm (corner-to-corner) EJ-204 tile with one 3 × 3 mm SiPM in a centre pocket

| File | Set-up |
|---|---|
| `Chilean_team_hex20_common.mac` | Shared settings (not run on its own): Cherenkov **off**, Birks off, rise and decay on, smooth faces, 80 % flat mirror in contact top/bottom, side R = 0.955, 10 mm side, socket geometry. |
| `Chilean_team_hex20_paint.mac` | Sides: white diffuse paint in optical contact. |
| `Chilean_team_hex20_sheet.mac` | Sides: specular sheet behind a 10 µm air gap. |
| `Chilean_team_hex20_teflon.mac` | Sides: Teflon (PTFE) behind a 10 µm air gap. |
| `Chilean_team_hex20_allpaint.mac` | Paint on **all** faces (R 0.955), no mirror; the top layer has a hole for the SiPM. |
| `Chilean_team_hex20_allmirror.mac` | Flat mirror on **all** faces (R 0.80) behind 10 µm air. |
| `Chilean_team_hex20_allmirror_R0955.mac` | As `allmirror`, with R = 0.955 (same R as the paint). |
| `hex20_paint.mac`, `hex20_sheet.mac`, `hex20_teflon.mac` | First version of the same comparison: Cherenkov **on**, code-default physics, no common file. |

All Chilean_team macros run 10 000 events with fixed seeds. To run one:

```bash
cd build
./SipmScint macros/runs/Chilean_team_hex20/Chilean_team_hex20_paint.mac
hadd -f Chilean_team_hex20_paint.root sipm_bar_t*.root
```

**`runs/baseline_strip/`**: 15 mm EJ-204 tile, 8-SiPM strip without a socket (4.2 × 3.0 mm package, 3 × 3 mm active area)

| File | Set-up |
|---|---|
| `baseline_batch.mac` | Top/bottom 80 % mirror in contact, Teflon sides R 0.955 behind 10 µm air, Cherenkov off, Birks off, rise and decay on, smooth faces. 10 000 events. |

### 4.5 Most-used commands

| Command | Meaning |
|---|---|
| `/sipm/det/numPlanes`, `numRings`, `planeSpacing`, `hexThickness` | honeycomb layout |
| `/sipm/det/planeType <i> EJ200\|EJ204` | scintillator of plane *i* |
| `/sipm/det/hexSide` or `hexFlatToFlat` | tile size (default 15 mm side) |
| `/sipm/det/sideFinish teflon\|sheet\|paint`, `sideReflectivity`, `sideContactGap` | side wrap |
| `/sipm/det/faceReflector flat\|esr\|aluminium\|teflon`, `faceReflectivity`, `faceGap` | top/bottom reflector |
| `/sipm/det/sipmEnable`, `stripActiveSizeX/Y` | SiPM strip |
| `/sipm/socket/enable`, `depth`, `sipmSizeX/Y`, `activeSizeX/Y`, `glueThickness`, `sipmThickness` | single SiPM in a pocket |
| `/sipm/optics/...` | optical properties, see `physics_reference.mac` |
| `/sipm/optics/pdeModel`, `pdeFile data/pde_S14160-3050HS.txt`, `sipmOvervoltage`, `pdeScale` | SiPM PDE |
| `/sipm/tungsten/enable`, `thicknessX0`, `gap`, `margin` | tungsten converter |
| `/sipm/scoring/enable`, `countMultiplicity`, `countTransverse`, `countNeutrals` | scoring plane |
| `/sipm/map/enable`, `binSize`, `timeWindow`, ... | photon arrival map |
| `/sipm/gun/mode fixed\|random\|grid` | impact-point mode (after `/run/initialize`) |
| `/sipm/gun/spotShape full\|disk`, `spotRadius` | random-mode beam spot |
| `/sipm/gun/scope single\|all`, `gridStep`, `eventsPerCell`, `verticesPerEvent` | grid-mode scan |

Inside `./SipmScint`, type `help /sipm/` to see every command with its guidance.

### 4.6 Adding your own study

1. Copy the run macro closest to what you need, e.g.
   `cp macros/runs/Chilean_team_hex20/Chilean_team_hex20_paint.mac macros/runs/my_study.mac`.
2. Change the settings before `/run/initialize` (geometry, optics) and the beam
   after it. Keep the `/control/execute` lines first, so your settings override them.
3. Re-run `cmake ..` in `build/` so the new macro is copied, then
   `./SipmScint macros/runs/my_study.mac`.
4. After a geometry change, check it with `./SipmScint macros/tools/check_overlap.mac`
   (edit it to load your geometry).

---

## 5. Output

Tree `sipm` in `sipm_bar_t<N>.root`, one row per event:

| Columns | Meaning |
|---|---|
| `impactX_mm`, `impactY_mm`, `startZ_mm`, `nPrimaries` | primary vertex |
| `totalPhotons`, `totalDirect`, `totalReflected`, `meanReflections` | detected photons (after PDE), summed over the SiPMs |
| `producedPhotons` | optical photons created in the tiles (re-emissions not counted) |
| `sipm<i>_photons`, `_firstTime_ns`, `_directPhotons`, `_reflectedPhotons`, `_photonTimes_ns`, `_meanWavelength_nm`, `_meanPDE`, ... | per SiPM *i* |
| `scoring*` | scoring plane (only if `/sipm/scoring/enable true`) |
| `map*`, `photon*` | photon arrival map (only if `/sipm/map/enable true`) |

The program does **not** simulate electronics, noise or SiPM time jitter. The TOFHIR
waveform step in `analysis/` adds those.

---

## 6. Analysis scripts (`analysis/`)

Run them from the repository root. Each script explains its arguments in its header.

| Script | Purpose |
|---|---|
| `run_Chilean_team_hex20.sh [SipmScint] [outdir]` | Chilean_team paint / sheet / Teflon study plus variations (R, air gap, roughness, all photons). Each case runs in its own folder. |
| `run_Chilean_team_allround.sh [outdir]` | Chilean_team all-faces paint / mirror study, followed by the TOFHIR waveform + timing step. |
| `make_tofhir_cfg.py` | Writes a TOFHIR config from the template (used by the scripts above). |
| `Chilean_team_hex20_compare.py`, `Chilean_team_allround_compare.py`, `Chilean_team_allround_lightyield.py`, `Chilean_team_produced_photons.py`, `baseline_summary.py` | Summary tables and plots for these studies. |
| `pair_scan.py` | Best positions for a pair of SiPMs, from a `photon_map.mac` run. |

Environment variables used by the scripts:

| Variable | Default | Meaning |
|---|---|---|
| `SIPMSCINT` | `build/SipmScint` | simulation executable |
| `TOFHIR_DIR` | `$HOME/TOFHIR_code` | TOFHIR code (template `cfg/createWaveformsFromNtuple.cfg`) |

Results are written to `results_*/` in the repository root (e.g.
`results_Chilean_team_hex20/`, `results_Chilean_team_hex20_allround/`), which git
ignores. The summary scripts look for these folder names by default; for results made
earlier under other names, pass the folder as an argument.

---

## 7. Repository layout

```
SipmScint.cc        main program (interactive / batch, physics list)
CMakeLists.txt
include/, src/      the simulation classes (table below)
data/               PDE curve of the Hamamatsu S14160-3050HS (for /sipm/optics/pdeFile)
macros/             configuration and run macros (section 4)
analysis/           run pipelines and plotting scripts (section 6)
```

Every class and function has a short comment saying what it does. Where to look:

| Class / file | Role |
|---|---|
| `SipmBarDetectorConstruction` | Builds tiles, SiPMs, wraps, mirrors, tungsten and scoring plane; materials and optical properties; attaches the sensitive detectors. |
| `SipmBarDetectorMessenger` | Commands `/sipm/det/`, `/sipm/socket/`, `/sipm/map/`, `/sipm/tungsten/`, `/sipm/scoring/`. |
| `SipmBarOpticsMessenger` | Commands `/sipm/optics/` (scintillator, PDE and reflector parameters). |
| `SipmReflectors` | Reflector surface models: flat, Lambertian, Teflon (PTFE), ESR, aluminium. |
| `SipmFilmBoundary` | Boundary process for the thin air film of the near-contact side wrap (`/sipm/det/sideContactGap`). |
| `SipmPde` | SiPM photon detection efficiency vs wavelength (datasheet curve, file, overvoltage). |
| `SipmBarPrimaryGeneratorAction` + `...Messenger` | Particle gun and `/sipm/gun/` commands (fixed, random, grid). |
| `SipmBarSiPMSD`, `SipmBarSiPMHit` | Detected photons per SiPM: counts, times, direct/reflected, first-N photons. |
| `SipmBarPhotonMapSD`, `SipmBarPhotonMapHit` | Photon arrival map of the top face. |
| `SipmBarScoringPlaneSD`, `SipmBarScoringPlaneHit` | Tracks crossing the plane behind the tungsten. |
| `SipmBarSteppingAction` | Per-event bookkeeping: reflections, scatters, photons produced, tile entry times. |
| `SipmBarEventAction` | Fills one ntuple row per event. |
| `SipmBarRunAction` | Books the ntuple and histograms, writes the ROOT file. |
| `SipmBarActionInitialization` | Creates the user actions (master and worker threads). |
| `SipmBarProgress.hh` | Progress bar for batch runs. |
