# MuoTomoG4

Geant4 simulation of muon scattering tomography, with Python scripts for
reconstruction and imaging. There are two targets: a small concrete test block,
and a VSC-24 spent-fuel dry cask.

## The idea

Cosmic-ray muons reach the ground at a rate of about one per cm² per minute,
with energies of a few GeV. In matter they scatter off the nuclei
through many small Coulomb deflections. The net deflection is roughly Gaussian.
Its width depends on the material: it grows with the atomic number and
density, and shrinks as the muon momentum rises (Highland formula). Lead
scatters a muon far more than concrete or water does.

So if you track each muon before and after it passes through an object, the
change in direction tells you what it went through. Repeat this for many
thousands of muons and you get a picture of where the dense, high-Z material
is. Nothing radioactive is needed, and the method works through metres of
shielding, which is why it is studied for checking spent-fuel casks.

## Detector

The tracker has four planes, two above the object and two below. Each plane is
two layers of plastic scintillator bars, one measuring x and one measuring y.
The two upper planes give the incoming track, and the two lower planes give the
outgoing track.

Two bar shapes are compared:

- **rectangular** bars, 1 × 1 cm. A muon usually hits one bar per layer, so
  the position is only known to about the bar width.
- **triangular** bars, 2 cm base, placed with the apex alternately up and down.
  A muon always crosses two neighbouring bars, and the ratio of their signals
  gives the position inside the bar. This roughly halves the position error
  (about 2.4 mm down to 1.2 mm).

## From hits to an image

1. **Digitise.** Convert the energy deposited in each bar into photoelectrons
   (Poisson). A bar counts as hit at 3 p.e. or more.
2. **Cluster.** Merge neighbouring hit bars and take the signal-weighted mean
   position. If a layer has extra clusters (usually delta electrons), keep the
   combination that lies closest to a straight line.
3. **Fit tracks.** Fit one straight line through the two top planes and one
   through the two bottom planes.
4. **Scattering angle and PoCA.** Find the angle between the two lines and the
   point of closest approach (PoCA) between them. As a simple approximation, the
   whole scatter is assumed to happen at that point.
5. **Image.** Two methods:
   - **PoCA:** average θ² over the PoCA points in each voxel. It is fast and
     simple, but blurred.
   - **ML-EM:** model each muon's path through the voxels with GMTE, its most
     likely path given the entry and exit states. Then fit a scattering density
     λ for every voxel by maximum likelihood. It is slower, but its values
     relate to the actual material.

The study is split into parts, and each part changes one thing:

- **Part 1:** rectangular bars and PoCA.
- **Part 2:** triangular bars and PoCA.
- **Part 3a:** triangular bars and ML-EM.

Every part uses the same muons (same seeds), so the differences come from the
detector or the method and not from statistics.

## Targets

**Block.** A 40 × 40 × 20 cm concrete block holding four 10 cm cubes: lead,
iron, water and air. The tracker is 60 × 60 cm.

**Cask.** A VSC-24 cask after Ughade & Chatzidakis (arXiv:2505.04821):

- a concrete shield and a steel canister;
- 24 solid-lead assemblies, 21 × 21 × 361 cm;
- 4 × 4 m trackers, 6 m apart.

Four loadings are simulated:

- `full`;
- `column`: one column removed;
- `one`: one assembly removed;
- `half`: half of one assembly removed.

The test asks whether the image can show the missing material.

## Building

You need Geant4 11 (with its data files), CMake, and Python 3 with numpy,
pandas and matplotlib. EcoMug, the cosmic-muon generator, is included in
`external/EcoMug`.

```bash
mkdir build && cd build
cmake ..          # with conda Geant4: cmake .. -DCMAKE_PREFIX_PATH=$CONDA_PREFIX
make -j4
```

Run everything from inside `build/`. CMake copies the macros and run scripts
there.

## Running

Check that the build works (2000 muons, a few seconds):

```bash
./muotomo quick_test.mac
```

Running `./muotomo` with no argument opens the Geant4 viewer.

### Block

```bash
A=../analysis

# Part 1 - rectangular bars
./muotomo calib.mac                    # calibration run, no target
./run_imaging.sh part1_1h rect         # 1 hour of muons in 4 chunks
python3 $A/reconstruct.py calib
python3 $A/reconstruct.py part1_1h
python3 $A/analyse.py 1 calib part1_1h "rectangular bars"

# Part 2 - triangular bars
./muotomo calib_tri.mac
./run_imaging.sh part2_1h tri
python3 $A/reconstruct.py calib_tri
python3 $A/reconstruct.py part2_1h
python3 $A/analyse.py 2 calib_tri part2_1h "triangular bars"

# Part 3a - ML-EM on the Part 2 data
python3 $A/mlem.py part3a part2_1h calib_tri gmte

# compare all parts
python3 $A/compare.py 1 2 3a
```

Plots and tables are written to `build/results/`.

Note: the block results in `example_results/` were made with a 0.6 m
generation plane. If your numbers don't match, add these two lines to the block
macros and to `run_imaging.sh` before `/run/initialize`:

```
/muo/ecomug/skySize 0.6 m
/muo/ecomug/height 0.56 m
```

### Cask

The whole cask study runs with one script. It does the calibrations, all
loadings with both bar types, the reconstruction and the analysis:

```bash
N_TOTAL=100000 ./run_cask_all.sh             # quick, about 25 min
N_TOTAL=1000000 JOBS=8 ./run_cask_all.sh     # full statistics, 8 cores
```

To use a 10 GeV/c muon beam instead of cosmic muons:

```bash
SOURCE=gun GUN_P=10 N_TOTAL=1000000 JOBS=8 ./run_cask_all.sh
```

The summary is written to `results/cask_summary.txt`, or to
`results/cask_gun10_summary.txt` for the beam run.

A single run can be started with
`./run_cask.sh <name> <rect|tri> <full|column|one|half>`.

### Useful macro commands

```
/muo/det/scene block|cask
/muo/det/barShape rect|tri
/muo/det/target 0|1                # 0 = no target, for calibration
/muo/det/caskLoading full|column|one|half
/muo/source/type ecomug|gun
/muo/gun/momentum 10 GeV
/muo/ecomug/seed 2026
/muo/output/file myrun
```

Each run writes `myrun_events.csv`, `myrun_hits.csv`, `myrun_geometry.csv` and
`myrun_info.csv`. `reconstruct.py` adds `myrun_reco.csv`.

If you change a header file, run `make clean && make`. Old object files can
cause strange crashes.

## References

- Highland, NIM 129 (1975) 497 — multiple scattering formula
- Schultz et al., IEEE TIP 16 (2007) 1985 — ML-EM for muon tomography
- Chatzidakis et al., J. Appl. Phys. 123 (2018) 124903 — GMTE muon path
- Ughade & Chatzidakis, arXiv:2505.04821 — VSC-24 cask study
- Pagano et al., NIM A 1014 (2021) 165732 — EcoMug

EcoMug is GPL-3.0 licensed (see `external/EcoMug/LICENSE`).
