# MuoTomoG4 — muon scattering tomography: bar shape, reconstruction and momentum (Parts 1–3)

Parts 1 and 2 of the three-part muon-scattering-tomography comparison.
Part 1 is the **baseline**: the simplest detector, no momentum information, and
the simplest reconstruction. Part 2 changes **only the bar shape**. Both parts
use the same code, the same cosmic muons (identical seeds), the same target and
the same metrics, so every difference comes from the bars alone.

| Part | Bars | Momentum | Reconstruction |
|---|---|---|---|
| **1 (done)** | **Rectangular, 1 cm** | **None** | **PoCA** |
| **2 (done)** | **Triangular, 2 cm base** | **None** | **PoCA** |
| **3a (done)** | **Triangular** | **None** | **GMTE + MLEM** |
| **3b (done)** | **Triangular + steel module** | **Estimated / true** | **PoCA, momentum-weighted** |
| **3c (done)** | **Triangular + steel module** | **Estimated / true** | **GMTE + MLEM** |

---

## 1. Quick start

```bash
mkdir build && cd build
cmake ..            # conda-forge Geant4: add -DCMAKE_PREFIX_PATH=$CONDA_PREFIX
make -j$(nproc)
A=../analysis

# Part 1 - rectangular bars
./muotomo calib.mac                          # calibration, no target (~15 s)
./run_imaging.sh part1_1h rect               # 1 h of muons, 4 chunks in parallel, merged
python3 $A/reconstruct.py calib && python3 $A/reconstruct.py part1_1h
python3 $A/analyse.py 1 calib part1_1h "rectangular bars"

# Part 2 - triangular bars (same muons)
./muotomo calib_tri.mac
./run_imaging.sh part2_1h tri
python3 $A/reconstruct.py calib_tri && python3 $A/reconstruct.py part2_1h
python3 $A/analyse.py 2 calib_tri part2_1h "triangular bars"

python3 $A/compare.py 1 2                    # results/comparison_1_2.{txt,png}

# Part 3a - same Part 2 data, GMTE-MLEM reconstruction (~10 s per exposure)
python3 $A/mlem.py part3a part2_1h calib_tri gmte none
python3 $A/mlem.py part3a_pocapath part2_1h calib_tri poca none   # ablation: MLEM with PoCA paths
python3 $A/compare.py 1 2 3a_pocapath 3a

# Part 3b - triangular bars + steel momentum module (same muons), PoCA weighted by momentum
./run_imaging.sh part3_1h tri 1              # ~4 min on one core (the steel adds secondaries)
python3 $A/reconstruct.py part3_1h
python3 $A/momentum.py part3_1h              # -> part3_1h_momentum.csv, results/momentum_*
python3 $A/analyse.py 3b0 calib_tri part3_1h "no momentum"   none
python3 $A/analyse.py 3b  calib_tri part3_1h "est. momentum" part3_1h_momentum.csv
python3 $A/analyse.py 3bT calib_tri part3_1h "true momentum" true
python3 $A/compare.py 2 3b0 3b 3bT

# Part 3c - GMTE-MLEM with momentum (calibrate WITH the module installed)
./muotomo calib_module.mac && python3 $A/reconstruct.py calib_module
python3 $A/mlem.py part3c0 part3_1h calib_module gmte none
python3 $A/mlem.py part3c  part3_1h calib_module gmte part3_1h_momentum.csv
python3 $A/mlem.py part3cT part3_1h calib_module gmte true@part3_1h_momentum.csv
python3 $A/compare.py 1 2 3a 3b 3c0 3c 3cT     # the full study
```

`quick_test.mac` / `quick_test_tri.mac` run 2,000 muons in about 5 seconds to
check a build. Each 1-hour run takes about 2 minutes on one core. `JOBS=1` runs
the chunks one after another, `CHUNKS="0 1"` only some, and `ANALYSIS=...`
points the script at `analysis/` if the build folder is outside the project.

---

## 2. Setup

**Tracker.** Four planes at z = +50, +20, −20, −50 cm, so each pair has a 30 cm
lever arm. Each plane has an x-measuring and a y-measuring layer, 60 × 60 cm
active area, polyvinyltoluene scintillator (EJ-200-like). The shape is set by
`/muo/det/barShape`:

| | Part 1: `rect` | Part 2: `tri` |
|---|---|---|
| Cross-section | 1 × 1 cm square | Triangle, 2 cm base × 1 cm high |
| Arrangement | Side by side | Alternating apex up / apex down; neighbours share sloped faces |
| Bars per layer / channels | 60 / 480 | 59 / 472 |
| Centre pitch | 10 mm | 10 mm |
| Plastic per unit area | 1 cm | 1 cm (fair comparison) |
| Geant4 solid | `G4Box` | `G4Trd` with a true zero-width apex |

The triangles' apex is exactly zero width. A first version gave the apex 1 µm
to "avoid a degenerate solid"; Geant4's overlap test then found every pair of
neighbours overlapping by 1 µm along their shared faces. `G4Trd` accepts one
zero width, which makes the faces exactly coincident, and the test now passes
with zero overlaps.

**Target.** A 40 × 40 × 20 cm concrete block centred between the trackers,
holding four 10 cm cubes:

| Insert | Centre (x, y) | Radiation length | Expected signal |
|---|---|---|---|
| Lead | (−10, +10) cm | 0.56 cm | Much brighter than concrete |
| Iron | (+10, +10) cm | 1.76 cm | Brighter |
| Water | (−10, −10) cm | 36 cm | Slightly darker |
| Air (void) | (+10, −10) cm | 304 m | Darker |

Testing both directions — denser and lighter than concrete — matters for
applications such as finding voids or hidden dense material.

**Source.** EcoMug sea-level muons generated exactly over the tracker's
60 × 60 cm top face, so EcoMug's live time is the detector's exposure:
1 hour = 167,000 muons.

**Physics.** `FTFP_BERT` + EM option 4, validated in Week 1. Secondaries are
**kept**, because knock-on electrons fire extra bars in a real detector too.
Particles are stopped once they pass the bottom layer, since nothing below it is
measured; this made the run 7× faster with identical output.

**Output.** Energy deposited per bar, plus the muon's true crossing point in
every layer (`TrueL0..7_mm`), used to measure resolution. `_geometry.csv` carries
the tracker layout, so Python and Geant4 can never disagree about it.

---

## 3. Reconstruction (`analysis/reconstruct.py`)

1. **Digitise.** Photoelectrons are Poisson(E_dep × 15 per MeV), about 30 for a
   minimum-ionising crossing. Bars with at least 3 photoelectrons fire. The
   light yield is an assumption (bar + WLS fibre + SiPM); vary `PE_PER_MEV` to
   test sensitivity.
2. **Cluster.** Adjacent fired bars form a cluster at their photoelectron-weighted
   mean position. For triangular bars this **is** the light-sharing
   reconstruction: a vertical muon at position u between neighbouring bars i and
   i+1 crosses lengths L_i = h(1 − (u − x_i)/(b/2)) and L_(i+1) = h(u − x_i)/(b/2),
   which sum to h. The photoelectron-weighted mean of the two bar centres is then
   x_i + (b/2)·L_(i+1)/h = u exactly. Photon statistics and Landau fluctuations
   in each bar's energy set the resolution.
3. **Select (δ-ray rejection).** About 3 % of layers hold a second cluster.
   Debugging showed these are knock-on (δ-ray) electrons that the muon kicks out
   of bars and air further up, depositing a MIP-like 2 MeV up to 45 cm from the
   track. Picking the brightest cluster put **7 % of tracks** on an electron and
   inflated the angular "resolution" from 17 to 40 mrad. For each projection,
   the combination of clusters closest to a straight line is now kept; this
   reduced bad tracks to 0.7 %. Layers with a single cluster are never changed.
4. **Fit.** Straight lines through the two upper planes (incoming) and the two
   lower planes (outgoing), in x and in y.
5. **Scatter.** The 3D angle between the tracks, plus the projected angles.
6. **PoCA.** The midpoint of the shortest segment between the two lines,
   assumed to be where the muon scattered.

## 4. Image and metrics (`analysis/analyse_part1.py`)

- **Image:** 5 cm voxels, aligned so each insert is exactly 2 × 2 × 2 voxels.
  Each muon adds its θ² (capped at 100 mrad, so one very slow muon can't dominate
  a voxel) to the voxel holding its PoCA point. A voxel's value is the mean θ²
  of its muons. 2 cm voxels left most voxels with fewer than 2 muons after an
  hour.
- **Contrast:** insert mean ÷ concrete mean. The concrete reference excludes the
  inserts' full vertical columns, because PoCA smears signal vertically.
- **CNR:** (insert − concrete) ÷ voxel-to-voxel spread of the concrete.
- **Vertical extent:** FWHM of the lead's scattering signal along z (true height 100 mm).
- Evaluated after 15, 30 and 60 minutes of exposure.

---

## 5. Results

The same 167,000 cosmic muons (1 hour, 59.6 minutes of exposure) cross both
trackers; the identical chunk exposure times confirm it.

### Tracker calibration (no target)

| Quantity | Part 1 rectangular | Part 2 triangular |
|---|---|---|
| Position resolution (RMS) | 2.39 mm | **1.17 mm** |
| — vertical muons (\|slope\| < 0.1) | 2.67 mm | 1.02 mm |
| — inclined muons (\|slope\| 0.3–0.6) | 1.90 mm | 1.45 mm |
| Mean cluster size | 1.16 bars | 1.79 bars |
| Angular resolution per projection | 17.4 mrad | **11.1 mrad** |
| — position-only estimate, 2σ_x/D | 16.0 mrad | 7.8 mrad |
| — true p > 3 GeV/c | 15.8 mrad | 8.7 mrad |
| — true p < 1 GeV/c | 22.1 mrad | 17.5 mrad |
| Fraction reconstructed (all 8 layers) | 15.9 % | 15.6 % |

- **Light sharing halves the position error.**
- **No bias at any angle.** Inclined muons degrade the triangular resolution
  slightly, because the path split is no longer exactly linear, but they stay
  well ahead of rectangular bars, so no angle correction is needed.
- **Rectangular bars get *better* when inclined,** because an inclined muon more
  often fires two bars, which are then averaged.
- **Fast muons now reach the position limit** (8.7 vs 7.8 mrad). Slow muons stay
  at 17.5 mrad, set by scattering in the tracker itself. In Part 2 the unknown
  momentum, not the bars, is the main resolution limit, which is the case for
  Part 3.

### Imaging after 1 hour (contrast / CNR against concrete)

| Insert | Part 1 rectangular | Part 2 triangular | Change in CNR |
|---|---|---|---|
| **Lead** | 2.23 / 3.25 | **2.40 / 4.27** | **+31 %** |
| **Iron** | 1.61 / 1.61 | **1.81 / 2.48** | **+54 %** |
| Water | 0.77 / −0.61 | 0.98 / −0.05 | within noise |
| Air void | 0.80 / −0.52 | 1.05 / +0.15 | within noise |
| Lead vertical FWHM (true 100 mm) | 80 mm | 90 mm | no change |

Part 2 is ahead at **every** exposure for lead (CNR 2.5 → 3.1 at 15 min,
2.6 → 3.6 at 30 min) and for iron (1.1 → 1.3, 1.5 → 2.1). That consistency matters,
because each part is a single simulated hour.

**Interpretation:**
- **Lead and iron improve clearly.** Iron, marginal in Part 1, becomes
  detectable (CNR about 2.5).
- **Water and the air void remain undetectable in both parts.** Their CNR sits
  within ±0.6 of zero, and even changes sign between parts, which is what noise
  looks like. Their scattering differs from concrete's by 2–4 mrad, still below
  the 11 mrad resolution and the momentum spread.
- **The vertical smearing of lead does not improve.** It is set by PoCA itself —
  the single-scatter assumption and ill-defined points for nearly parallel
  tracks — not by tracker resolution. That is what MLEM in Part 3 addresses.
- **Fewer PoCA points land in the air outside the block** in Part 2
  (`comparison_parts_1_2.png`): better tracks put the scattering points where
  the material actually is.

---

## 5b. Part 3a — GMTE-MLEM reconstruction (`analysis/mlem.py`)

Part 3a reuses Part 2's data exactly (triangular bars, same muons, no
momentum) and changes **only the reconstruction**.

### Method

**Path: GMTE** (Chatzidakis et al., *J. Appl. Phys.* 123, 124903, 2018).
In each projection, the state y = (position, slope along the direction of
travel) is Gaussian-propagated from the measured entry A and exit B. The most
likely state at depth d is

    y(d) = (S_j^-1 + R_B^T S_B^-1 R_B)^-1 (S_j^-1 R_A y_A + R_B^T S_B^-1 y_B)

with S_j and S_B the scattering moments (the paper's Eqs. 14–16) from A to d and
from d to B, and R the straight-line propagators. Two notes for the report:
- **The paper's Eq. (12) prints R_A in the first bracket.** Differentiating its
  own Eq. (11) gives R_B, as in the proton-CT formalism it builds on; the code
  uses R_B.
- **Material weighting.** The moments are integrated with weight 1 inside the
  object's known vertical extent (the block, |z| ≤ 10 cm) and the
  air/concrete X0 ratio (3.8 × 10⁻⁴) outside. In real scanning the container's
  envelope is known. With uniform material inside it and no momentum
  information, λ and p cancel, so the path coefficients are computed once and
  shared by every muon.

**Reconstruction: ML-EM** (Schultz et al., *IEEE Trans. Image Process.* 16,
1985, 2007). Per muon and projection, the data D = (Δθ, Δx) is modelled as
N(0, Σ), with Σ = Σ_j λ_j W_ij + E:
- W_ij comes from the path length L in voxel j and the length T after it.
- E is the tracker's own error, measured from the no-target run:
  σ_θ = 10.3 mrad, σ_Δx = 4.1 mm, correlation +0.49.

The update λ_j ← λ_j + λ_j²/(2M_j) Σ_i [DᵀΣ⁻¹WΣ⁻¹D − tr(Σ⁻¹W)] was re-derived
from the EM equations; the factor 2 is the dimension of D. 60 iterations are
used in this section's first version. Part 3c showed that, with momentum,
60 iterations are not converged; all MLEM runs now use **200**, and the
3a numbers below were updated to 200. Voxels crossed by fewer than 20 % of the median
number of paths, at the edge of the acceptance, are blanked in the images; this
does not affect any metric.

### A sign error caught by the physics

The first reconstruction gave nonsense: iron below concrete, water above it,
13 % vertical containment. The tracker error matrix showed angle and
displacement **anti**-correlated (−0.49), which is impossible: a muon deflected
towards +x also exits displaced towards +x. The angle had been measured as a
change in dx/dz, but z points up, against the direction of travel. Measuring it
along the direction of travel made the correlation +0.49 and the image correct.

### Results (1 hour, same muons as Parts 1 and 2)

| | Part 2: PoCA | 3a ablation: MLEM, PoCA paths | **3a: GMTE-MLEM** | True λ ratio (from X0) |
|---|---|---|---|---|
| Lead contrast / CNR (60 it) | 2.40 / 4.27 | 18.8 / **7.64** | **17.0** / 5.87 | 20.6 |
| Iron contrast / CNR | 1.81 / **2.48** | 2.78 / 0.76 | **4.27** / 1.20 | 6.6 |
| Water contrast | 0.98 | 0.68 | 0.72 | 0.32 |
| Air-void contrast | 1.05 | 0.93 | 0.91 | ≈ 0 |
| Lead vertical containment | 0.77 | 0.82 | **0.92** | 1.00 |

**Interpretation:**
1. **MLEM measures a physical quantity.** PoCA's mean θ² compresses every
   contrast towards 1, because tracker resolution and momentum spread add the
   same floor to every voxel. MLEM models both, so its ratios approach the true
   scattering-density ratios (lead 17 vs 20.6), which is the basis for material
   identification. With no momentum information the absolute λ is about 18×
   too high (concrete 33 vs 1.8 mrad²/cm at 3 GeV/c), because slow muons inflate
   ⟨(p₀/p)²⟩; Part 3c addresses that.
2. **GMTE fixes vertical smearing.** Containment rises from 0.77 (PoCA) to
   0.82 (MLEM, PoCA paths) to 0.92 (GMTE-MLEM).
3. **GMTE helps medium-Z material most.** Iron's ratio rises from 2.8 to 4.3,
   towards the true 6.6.
4. **CNR is mixed.** Lead's CNR improves (5.9 against 4.3) but iron's falls
   (1.2 against 2.5), because MLEM's concrete background is noisier from voxel
   to voxel. PoCA paths give the highest lead CNR (7.6) but worse localisation.
5. **MLEM needs muons.** At 15 minutes GMTE-MLEM is noisier than PoCA (lead CNR
   1.45 vs 3.10); its advantage appears with exposure. Regularisation (for
   example a median root prior) is the standard remedy and a natural extension.
6. **Water and air remain undetectable** with every method.

## 5c. Part 3b — momentum from steel plates, momentum-weighted PoCA

### Momentum module (Geant4, `/muo/det/momentumModule 1`)

Four 5 cm iron plates (2.85 X0 each) at z = −60, −80, −100, −120 cm, each
followed by a triangular-bar plane (layers 8–15, 472 extra channels). Geant4
records each muon's true momentum entering the target block (`PBlock_GeV`) and
the first plate (`PModule_GeV`) for validation. Overlap test: zero overlaps. The
module sits below the lower tracker, after the target measurement.

### Momentum estimator (`analysis/momentum.py`)

This adapts the MicroBooNE maximum-likelihood method (arXiv:1703.06187) from a
continuous track to discrete planes with passive absorbers. The lower-tracker
line predicts the module hits; the offsets r are modelled as N(0, C(p)), with

    C = tracker resolution + line-extrapolation error + sum_k theta0_k(p_k)^2 G_k

- θ0_k is Highland's width for plate k, with x/X0 × sec θ and momentum p_k
  reduced plate by plate through energy loss (the paper's Eq. 3.4).
- G_k[m,n] = t²/3 + t(e_m + e_n)/2 + e_m·e_n are the displacement moments of a
  scatterer of thickness t at distances e above the planes.
- Correlations between planes are kept exactly instead of treating kinks as
  independent.
- Muons that vanish inside the module while their track still points into it
  are treated as stopped, and their momentum is bounded by range.
- The estimate, plus the 0.09 GeV/c lost between target and module (Geant4
  median), is capped at 3 GeV/c.

**Performance:** 74 % of tracked muons get an estimate; the rest leave the
60 cm module through its sides. 35 % cross all four planes, and 8 % stop in the
steel.

| True momentum (all 4 planes) | 1/p resolution | Bias |
|---|---|---|
| 0.3–1 GeV/c | 28 % | −1 % |
| 1–2 GeV/c | 55 % | +5 % |
| 2–4 GeV/c | 100 % | +13 % |
| 4–10 GeV/c | 245 % | +21 % |

**Slow-muon tag** (p < 1.5 GeV/c at the target): 84 % efficiency, 64 % purity.

**Known limitation.** A band of fast muons is estimated at the minimum momentum
able to reach all four planes. One large deflection — a single hard scatter in
the steel, or a δ-ray cluster picked instead of the muon — looks like low
momentum to a Gaussian likelihood. MicroBooNE's own Section 2 notes that mixture
models covering both the core and the tails might improve their method; a
Gaussian core plus a wide component is the natural fix. Here such muons are only
down-weighted almost to zero, so they cost statistics rather than adding noise.

**Two bugs caught during testing:**
- **Energy-loss units.** A unit slip (11.4 MeV/cm × 50 instead of × 5 cm) made
  every stage cost 0.61 GeV. The range constraint then forced slow muons to
  appear 4× faster (1/p bias −75 %).
- **Double path-length factor.** sec θ was applied twice, in x/X0 and in the
  covariance.

### Momentum-weighted PoCA (`analyse.py ... <momentum>`)

Each muon contributes θ²·(p/p0)² instead of θ², with p0 = 3 GeV/c. Muons without
an estimate get the median. **The 3 GeV/c cap applies to true momentum as
well.** Uncapped, true momentum put lead *below* concrete (contrast 0.30): a
100 GeV/c muon's measured θ is almost pure tracker resolution, and a weight of
(100/3)² ≈ 1,100 turns that noise into a huge "signal". The three variants run
on the same simulation:

| 1 hour | No momentum (3b0) | Estimated (3b) | True, capped (3bT) |
|---|---|---|---|
| Lead contrast / CNR | 2.46 / 4.64 | 3.04 / **5.36** | **3.87** / 4.53 |
| Iron contrast / CNR | 1.71 / **2.26** | 1.70 / 1.83 | 1.79 / 1.25 |
| Air-void contrast (physics ≈ 0) | 0.75 | 0.76 | **0.56** |
| Lead vertical containment | **0.79** | 0.64 | 0.40 |

**Finding: PoCA and momentum work against each other.** Momentum raises
contrast, moving lead towards and the air void closer to their physical values,
and the estimated momentum raises lead's CNR. But localisation gets **worse the
better the momentum**. Weighting by p² moves influence from slow muons, whose
large, well-defined scatters give reliable PoCA points, to fast muons, whose
nearly parallel track lines put PoCA almost anywhere along the path. Momentum
needs a reconstruction that models the whole path inside a likelihood — GMTE-MLEM
in Part 3c — not a weight on point estimates.

**Run-to-run noise.** 3b0 and Part 2 use the same muons and tracker; only
Geant4's random physics differs. Their spread (iron CNR 2.48 vs 2.26, air-void
contrast 1.05 vs 0.75) shows how much variation to expect in these metrics.
Differences smaller than that should not be over-interpreted.

## 5d. Part 3c — GMTE-MLEM with momentum

In MLEM, momentum does not weight a point. It scales each muon's expected
variance:

    Sigma_i = (p0/p_i)^2 sum_j lambda_j W_ij + E(p_i)

### What it took to get right (each step tested, not assumed)

1. **Uncapped true momentum is unstable** (lead invisible at 15 minutes,
   contrast 28 at 30). The hypothesis that MLEM ignores fast muons on its own
   is wrong. If a fast muon's measured scatter even slightly exceeds the
   modelled tracker error, the excess must be explained by λ, and dividing it
   by a tiny (p0/p)² demands an enormous λ.
2. **A momentum floor did not help, and excluding slow muons made it *worse*,**
   which pointed to fast muons and to errors in E.
3. **E must depend on momentum:** E(p) = A + B/p², position resolution plus
   scattering in the tracker's own plastic. It is fitted from calibration muons
   with known momentum: A gives σ_θ = 8.5 mrad (resolution) and B gives
   3.7 mrad at 1 GeV/c (tracker scattering).
4. **Calibrate with the module installed** (`calib_module.mac`). Backsplash
   from the steel changes the lower tracker's errors.
5. **Muon selection:** only muons with a momentum estimate of at least
   0.5 GeV/c (16,002 of 26,045 per hour). Slower muons lose a large fraction of
   their momentum in the block, so the constant-momentum model fails. The cut
   also removes the estimator's band of fast muons misread as about 0.35 GeV/c.
   The cap stays at 3 GeV/c. The true-momentum bound (`true@file`) uses the
   **same muons** with their Geant4 momenta, so it isolates the accuracy of the
   estimate.
6. **Convergence.** At 60 iterations the momentum result depended on the
   starting value (lead contrast 8.8–49.5 for λ0 = 0.5–32 mrad²/cm); an early
   CNR of 89 was a starting-point artefact. At **200 iterations** all starting
   values agree: lead contrast 32–41, CNR 36–48, iron contrast 5.9–7.7. Without
   momentum MLEM converges much faster.

### Results (1 hour)

| | 3c0: no momentum | **3c: estimated** | 3cT: true, same muons | Physics at 3 GeV/c |
|---|---|---|---|---|
| Lead contrast / CNR | 13.7 / 5.2 | **35.9 / 42.6** | 30.0 / 40.3 | 20.6 |
| Iron contrast / CNR | 4.2 / 1.3 | **6.6 / 6.8** | 6.9 / 8.1 | 6.6 |
| Water contrast / CNR | 0.69 / −0.13 | 0.55 / −0.54 | 0.59 / −0.57 | 0.32 |
| Air-void contrast / CNR | 0.14 / −0.35 | 0.44 / −0.68 | 0.46 / −0.75 | ≈ 0 |
| Lead vertical containment | 0.84 | **0.92** | 0.89 | 1.00 |
| λ lead / iron / concrete / water [mrad²/cm] | 469 / 148 / 29 / 17 | **43.6 / 8.0 / 1.21 / 0.67** | 36.4 / 8.3 / 1.21 / 0.72 | 36.6 / 11.7 / 1.78 / 0.57 |

**Interpretation:**
- **Momentum puts λ on its physical scale.** Without it, every value is about
  16× too high; with the steel-plate estimate, lead is within 19 %, concrete
  within 32 % and water within 18 % of its physical scattering density. That is
  what material *identification*, not just detection, requires.
- **Unlike PoCA (3b), MLEM uses momentum without losing localisation:**
  containment 0.92, against 0.64 for momentum-weighted PoCA.
- **The estimate reaches the true-momentum bound.** Lead CNR is 42.6 against
  40.3, iron 6.8 against 8.1 (84 %). The magnet-free steel plates capture
  nearly all of the benefit of perfect momentum knowledge.
- **Iron is underestimated in absolute terms** (8.0 against 11.7): a 10 cm
  object is only 2 voxels high, and vertical smearing dilutes it.
- **Water and the air void are now consistently below concrete** (contrast
  0.55 and 0.44), but at CNR of about −0.6 they are still not significant.

## 5e. The full study at a glance (1 hour, same cosmic muons)

| Part | Bars | Momentum | Reconstruction | Lead CNR | Iron CNR | Lead contrast | Containment |
|---|---|---|---|---|---|---|---|
| 1 | Rectangular | None | PoCA | 3.3 | 1.6 | 2.2 | 0.64 |
| 2 | Triangular | None | PoCA | 4.3 | 2.5 | 2.4 | 0.77 |
| 3a | Triangular | None | GMTE-MLEM | 5.6 | 1.2 | 14.6 | 0.90 |
| 3b | Triangular + steel | Estimated | PoCA, weighted | 5.4 | 1.8 | 3.0 | 0.64 |
| **3c** | **Triangular + steel** | **Estimated** | **GMTE-MLEM** | **42.6** | **6.8** | **35.9** | **0.92** |
| 3cT (bound) | Triangular + steel | True | GMTE-MLEM | 40.3 | 8.1 | 30.0 | 0.89 |

**What each step contributes:**
- **Triangular bars** (1 → 2): position resolution halved (2.39 → 1.17 mm),
  iron CNR +54 %.
- **GMTE-MLEM alone** (2 → 3a): physically meaningful contrast and vertical
  localisation (0.77 → 0.90), but CNR is mixed without momentum.
- **Momentum alone** (2 → 3b): with PoCA it helps contrast but costs
  localisation, so the combination is a poor one.
- **Momentum and MLEM together** (3c): the combination is far more than the sum
  of its parts. Lead CNR is about 10× Part 2's, iron CNR about 3×, with
  scattering densities near physical values.
- **Exposure time:** after **15 minutes**, 3c already gives lead CNR 15.8 and
  iron CNR 4.7, beating Parts 1 and 2 after a full hour. That is roughly a 4×
  or greater reduction in scanning time.
- **Still beyond reach:** water and the air void (CNR about −0.6 at best).
  Detecting low-density contrast in concrete needs either longer exposure or
  better resolution.

**Caveats for the report:**
- Each configuration is a single simulated hour. The "no momentum" run of
  Part 3 against Part 2 shows run-to-run spreads of about 0.2–0.3 in iron CNR
  and about 0.1 in containment, so smaller differences are not significant.
- The momentum reconstruction uses 61 % of the muons (those with an estimate of
  at least 0.5 GeV/c), yet still wins clearly.
- The GMTE path ignores energy loss and uses the block's known vertical extent
  as its material envelope.



| File | Role |
|---|---|
| `include/Config.hh` | All geometry and source constants |
| `DetectorConstruction` | Tracker (`rect` or `tri`, copy number 100 × layer + bar) and target scene; `/muo/det/target 0/1`, `/muo/det/barShape rect/tri` |
| `SteppingAction` | Energy per bar, true layer crossings, stop below the tracker |
| `EventAction`, `RunAction` | Per-event collection; `_events`, `_hits`, `_geometry`, `_info` CSVs |
| `PrimaryGeneratorAction`, `StackingAction` | From Week 1 (EcoMug or gun; secondaries kept by default here) |
| `macros/` | `quick_test(_tri, _module)`, `calib`, `calib_tri`, `calib_module`, `part1_1h` (single run), `vis` |
| `scripts/run_imaging.sh` | `run_imaging.sh <name> <rect\|tri> [module 0\|1]`: 1 hour as 4 parallel chunks with fixed seeds, then merged |
| `analysis/merge_runs.py` | Join chunks: shifts event IDs, sums live time |
| `analysis/reconstruct.py` | Digitise, cluster, δ-ray rejection, fit, PoCA |
| `analysis/analyse.py` | `analyse.py <part> <calib> <run> <label>`: calibration, images, metrics, plots (identical for every part) |
| `analysis/compare.py` | `compare.py 1 2 3a ...`: side-by-side table and figure (images relative to concrete, so PoCA and MLEM are comparable) |
| `analysis/momentum.py` | `momentum.py <run>`: module clusters, MicroBooNE-style likelihood, stopping-muon range bound, cap; validation plot |
| `analysis/mlem.py` | `mlem.py <tag> <run> <calib> [gmte\|poca] [none\|file\|true@file]`: GMTE or PoCA paths, ML-EM reconstruction, metrics, images |
| `example_results/` | Outputs from the test run of this release |

## 7. Testing and debugging

| Symptom | Cause | Check / fix |
|---|---|---|
| Angular resolution far above 2σ_x/D, and *not* smaller for fast muons | Wrong clusters (δ-rays) in some layers | Already handled; per-layer outlier fractions should stay below 0.5 % |
| Most voxels empty | Voxels too small for the exposure | Keep about 20 muons per voxel: 5 cm for 1 h on 0.36 m² |
| Residuals look like a box, not a Gaussian | Normal for rectangular bars | Use RMS, not a Gaussian fit |
| Background job vanishes | Some shells stop child processes | Run in the foreground, or with `nohup` on your own machine |
| Different numbers on a rerun | Seeds changed | Seeds are fixed per chunk in `run_imaging.sh` |
| Geant4 overlap warnings for triangles | Non-zero apex width | Keep `kTriApex = 0`; check with `/geometry/test/run` |
| Merge step: `merge_runs.py` not found | Build folder outside the project | Set `ANALYSIS=/path/to/analysis` |
| MLEM: dense materials below concrete, tracker error correlation negative | Angle measured against the direction of travel | Δθ from slopes d(x)/d(depth); E must show a positive correlation |
| Momentum estimates all far too high, bias −75 % in 1/p | Energy loss per stage too large (units) | Stage loss must be about 0.061 GeV (5 cm iron + 2 cm plastic) |
| Momentum weighting puts dense materials below concrete | Uncapped p² on fast muons amplifies resolution noise | Cap p at 3 GeV/c, for true momentum too |
| MLEM with momentum: results change with LAMBDA0 | Not converged | Use 200 iterations; check that different LAMBDA0 values agree |
| MLEM with true momentum: lead invisible, concrete λ far too high | Fast muons + momentum-independent E | E(p) = A + B/p² from calibration; calibrate with the module installed |
| MLEM: bright voxels outside the object | Edge of acceptance, few paths | Coverage mask (`MIN_COVERAGE`); never use such voxels in metrics |

## 8. Natural extensions

- **Momentum estimator:** a Gaussian core plus a wide tail (mixture
  likelihood), so single hard scatters don't read as low momentum.
- **GMTE with energy loss** (the paper's Eqs. 24–26), and path iteration with
  the reconstructed λ map in place of a fixed material envelope.
- **Regularised MLEM** (for example a median root prior) for short exposures.
- **Several random seeds per configuration,** to put error bars on every metric.
- **Finer voxels** with longer exposures, to resolve the iron cube's vertical
  extent.

EcoMug is distributed under the GNU GPL v3 (`external/EcoMug/LICENSE`).
