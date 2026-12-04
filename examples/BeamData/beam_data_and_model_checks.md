# Clamped soft beam: data and model checks

Clamped Dragon Skin beam (30 × 30 × 100 mm free length), the same physical
specimen as in Dubied et al., *Sim-to-Real for Soft Robots Using
Differentiable FEM*, RA-L 2022. All model parameters live in
`src/Beam/beam_parameters.m`.

- `examples/A_beam_FOM_PROM_real.m`: comparison with the measurements and E cross-check.
- `examples/A_beam_model_variants.m`: reduced basis, mesh and number of shape parameters.
- `examples/A_beam_robustness.m`: integration rule and Poisson's ratio.
- `examples/A_beam_figures.m`: all figures and tables of these three scripts.
- Results: `examples/Results/Data/A_beam/` with `SimToReal/` (A_beam_FOM_PROM_real.m),
  `ModelVariants/` (A_beam_model_variants.m) and `Robustness/` (A_beam_robustness.m);
  figures in `examples/Results/Figures/A_beam/`.
- The element-type and load-placement checks below were one-off tests and are not
  reproduced by these scripts.

## Files

| File | Content |
|---|---|
| `beam_gravity.c3d` | Case 1 (case A in Dubied et al. 2022): release from horizontal under self-weight |
| `beam_load52g.c3d` | Case 2 (case B): self-weight + 52 g (0.51012 N) hanging from the tip ring |
| `beam_load102g.c3d` | Case 3 (case D): self-weight + 102 g (1.00062 N) hanging from the tip ring |
| `beam.stl` | Beam geometry (mm) |

The c3d files were recorded at 100 Hz, in metres, with 6 markers (`Tip - 1..3` on a
printed ring around the tip, `Base - 1..3` on the clamp) and no gaps. In the
lab frame the beam axis is +z and gravity is −x. They are read by
`utils/read_c3d_markers.m`, which matches the official Python `c3d` package
(0.6.0) on all three files within 6e-17 m.

## Model frame and compared quantity

- **Model frame:** x along the beam (clamp at x = 0, tip at x = L), y across the width
  (0..W), z vertical (0..H), gravity along −z.
- **Compared quantity:** the vertical displacement of marker `Tip - 2`
  (at (L, −6 mm, 24 mm) on the ring), relative to its position before release. The
  model output is the beam node closest to it, (L, 0, 24 mm), as in Dubied et al. 2022.
- **Release instants (hard-coded):** 0.65 / 0.44 / 0.52 s, i.e. frames 65 / 44 / 52.

| Case | Static | f | ζ | Pre-release noise (std) |
|---|---|---|---|---|
| 1 | −6.59 mm | 7.73 Hz | 0.0549 | 0.015 mm |
| 2 | −17.31 mm | 4.36 Hz | 0.0593 | 0.018 mm |
| 3 | −26.03 mm | 3.38 Hz | 0.0670 | 0.017 mm |

- **Static:** mean over the last 0.5 s of the file, so it includes about 2 % creep.
- **f and ζ:** `src/Beam/beam_damping_ratio.m` fits the log of the peak-to-peak
  heights over the first 5 cycles (`nCycles = 5`; a warning is given if fewer are
  available). These heights do not depend on the static offset or on creep. The same
  extraction is used for the simulations.

## Material parameters

The published values of Dubied et al. 2022 are used:

- **E = 263 824 Pa:** COMSOL, static deflection of case 3. Re-identified with the
  FOM (`A_beam_FOM_PROM_real.m`): 267 723 Pa, +1.5 %.
- **Rayleigh α = 0.912 s⁻¹, β = 0.002 s:** COMSOL binary search on the free decay of
  case 1.
- **ν = 0.499, ρ = 1070 kg/m³.**

## Model checks

### Element type (one-off, case 1, linear static, tracked point)

| Element | Mesh | Elements | Static | f₁ |
|---|---|---|---|---|
| Hex8 | 20×4×5 | 400 | −3.33 mm | 10.54 Hz |
| Hex8 | 40×8×10 | 3200 | −4.57 mm | 8.97 Hz |
| Tet10 | 20×4×5 cells | 4800 | −6.70 mm | 7.41 Hz |
| Hex20, full integration (3³) | 20×4×5 | 400 | −6.61 mm | 7.45 Hz |
| **Hex20, reduced integration (2³)** | 20×4×5 | 400 | −6.71 mm | 7.42 Hz |

- **Hex8** locks badly (shear locking plus ν = 0.499).
- **Tet10** agrees with Hex20R but needs 12× more elements.
- **Hex20R** is used. Its mass matrix is computed with full integration, because
  YetAnotherFEcode integrates the mass with the element rule, and 2³ points give a
  rank-deficient Hex20 mass matrix (rank 24 of 60).

### Mesh, Poisson ratio, integration (FOM, nonlinear statics; mesh rows: A_beam_model_variants.m, others: A_beam_robustness.m, rerun 04/12/2026)

Static deflection of the tracked point, and f₁ about the undeformed state (case 1).

| Mesh | Integration | ν | Case 1 static | Case 3 static | f₁ (case 1) |
|---|---|---|---|---|---|
| 10×2×5 | 2³ | 0.499 | −6.546 mm | −25.966 mm | 7.497 Hz |
| **20×4×5 (used)** | 2³ | 0.499 | −6.701 mm | −26.411 mm | 7.412 Hz |
| 30×6×5 | 2³ | 0.499 | −6.75 mm | −26.55 mm | – |
| 30×6×10 | 2³ | 0.499 | −6.757 mm | −26.538 mm | 7.382 Hz |
| 20×4×5 | 3³ | 0.499 | −6.628 mm | −26.104 mm | 7.452 Hz |
| 20×4×5 | 2³ | 0.490 | −6.751 mm | −26.559 mm | 7.385 Hz |
| 20×4×5 | 2³ | 0.450 | −6.854 mm | −26.871 mm | 7.331 Hz |

- **Mesh:** 20×4×5 is within 0.8 % of 30×6×10.
- **Integration:** 3³ is only about 1 % stiffer, so locking is negligible with Hex20R
  at this mesh and ν.
- **Integration and ν:** they change the results by at most 2.3 %.

### Placement of the hanging weight (one-off, FOM, 20×4×5)

Static vertical displacement of the tracked point, and the vertical-bending frequency f₁
linearised about the static state (added mass included).

| Placement | Case 2 static | Case 2 f₁ | Case 3 static | Case 3 f₁ |
|---|---|---|---|---|
| Measured | −17.31 mm | 4.36 Hz | −26.03 mm | 3.38 Hz |
| COMSOL, Dubied et al. 2022 (whole top edge) | −16.84 mm | – | −26.35 mm | – |
| **Whole top edge (actual setup, used)** | −16.75 mm | 4.05 Hz | −26.41 mm | 3.12 Hz |
| Top edge, middle 15 mm | −16.65 mm | 3.98 Hz | −26.17 mm | 3.04 Hz |
| Top edge, single middle node | −16.45 mm | 3.70 Hz | −25.40 mm | 3.09 Hz |
| Tip-face centre | −16.10 mm | 4.25 Hz | −24.69 mm | 3.43 Hz |
| Bottom edge | −15.71 mm | 4.47 Hz | −23.54 mm | 3.73 Hz |

- **Height of the attachment:** a weight applied above the beam axis gets a longer lever
  arm as the tip rotates. This softens the response and lowers f₁; below the axis it
  does the opposite.
- **Single-node load:** it indents the material locally and depends on the mesh, so it
  is not used.
- **Actual setup:** the string is tied to a rim around the whole cross section at the
  tip, so the weight is spread over the top edge, as in the COMSOL model of Dubied et al. 2022.

## Damping model and its limits

`C = α·M_beam + β·K_shear`, where `K_shear` is the stiffness with λ = 0 (same shear
modulus).

- **Why not `β·K`:** with ν = 0.499, `K` contains a volumetric stiffness about 500×
  the shear stiffness, so `β·K` adds a huge bulk viscosity. In large-rotation motion
  the *linear* volumetric strain rate is not zero (it is second order in the
  rotation), so this term brakes the motion. Case 1 with `β·K` stalls at −4.4 mm
  instead of overshooting to about −12 mm.
- **Same damping for bending:** for the first bending mode, `β·K_shear` and `β·K` give
  the same damping ratio (0.0557 vs 0.0559).
- **Hanging weight:** it adds inertia but no damping.

**State at which the constant damping matrix is built (A_beam_FOM_PROM_real.m).**
`C` is constant, so `K_shear` must be assembled at one state. Two choices, with the
published α and β unchanged (nonlinear FOM, 2 s, h = 0.005 s, same extraction over
5 cycles; f FOM given as C undeformed / C static):

| Case | Measured ζ | ζ, C undeformed | ζ, C at the static equilibrium | Measured f | f, FOM |
|---|---|---|---|---|---|
| 1 | 0.0549 | 0.0739 | **0.0571** | 7.73 Hz | 7.36 / 7.37 Hz |
| 2 | 0.0593 | 0.1035 | 0.0359 | 4.36 Hz | 4.02 / 4.05 Hz |
| 3 | 0.0670 | 0.1624 | 0.0330 | 3.38 Hz | 3.09 / 3.13 Hz |

The ROM and the PROMs (m = 2, 4) give the same ζ within 0.004 in both damping states.

- **C undeformed:** the beam oscillates about a rotated (pre-deformed) state, and
  `β·K_shear(0)·q̇` then also damps the local rotation. The excess grows with the static
  rotation: ×1.3, ×1.7 and ×2.4 the measured ζ.
- **C at the static equilibrium:** the published coefficients reproduce case 1
  (0.057 against 0.055 measured; 0.054 to 0.058 in the 2021 COMSOL calibration).
  Cases 2 and 3 are under-damped. The model gives the hanging weight inertia but no
  damping, while in reality it swings on a string and meets air drag. The measured ζ
  rises with the load.
- **Quick check** (6-cycle extraction, not rerun): the modal ζ of the first mode, linearised about the static state with
  the same `C`, predicts the simulated ζ within 1 % for C undeformed (0.0735 / 0.1024 /
  0.1610) and within about 0.01 for C static (0.0563 / 0.0310 / 0.0241). This takes
  seconds instead of a 15 min simulation.
- **Conclusion:** the constant damping matrix should be built near the state where the
  system operates (the static equilibrium here, the undeformed straight shape for the
  fish), as for the other linear operators of the ROM/PROM. The remaining
  discrepancies in cases 2 and 3 come from dissipation that is not modelled.

**Diagnostic of the C-undeformed excess (one-off, case 1, 1 s, 6-cycle extraction).**

| Run | Modal ζ₁ about undeformed | Simulated ζ |
|---|---|---|
| Linear FOM (constant K), α = 0.912, β = 0.002 | 0.0562 | 0.0563 |
| Nonlinear FOM, α = 0.912, β = 0.002 | 0.0562 | 0.0738 |
| Nonlinear FOM, α = 0, β = 0.002 | 0.0464 | 0.0642 |

- The extraction is correct, and the excess comes entirely from the β term.
- Searching α with β fixed gives α = −1.07 s⁻¹, so it is not used.
- The nonlinear FOM with α only, or with no damping, leaves the high modes almost
  undamped: Newton needs many iterations and the runs did not finish in 1–2 h.

**Computation time** (FOM, 2 s, C static): 531 / 571 / 673 s for cases 1 / 2 / 3
(time integration only; building the model and the static solution 10–14 s).

## ROM and PROM (A_beam_FOM_PROM_real.m, A_beam_model_variants.m; rerun 03–04/12/2026)

**Basis.** First nVM vibration modes symmetric about the vertical mid-plane
(`beam_symmetric_modes.m`), their modal derivatives and, for the PROM, the shape
sensitivities for the m shape variations (`beam_shape_variations.m`, `P.shape.active =
1:m`: height and width for m = 2, plus the two tapers for m = 4). The PROM is therefore
not one model: its size depends on m. The lateral bending modes (same frequencies, square
section) and torsion are not excited by the symmetric loads and are left out. Reduced
stiffness tensors from DpROM.jl (first-order DpROM tensors for the PROM), with the same
2³ quadrature as the FOM. Default: nVM = 4, so 14 reduced DOFs for the ROM, 22 for the
PROM with m = 2 and 30 with m = 4, against 6540 free DOFs for the FOM.

**Timing.** Build = offline (P)ROM (`ROM.time`, common to all cases) + per-case part
(`RC.time`: hanging mass, loads, static equilibrium, damping matrix); simulation = time
integration only. The Julia warm-up (once per MATLAB session) is excluded. All times on
mains power: on battery (Balanced plan), the builds were 40–50 % slower.

**Comparison with the measurements** (A_beam_FOM_PROM_real.m, 20×4×5, nVM = 4, 2 s,
C at the static equilibrium):

| Case | Static: measured / FOM / ROM / PROM m=2 / m=4 | f: measured / FOM / ROM / PROM m=2 / m=4 | Time-response error vs FOM: ROM / m=2 / m=4 |
|---|---|---|---|
| 1 | −6.59 / −6.70 / −6.70 / −6.70 / −6.70 mm | 7.73 / 7.37 / 7.37 / 7.37 / 7.37 Hz | 0.0 / 0.0 / 0.0 % |
| 2 | −17.31 / −16.75 / −16.58 / −16.59 / −16.60 mm | 4.36 / 4.05 / 4.14 / 4.13 / 4.13 Hz | 7.1 / 6.5 / 6.1 % |
| 3 | −26.03 / −26.41 / −25.90 / −25.99 / −26.04 mm | 3.38 / 3.13 / 3.31 / 3.28 / 3.27 Hz | 16.6 / 14.4 / 12.8 % |

- **Statics:** FOM within +1.7 / −3.3 / +1.5 % of the measurements (COMSOL of Dubied
  et al. 2022: +2.5 / −2.7 / +1.2 %).
- **Frequencies:** the FOM underestimates f by 5–7 %; the reduction error (stiffer
  ROM/PROM) partly compensates this in cases 2 and 3.
- **Times:** build ROM 7.9 s, PROM m = 2 34 s, PROM m = 4 142 s; simulation 0.2–0.6 s
  against 531–673 s for the FOM (build 10–14 s).

**Basis study** (A_beam_model_variants.m, 20×4×5, 2 s, C at the static equilibrium,
PROM with m = 2, errors vs the FOM for cases 1 / 2 / 3; time-response error = RMS of the
tip difference / peak deflection):

| Model | nVM | MD | DOFs | Static error | f error | Time-response error | Build / simulation |
|---|---|---|---|---|---|---|---|
| ROM | 1 | yes | 2 | +2.2 / −3.0 / −7.8 % | 0 / +6 / +24 % | 1 / 17 / 27 % | 2.8 / 0.15 s |
| ROM | 2 | no | 2 | −77 / −88 / −91 % | +181 / +313 / +386 % | 44 / 51 / 54 % | 1.5 / 0.12 s |
| ROM | 2 | yes | 5 | −0.2 / −1.7 / −3.3 % | 0 / +3 / +8 % | 0 / 9 / 22 % | 3.3 / 0.14 s |
| ROM | 4 | no | 4 | −77 / −87 / −90 % | +178 / +308 / +380 % | 43 / 51 / 54 % | 1.7 / 0.12 s |
| **ROM** | **4** | **yes** | **14** | 0.0 / −1.0 / −1.9 % | 0 / +2 / +6 % | 0 / 7 / 17 % | 6.9 / 0.19 s |
| ROM | 6 | yes | 27 | 0.0 / −0.9 / −1.6 % | 0 / +2 / +5 % | 0 / 7 / 14 % | 24 / 0.41 s |
| PROM | 4 | no | 12 | −61 / −76 / −81 % | +83 / +162 / +203 % | 35 / 45 / 49 % | 7.5 / 0.16 s |
| **PROM** | **4** | **yes** | **22** | 0.0 / −0.9 / −1.6 % | 0 / +2 / +5 % | 0 / 7 / 14 % | 35 / 0.27 s |
| PROM | 6 | yes | 39 | 0.0 / −0.8 / −1.2 % | 0 / +2 / +4 % | 0 / 6 / 12 % | 249 / 2.0 s |

- **Modal derivatives are essential:** with vibration modes only, the model is 4–10×
  too stiff in large deflection (more modes without MDs barely help).
- **Case 1** is exact from 2 modes on. The loaded cases converge slowly with the number
  of modes.
- **Cost:** the tensor cost grows roughly with the fourth power of the basis size. With
  the first-order DpROM tensors, the 39-DOF PROM builds in 249 s (1147 s with the full
  second-order tensors).

**Number of shape parameters** (20×4×5, nVM = 4 + MD, 2 s, C static):

| m | DOFs | Build | Static error | Time-response error | Simulation | Simulation with sensitivities |
|---|---|---|---|---|---|---|
| 0 (ROM) | 14 | 7.5 s | 0.0 / −1.0 / −1.9 % | 0 / 7.1 / 16.6 % | 0.19 s | – |
| 2 | 22 | 34 s | 0.0 / −0.9 / −1.6 % | 0 / 6.5 / 14.4 % | 0.27 s | 2.6 s |
| 4 | 30 | 140 s | 0.0 / −0.9 / −1.4 % | 0 / 6.1 / 12.8 % | 0.58 s | 7.7 s |

- The shape sensitivities also enrich the basis, so the nominal accuracy improves
  slightly with m.
- The build cost grows about 4× from m = 2 to m = 4; the simulation stays below 1 s
  (below 8 s with the trajectory sensitivities).

**Mesh study** (cases 1 / 3, 0.5 s, nVM = 4, PROM m = 2, C static):

| Mesh | Elements | FOM DOFs | Case 3 static: FOM / ROM / PROM | Time-response error, case 3: ROM / PROM | Simulation: FOM / ROM / PROM | Build: FOM / ROM / PROM |
|---|---|---|---|---|---|---|
| 10×2×5 | 100 | 1 890 | −25.97 / −25.39 / −25.42 mm | 9.9 / 8.7 % | 30 / 0.06 / 0.08 s | 2–3 / 1.5 / 8 s |
| **20×4×5** | 400 | 6 540 | −26.41 / −25.90 / −25.99 mm | 9.2 / 7.7 % | 163–166 / 0.06 / 0.08 s | 10–14 / 6.9 / 35 s |
| 30×6×5 | 900 | 13 950 | −26.55 / −25.99 / −26.10 mm | 10.2 / 8.7 % | 456–466 / 0.06 / 0.08–0.10 s | 26–37 / 17 / 81 s |
| 30×6×10 | 1800 | 26 100 | −26.54 / −26.05 / −26.14 mm | 9.3 / 7.8 % | 1088–1127 / 0.06 / 0.08 s | 65–90 / 46 / 174 s |

- **Case 1:** time-response error ≤ 0.1 % on every mesh.
- **FOM convergence:** 20×4×5 is within 0.5 % of 30×6×10 (statics).
- **Reduction error:** it does not depend on the mesh, nor does the ROM/PROM simulation
  time.
- **Speed-up of the simulation:** about 400× at 100 elements and about 14 000× at 1800.
  The FOM cost grows roughly with elements^1.2.
- **Build cost:** the PROM build costs less than a sixth of one 0.5 s FOM simulation
  at 1800 elements.

**Basis enrichment diagnostic** (ROM, nVM = 4 + MD, 20×4×5, 2 s). This is not a method:
the enrichment uses FOM solutions.

| Enrichment | DOFs | Static error | f error | Time-response error |
|---|---|---|---|---|
| none | 14 | 0.0 / −1.0 / −1.9 % | 0 / +2.3 / +5.8 % | 0 / 7.1 / 16.6 % |
| + linear static response to the hanging weight | 15 | 0.0 / −1.0 / −1.9 % | 0 / +2.3 / +5.8 % | 0 / 7.1 / 16.5 % |
| + FOM nonlinear static solutions of cases 2 and 3 | 16 | 0.0 / 0.0 / 0.0 % | 0 / +0.1 / +2.6 % | 0 / 0.3 / 9.9 % |

- **Local deformation under the loaded edge** is not the cause: the linear tip
  response changes nothing.
- **Large-deflection content** is the cause: the modal derivatives (second order) do
  not span the deformed shape at 17–26 mm tip deflection. With the static solutions,
  the statics are exact (as expected, since they are in the basis), and the case 2
  dynamics become exact.
- **Case 3** keeps +2.6 % frequency error, so oscillating about such a deformed state
  also needs tangent directions about that state.
- **Pitfall:** with the case 3 static solution alone, the ROM static solver converges
  to a spurious equilibrium (−26.03 mm), although the FOM solution is also an
  equilibrium of the ROM (residual 1e-11). One large-amplitude shape adds equilibria to
  the reduced SVK model.

## Shape sensitivities (B_beam_finite_difference.m)

Shape parameters: relative height ξ_H and width ξ_W (`beam_shape_variations.m`).
PROM with nVM = 4, at the nominal shape.

**Static sensitivity** of the tracked deflection, PROM vs central finite differences of
the FOM (ε = 0.01):

| Case | Parameter | PROM | FOM | Difference |
|---|---|---|---|---|
| 1 | ξ_H | 12.133 mm | 12.124 mm | +0.1 % |
| 1 | ξ_W | 0.344 mm | 0.342 mm | +0.4 % |
| 3 | ξ_H | 63.177 mm | 64.123 mm | −1.5 % |
| 3 | ξ_W | 19.823 mm | 20.483 mm | −3.2 % |

- **Case 1:** exact. The differences in case 3 have the size of the known ROM error
  in that case.
- **Relative sensitivities (dw/dξ)/w:**
  - Case 1: [−1.81, −0.05]. Euler–Bernoulli under self-weight gives [−2, 0]; the
    difference comes from shear (L/H ≈ 3.3).
  - Case 3: [−2.43, −0.77], between the self-weight scaling [−2, 0] and the tip-load
    scaling [−3, −1].

## Shape optimisation, level 1: lightest beam that is stiff enough (B_beam_light_beam_static.m)

**Problem.** Minimise the cross-sectional area W·H such that the tip deflection under the
self-weight and a 10 g payload grows by at most 20 % compared with the nominal beam, with
ξ_H, ξ_W ∈ [−0.3, 0.3].

> **To be rerun (03/12/2026).** The self-weight is now included (the `gBeam` option was
> removed from the code). The results below are from the previous formulation, in which
> the beam was weightless and only the payload deflection was constrained, and from the
> old step rule (clip).

- **Linearity:** the nonlinear FOM deflection is +0.76 % above the linear one.
- **Algorithm:** that of the fish (`optimise_shape_beam_static.m`): gradient descent,
  log barriers, bounds clipped 2.5 % inside, first-order update between PROM rebuilds.
- **Settings:** step 0.2, barrier weights 1000 (bounds) and 100 (deflection), a rebuild
  every 5 iterations or when ξ moved by more than 0.1. They were tuned on the
  Timoshenko formula.
- **Starts:** three feasible initial shapes, including the nominal beam. Figures and
  tables are made by `B_beam_figures.m`.

| Method / start | ξ_H | ξ_W | Area | δ/δ₀ (FOM) | Iterations / rebuilds / time |
|---|---|---|---|---|---|
| Euler–Bernoulli | +0.060 | −0.300 | 0.742 | – | – |
| Timoshenko | +0.063 | −0.300 | 0.744 | 1.219 | – |
| PROM, start (0, 0) | +0.077 | −0.298 | 0.755 | 1.173 | 21 / 6 / 610 s |
| PROM, start (+0.25, −0.20) | +0.077 | −0.299 | 0.755 | 1.174 | 15 / 4 / 364 s |
| PROM, start (−0.10, +0.25) | +0.076 | −0.299 | 0.755 | 1.175 | 93 / 20 / 1774 s |

- **Same optimum from all starts:** 24.5 % less material. The width is at its bound
  and the height is +7.7 %. Both the width bound and the deflection limit are active.
- **Feasibility in the FOM:** the PROM optima satisfy the limit (1.17 ≤ 1.2; the
  barrier keeps them about 2 % inside). The Timoshenko optimum slightly violates it in
  the FOM (1.219).
- **Convergence:** the descent zig-zags near the constraint, because the barrier
  gradient becomes large there. The short-wide start then crawls along the constraint
  with halved steps, hence its 93 iterations.
