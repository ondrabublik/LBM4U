---
name: lbm4u-euler-fibres-odf
description: Set up, run, check and evaluate the orientation resolved Eulerian fibre model (problemID 43, ODF-LBM) of the cLBMnet / LBM4U free-surface solver - fibres or flakes described by the number of fibres in each orientation of a geodesic grid (orientationLevel, M = 21/81/321 orientations) instead of a closure of the orientation tensor, D3Q7 LBM transport per orientation, finite-volume Jeffery rotation and Folgar-Tucker rotary diffusion (orientationScheme upwind/MUSCL), inertialess settling with the mobility of every orientation, fibre stress in the liquid with the exact fourth moment (fiberStress, fiberParticleNumber), init/orientation or init/odf files. Use it whenever the user works with problemID 43, needs fibre orientation without closure error, the fibre-induced viscosity or anisotropic stress, multi-peak orientation distributions, or compares 43 with 42 / 33 / 22 - also in Czech ("vlákna", "rozdělení orientací", "ODF", "orientační populace", "napětí od vláken", "viskozita suspenze vláken", "problemID 43"). Use with lbm4u-euler-lbm (transport and particleDiffusivity), lbm4u-euler-fvm-spheroids (orientation physics), lbm4u-particles and lbm4u-free-surface.
---

# Orientation resolved fibres (problemID 43, ODF-LBM)

Every cell holds the number of fibres N_k in each of M orientations p_k of a geodesic grid on the half sphere (a fibre
has no head and tail). Space is an advection-diffusion LBM per orientation, orientation space finite volumes; the
orientation tensor A, the fourth moment A4 and the stress follow exactly from N_k, there is **no closure**. Case files and
running: **lbm4u-free-surface**; the transport parameters are those of **lbm4u-euler-lbm** (problemID 4), the
orientation physics that of **lbm4u-euler-fvm-spheroids** (33). Code: `BlockFreeSurfaceEulerFiberODFLBM.cpp`,
`OrientationGrid.cpp`, stress hook `BlockFreeSurface::extraStress`. Mathematical model: `docs/math/matematicky_popis.pdf`
section 7.6 and `.claude/skills/lbm4u-particles/references/models.md` section 10; the full design with the prototype
verification is the local `docs/math/model_vlakna_ODF.pdf` (not in the repository).

## When to use it

* Partly aligned fibres (r ≈ 2-20, small C_I) where the closure of 33/42 overpredicts alignment: in simple shear,
  r = 10, C_I = 0.01, the hybrid closure gives A11 = 0.88 while the resolved distribution gives 0.71.
* The fibre stress (suspension viscosity, normal stresses) is needed - it depends on A4, which only this model has exactly.
* Every orientation settles with its own velocity (dispersion of inclined fibres), multi-peak distributions.
* Not for: individual trajectories (22), very sharp orientation distributions at C_I = 0 on a coarse grid (needs s ≥ 3),
  large meshes with tight memory (≈ 11 kB per cell at s = 2), 2D lattices (3D only: model 315 or 319).

## Parameters (`parameters.txt`)

| Parameter | Default | Meaning |
|---|---|---|
| `problemID` | – | `43` |
| `particleDiameter`, `particleDensity` | required | volume-equivalent diameter d [m], density [kg/m³] |
| `particleDiffusivity` | required | D_t [m²/s] of the D3Q7 transport, D_lat = D / Cvis, tau- = 0.5 + 4 D_lat (TRT; ≈ 0.001 lattice-wise as for problemID 4, smaller values give undershoots at sharp fronts) |
| `frontDiffusivity` | 0 | extra D [m²/s] at steep fronts, times the dimensionless front indicator of problemID 4 |
| `overpackDiffusivity` | 0 | extra diffusion above 0.74 packing (lattice units) |
| `particleAspectRatio` | 1 | r (> 1 fibres, < 1 flakes) |
| `orientationDiffusion` | 0 | Folgar-Tucker C_I |
| `orientationLevel` | 2 | grid s: M = 5·4^s + 1 = 6, 21, **81**, 321, 1281 |
| `orientationScheme` | 1 | 0 upwind (robust, very diffusive), 1 MUSCL + Barth-Jespersen (default) |
| `orientationCFL` | 0.5 | CFL of the rotation sub-steps |
| `adeMagic` | 0.25 | TRT Λ of the D3Q7 transport |
| `fiberStress` | 0 | 0 none, 1 explicit, **2 implicit** (recommended when used) |
| `fiberParticleNumber` | r²/(3 ln 2r) | N_p of the stress (dilute slender-body estimate, 0 for r ≤ 1; calibrate for semi-dilute) |
| `fiberRotation` | 1 | 0 freezes the orientations (tests only) |
| `gravityRotationOmega`, `fluidGravity` | | as problemID 4 |

`orientationClosure` is read but not used.

## Initial state

* `init/concentration<tag>.txt` - number of fibres per cell (as 4/42).
* `init/orientation<tag>.txt` - A per cell (`A11 A22 A33 A12 A13 A23`); the distribution is the Bingham distribution
  `ψ ~ exp(B : p p)` whose discrete A matches it exactly (always positive); a fully aligned A puts all fibres into the
  nearest grid orientation (for s ≥ 1 the axes are grid orientations). `make_case.py` writes it as for 33/42.
* `init/odf<tag>.txt` - optional, M values N_k / c per cell (grid order, see `OrientationGrid::p`).
* Without files: isotropic (A = I/3 exactly).

## Choosing s and the scheme

From the 0D tests (simple shear, r = 10, C_I = 0.01, MUSCL): s = 2 → A11 0.696, A12 0.071; s = 3 → 0.706, 0.065;
reference s = 4 → 0.707, 0.065. Upwind is far worse (A12 error > 50 % even at s = 3). Use s = 2 by default, s = 3 for
small C_I or quantitative stress, s = 1 only for debugging or large cases. Cost per cell and step ≈ 5-20× the liquid
(s = 2); memory 14 M + 3 M doubles per cell.

## Physics and numerics (summary)

* Transport per orientation: `g_ik^eq = w_i N_k (1 + e_i · v_k / cs²)`, D3Q7 (w0 = 1/4, w = 1/8, cs² = 1/4), TRT with
  tau- from D_t (plus the front term with `frontDiffusivity` and the packing term of problemID 4), tau+ from Λ. Walls and gas bounce back.
* Inertialess fibres: `v_k = u + M(p_k) (m − ρV) g`, the settling towards a wall is removed next to it; Stokes drag
  only (no Re correction). The liquid gets the weight with buoyancy `c (m − ρV) g` (no IBM).
* Rotation after the streaming: finite volumes on the Voronoi cells of the grid, exact arc integral of Jeffery's
  velocity (a uniform distribution stays uniform in a rigid rotation to round-off), rotary diffusion `C_I γ̇`, SSP-RK2
  with sub-steps. Σ N_k is conserved exactly; the change goes to the populations with w_i (no spatial flux).
* Stress: `σ_f = 2 μ φ N_p (A4 : D − (A : D) I / 3)`, φ = c V, added to the liquid equilibrium as `−9/2 w_i Q_i : σ_f`
  (works with BGK and TRT; with MRT the higher moments of that shift relax at other rates - prefer TRT). The implicit
  variant solves `(I + α 𝒜) D = D_0` per cell (exact steady stress); the explicit one uses D_0 and overpredicts
  by ≈ α 𝒜 (2.3 % at φ N_p = 0.5). In interface cells the stress is multiplied by the fill level.
* Refined meshes and free surface: the population exchange of problemID 4 runs for every orientation (`nComp = M`),
  drying cells hand their N_k to the liquid neighbours with the orientations kept.

## Checks and accuracy (tests `lbm_tests.exe fiber_odf` and `refinement_fiber_odf`)

* 0D: grid geometry, exact isotropy, conservation, uniform distribution in rigid rotation (3e-15), consistency with
  Folgar-Tucker (MUSCL s = 2: 2.8 %, s = 4: 0.13 %), shear steady state against the prototype, Jeffery period (1.8 %),
  positivity after 10⁴ steps, Bingham initialisation.
* Mesh: isotropic settling r = 3 within 1.1 % of the averaged Stokes mobility; inclined aligned fibres glide with the
  mobility of their orientation (drift ratio 0.983); a Couette cell follows the 0D operator to 1e-6; conservation
  1e-12 with free surface and on a refined mesh; stress: viscosity ratio in a half-filled Couette 1.233 (implicit) vs
  1.237 analytic.
* In a run: the console prints `nP` (must stay constant), the output has `concentration`, `orientation_tensor`,
  `orientation_direction`, `orientation_alignment`, `particle_velocity` (mean over the orientations).

## Limits

Inertialess fibres, Stokes settling, Jeffery rotation (creeping flow), isotropic rotary diffusion only (no ARD/RSC),
dilute stress theory (N_p is a parameter), one length and shape per run, no excluded-volume wall effect on the
orientation, 3D lattices only, first-order Lie splitting in time, inlets do not bring fibres in.
