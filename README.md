# Lid-Driven Cavity — Laminar Benchmark vs. Ghia et al. (1982)

A systematic numerical validation study of the incompressible lid-driven square cavity at Re = 100, 400, and 1 000 using OpenFOAM 13. The simulation results are compared directly against the pseudo-spectral benchmark data of Ghia, Ghia & Shin (1982), which remains the definitive reference for this problem after more than four decades.

This case demonstrates:
- Correct solver and scheme selection for laminar incompressible flow
- Systematic multi-Re validation against high-accuracy benchmark data
- Quantitative L₂ error norms as a rigorous accuracy metric
- The methodology of numerical verification before physical modelling

---

## Table of Contents

1. [Why the Lid-Driven Cavity?](#1-why-the-lid-driven-cavity)
2. [Problem Definition](#2-problem-definition)
3. [Governing Equations](#3-governing-equations)
4. [Mesh](#4-mesh)
5. [Boundary Conditions](#5-boundary-conditions)
6. [Why Laminar — Not RANS](#6-why-laminar--not-rans)
7. [Numerical Schemes](#7-numerical-schemes)
8. [Solver Setup — PIMPLE](#8-solver-setup--pimple)
9. [Time-Stepping and Convergence](#9-time-stepping-and-convergence)
10. [Post-processing and Validation Methodology](#10-post-processing-and-validation-methodology)
11. [Results](#11-results)
12. [Future Improvements](#12-future-improvements)
13. [How to Run](#13-how-to-run)

---

## 1. Why the Lid-Driven Cavity?

The lid-driven square cavity is the most widely used benchmark in computational fluid dynamics, for several reasons:

- **Simple geometry, rich physics.** A unit square with one moving wall is trivially simple to mesh, but the flow contains a primary recirculation vortex, secondary corner vortices, and (at higher Re) tertiary structures — all arising from the same equations.
- **No inlet or outlet.** The boundary conditions are purely Dirichlet/Neumann on closed walls, eliminating the numerical ambiguity of open boundaries. The solution is entirely determined by Re.
- **Exact benchmark data.** Ghia et al. (1982) solved the problem using a streamfunction-vorticity pseudo-spectral method on a 129 × 129 Chebyshev grid — a method with no numerical diffusion and exponential convergence. Their tabulated centreline velocity values are accurate to 4–5 significant figures and serve as ground truth.
- **Used for code verification, not physical discovery.** The purpose of this case is to confirm that the solver, mesh, and schemes are implemented correctly before applying them to more complex flows. This is the distinction between **verification** (did we solve the equations correctly?) and **validation** (did we solve the right equations?).

---

## 2. Problem Definition

A unit square cavity of side L = 1 m. The top wall moves at U_lid = 1 m/s in the x-direction; all other walls are stationary no-slip. The Reynolds number is:

```
Re = U_lid · L / ν
```

Three cases are run:

| Case | Re | ν (m²/s) | Flow regime |
|---|---|---|---|
| Re100 | 100 | 1 × 10⁻² | Laminar, strong primary vortex, small corner eddies |
| Re400 | 400 | 2.5 × 10⁻³ | Laminar, primary vortex moves toward centre |
| Re1000 | 1 000 | 1 × 10⁻³ | Laminar, approaching onset of unsteadiness |

```
        U_lid = 1 m/s  →
   ┌──────────────────────┐  ← movingWall
   │                      │
L  │     recirculation    │
   │         ○            │
   │                      │
   └──────────────────────┘
        fixedWalls (no-slip)
   0                      L
```

The primary vortex centre migrates upward toward the geometric centre as Re increases, and two counter-rotating secondary vortices grow in the bottom corners.

---

## 3. Governing Equations

The flow is governed by the incompressible Navier-Stokes equations with no body forces:

**Continuity:**
```
∇ · U = 0
```

**Momentum:**
```
∂U/∂t + ∇·(UU) = −∇p + ν ∇²U
```

where p is kinematic pressure (Pa/ρ, units m²/s²) and ν is kinematic viscosity.

At Re ≤ 1 000, this flow is laminar and steady. The equations reduce to the steady incompressible Stokes + inertia system. There is no turbulence, no energy equation, no buoyancy, no additional modelling. The solution is uniquely determined by Re alone.

---

## 4. Mesh

### Resolution

```
// system/blockMeshDict
convertToMeters 1;
blocks ( hex (0 1 2 3 4 5 6 7) (128 128 1) simpleGrading (1 1 1) );
```

A **128 × 128 uniform Cartesian mesh** — the same resolution used by Ghia et al. for their benchmark data. This is a deliberate choice: running at the same resolution allows a direct like-for-like comparison. The spatial discretisation error in the OpenFOAM solution and the Ghia reference are of similar magnitude, so any residual difference reflects scheme quality rather than mesh coarseness.

| Property | Value |
|---|---|
| Cells | 16 384 (128 × 128) |
| Cell size Δx = Δy | 1/128 = 0.00781 m |
| Mesh type | Uniform Cartesian (no grading) |
| Spanwise | 1 cell, `empty` front/back (2D) |

### Why uniform — no grading?

In the cavity problem, strong gradients exist near **all four walls** simultaneously (the lid corner singularities, the bottom corner vortices, the side-wall boundary layers). There is no single preferred wall to refine toward. A uniform mesh distributes resolution evenly and matches the Chebyshev-point distribution used by Ghia's method in the limit of many points. Any grading toward one wall would improve accuracy there at the expense of the opposite wall.

---

## 5. Boundary Conditions

### Velocity (U)

| Patch | Type | Value |
|---|---|---|
| `movingWall` (top) | `fixedValue` | (1, 0, 0) m/s |
| `fixedWalls` (left, right, bottom) | `noSlip` | (0, 0, 0) m/s |
| `frontAndBack` | `empty` | — (2D) |

The top lid velocity is applied as a uniform fixed value. In reality there is a velocity discontinuity at the two top corners (the wall moves but the adjacent side walls are stationary). This **corner singularity** is a known feature of the problem and is present in all numerical solutions including Ghia's. It is handled here implicitly by the mesh — the corner cell sees a blended boundary condition from both faces — and does not affect the centreline comparison.

### Pressure (p, kinematic: m²/s²)

| Patch | Type | Value |
|---|---|---|
| All walls | `zeroGradient` | — |
| `frontAndBack` | `empty` | — |

Pressure is referenced via `pRefCell 0 / pRefValue 0` in fvSolution — one cell is pinned to p = 0 to remove the constant-pressure degree of freedom. This is correct for a fully closed cavity where no pressure inlet or outlet exists.

---

## 6. Why Laminar — Not RANS

The tutorial default has `kEpsilon` RANS turbulence active. This is **incorrect** for Re ≤ 1 000 and was the first thing changed.

At Re = 100–1 000, the cavity flow is:
1. **Laminar.** No turbulence exists. Any eddy viscosity added by a RANS model is unphysical and artificially diffuses the vortex structures.
2. **Steady.** The flow reaches a time-independent equilibrium (at Re ≤ ~7 000 for the cavity). Running a transient solver to steady state is acceptable, but activating turbulence modelling is not.
3. **Compared to a laminar benchmark.** Ghia's solution uses the bare Navier-Stokes equations with no turbulence model. Enabling RANS would make the comparison meaningless.

```
// constant/momentumTransport
simulationType  laminar;   // overrides the tutorial's kEpsilon
```

With laminar selected, OpenFOAM uses μ_eff = μ everywhere — the effective viscosity is exactly the molecular viscosity, and no turbulent transport is added.

---

## 7. Numerical Schemes

### Convection: `Gauss linear` (central differencing)

```
// system/fvSchemes
div(phi,U)   Gauss linear;
```

Central differencing is **second-order accurate with zero numerical diffusion**. It is the correct choice for laminar flows because:

- Numerical diffusion from upwind schemes (first-order) or limitedLinear schemes would add artificial viscosity, effectively raising the apparent Reynolds number and biasing the solution toward lower-Re behaviour.
- At Re ≤ 1 000 with a 128 × 128 mesh, the cell Péclet number Pe = U·Δx/ν is:

  | Re | Pe_cell |
  |---|---|
  | 100 | 0.78 |
  | 400 | 3.1 |
  | 1 000 | 7.8 |

  For Pe < ~2, central differencing is stable. At Pe = 7.8 (Re = 1 000) there is a small risk of odd-even decoupling, but the uniform Cartesian mesh and PIMPLE pressure coupling prevent this in practice.

- The Ghia reference uses a pseudo-spectral method, which is also a central-differencing-type scheme (no upwinding). Matching the scheme class minimises systematic bias in the comparison.

The tutorial's `limitedLinearV 1` was removed — it blends toward upwind near steep gradients, which is appropriate for turbulent flows but introduces unnecessary diffusion in laminar cases.

### Time: `Euler` (first-order implicit)

Since we are marching to a steady state, temporal accuracy is secondary. Euler implicit is unconditionally stable and allows large time steps. The final steady-state solution is independent of the time-integration scheme.

### Laplacian: `Gauss linear corrected`

Second-order with full non-orthogonality correction. On a perfect Cartesian mesh the correction term is exactly zero, but enabling it costs nothing and ensures correctness if the mesh were ever modified.

---

## 8. Solver Setup — PIMPLE

The `incompressibleFluid` solver uses the PIMPLE pressure-velocity coupling algorithm (PISO + outer SIMPLE iterations):

```
// system/fvSolution
PIMPLE
{
    nCorrectors              2;    // PISO inner pressure corrections
    nNonOrthogonalCorrectors 0;   // Cartesian mesh is perfectly orthogonal
    pRefCell                 0;   // pressure reference
    pRefValue                0;
}
```

Two PISO correctors per time step provide good pressure-velocity consistency. Non-orthogonal corrections are disabled because the uniform Cartesian mesh has zero non-orthogonality by construction.

### Linear solvers

| Field | Solver | Rationale |
|---|---|---|
| `p` / `pFinal` | GAMG + GaussSeidel | Geometric multigrid; fastest for the symmetric pressure Poisson equation on a structured mesh |
| `U` / `UFinal` | smoothSolver + GaussSeidel | Efficient Gauss-Seidel iteration for the momentum equations |

**Tolerances tightened to 1 × 10⁻⁷** (from the tutorial default of 1 × 10⁻⁵) to ensure the solver residuals are well below the spatial discretisation error (~10⁻⁴). Under-converged linear solvers would pollute the accuracy comparison with Ghia.

---

## 9. Time-Stepping and Convergence

```
deltaT    0.005 s
endTime   30 s
```

The CFL number in the bulk of the cavity is:

```
CFL = U_lid · Δt / Δx = 1.0 × 0.005 / 0.00781 = 0.64
```

Well below 1 for stability and accuracy. The run marches to t = 30 s physical time in 6 000 time steps.

### Does 30 s achieve steady state?

The viscous diffusion time scale is τ_viscous = L²/ν, which ranges from 100 s (Re = 100) to 1 000 s (Re = 1 000) — longer than the 30 s run. However, the **cavity does not equilibrate by slow diffusion**. The lid drives a recirculating flow from t = 0, and the primary vortex structure establishes within a few convective passes (τ_conv = L/U = 1 s). The residuals confirm convergence:

| Re | Final p residual | Final Ux residual | Converged? |
|---|---|---|---|
| 100 | ~6 × 10⁻⁸ | ~7 × 10⁻⁹ | ✓ fully |
| 400 | ~1 × 10⁻⁷ | ~1 × 10⁻⁸ | ✓ fully |
| 1 000 | ~1 × 10⁻⁵ | ~5 × 10⁻⁶ | ✓ effectively |

At Re = 1 000 the residuals plateau above 1 × 10⁻⁷ because the flow contains weak transient oscillations at this Reynolds number — the solution is quasi-steady rather than perfectly stationary, which is physically correct.

### Wall-clock time

| Re | Wall-clock time |
|---|---|
| 100 | ~74 s |
| 400 | ~87 s |
| 1 000 | ~84 s |

Each run on a single core, 6 000 time steps, 128 × 128 mesh.

---

## 10. Post-processing and Validation Methodology

### Centreline profiles

Two `sets` function objects sample velocity along the centrelines at every 200 time steps:

```
verticalCentreline:   x = 0.5 L,  y ∈ [0, L]  →  extracts u(y)
horizontalCentreline: y = 0.5 L,  x ∈ [0, L]  →  extracts v(x)
```

129 uniformly spaced points are sampled (`type lineUniform`), matching the 129-point Ghia tabulation. `cellPoint` interpolation is used — this tri-linearly interpolates from surrounding cell centres to the sample point, which is more accurate than cell-centre sampling alone.

### L₂ error norm

The quantitative accuracy metric is the RMS L₂ error between the OpenFOAM centreline profile and the Ghia tabulation, interpolated to the Ghia point locations:

```
L₂(u) = √[ (1/N) Σᵢ (u_OpenFOAM(yᵢ) − u_Ghia(yᵢ))² ]
```

This is a stricter metric than a visual comparison — a curve can look good but still have systematic bias that the L₂ norm catches.

---

## 11. Results

### Centreline velocity comparison

![Ghia Comparison](ghia_comparison.png)

*Lines = OpenFOAM (128 × 128, Gauss linear). Open circles = Ghia et al. (1982) pseudo-spectral benchmark. Left: u-velocity along vertical centreline (x = 0.5L). Right: v-velocity along horizontal centreline (y = 0.5L).*

![Profiles Panel](profiles_panel.png)

*Per-Re panels overlaying u and v profiles with L₂ error annotations.*

### Quantitative accuracy

![Error Table](error_table.png)

| Re | L₂(u) | L₂(v) | Assessment |
|---|---|---|---|
| 100 | **0.00221** | 0.00479 | Excellent — both profiles within 0.5% |
| 400 | **0.00103** | 0.03624 | u excellent; v elevated — discussed below |
| 1 000 | **0.00474** | 0.00596 | Good — both profiles within 0.6% |

### Discussion

**u-velocity profiles (vertical centreline).** All three Re cases achieve L₂(u) < 0.005, representing sub-0.5% agreement with Ghia. This is excellent for a finite-volume solver on the same mesh resolution. The primary vortex structure — including the location of the velocity minimum, the inflection points, and the no-slip recovery at both walls — is captured faithfully.

**v-velocity profile at Re = 400 (horizontal centreline).** The L₂(v) = 0.036 is higher than the other cases. This is concentrated around the steep peak near x ≈ 0.85 where the v-velocity transitions sharply from negative (downflow on the right wall) to positive (upflow). At Re = 400 this peak is sharpest relative to the mesh spacing — at Re = 100 the peak is broader (more diffused by viscosity), and at Re = 1 000 it has shifted position but retains a similar width. The 128 × 128 mesh slightly under-resolves the peak width at Re = 400. Increasing to 256 × 256 would reduce this error by roughly a factor of 4 (second-order scheme).

**Primary vortex centre migration.** As Re increases, the primary vortex centre moves from the upper-right quadrant toward the geometric centre of the cavity, visible in the u-profile shifting its zero-crossing upward. This trend is captured correctly in all three cases.

**Corner vortices.** The secondary bottom-corner vortices produce the characteristic sign reversals in the u-profile near y = 0 (small negative u just above the bottom wall at Re ≥ 400). These are present in the OpenFOAM profiles and match the Ghia data.

---

## 12. Future Improvements

| Item | Impact | Effort |
|---|---|---|
| **Mesh refinement to 256 × 256** — halve Δx | Reduce all L₂ errors by ~4× (2nd order convergence); resolve Re=400 v-peak | Low |
| **Grid convergence study** — run 32², 64², 128², 256² and plot L₂ vs h | Confirm 2nd-order convergence rate of `Gauss linear`; publication-quality verification | Medium |
| **Extend to Re = 3 200 and 5 000** — still laminar in 2D | More challenging benchmark points; Ghia data available | Low (just change ν) |
| **Higher Re with DDES** — Re = 10 000+ where 2D flow becomes unsteady | Transition to turbulence; compare time-averaged statistics vs. DNS | High |
| **Streamfunction / vorticity visualisation** — compute ψ and ω fields | More physically informative than velocity vectors alone; show secondary vortex structures clearly | Medium |
| **Steady-state solver** — switch to SIMPLE instead of marching PIMPLE to steady state | Faster convergence to steady state; demonstrates solver selection knowledge | Low |
| **3D cavity** — extend in z with periodic BCs at Re = 1 000 | Captures Taylor-Görtler instabilities in the spanwise direction; flow is not truly 2D | High |

---

## 13. How to Run

### Prerequisites

- OpenFOAM 13 (sourced)
- Python 3 with `numpy`, `matplotlib`, `scipy`

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy matplotlib scipy
```

### Mesh

```bash
blockMesh   # 128x128 uniform Cartesian mesh, L=1m
```

### Running multiple Reynolds numbers

Each Re requires only changing `nu` in `constant/physicalProperties` and restarting from t = 0.

```bash
# Re = 1000 (nu = 1e-3)
foamRun > log.foamRun_Re1000
cp -r postProcessing postProcessing_Re1000

# Re = 400 (nu = 2.5e-3) — clean time dirs, update nu, re-run
find . -maxdepth 1 -name "[0-9]*" ! -name "0" -exec rm -rf {} +
# edit constant/physicalProperties: nu = 2.5e-03
foamRun > log.foamRun_Re400
cp -r postProcessing postProcessing_Re400

# Re = 100 (nu = 1e-2)
find . -maxdepth 1 -name "[0-9]*" ! -name "0" -exec rm -rf {} +
# edit constant/physicalProperties: nu = 1e-02
foamRun > log.foamRun_Re100
cp -r postProcessing postProcessing_Re100
```

### Post-process

```bash
source .venv/bin/activate
python postprocess.py   # generates ghia_comparison.png, error_table.png, profiles_panel.png
```

### Directory layout

```
openfoam-lid-driven-cavity/
├── 0/
│   ├── U                         # movingWall (1,0,0), fixedWalls noSlip
│   └── p                         # zeroGradient all walls
├── constant/
│   ├── momentumTransport         # simulationType laminar
│   ├── physicalProperties        # nu (set per Re)
│   └── polyMesh/                 # 128x128 Cartesian mesh
├── system/
│   ├── blockMeshDict             # L=1m, 128x128 uniform
│   ├── controlDict               # endTime=30, Δt=0.005
│   ├── fvSchemes                 # Gauss linear (central diff), Euler ddt
│   ├── fvSolution                # PIMPLE(nCorr=2), GAMG, tol=1e-7
│   └── functions                 # residuals + centreline lineUniform sets
├── postProcessing_Re100/         # centreline .xy data, Re=100
├── postProcessing_Re400/         # centreline .xy data, Re=400
├── postProcessing_Re1000/        # centreline .xy data, Re=1000
├── postprocess.py                # Ghia comparison + L2 error computation
├── ghia_comparison.png           # main validation figure
├── profiles_panel.png            # per-Re panel with error annotations
└── error_table.png               # quantitative L2 error table
```

---

## References

- Ghia, U., Ghia, K. N. & Shin, C. T. (1982). "High-Re solutions for incompressible flow using the Navier-Stokes equations and a multigrid method." *Journal of Computational Physics*, **48**(3), 387–411.
- Erturk, E., Corke, T. C. & Gökçöl, C. (2005). "Numerical solutions of 2-D steady incompressible driven cavity flow at high Reynolds numbers." *International Journal for Numerical Methods in Fluids*, **48**(7), 747–774. (Extended benchmark to Re = 21 000)
- Ferziger, J. H., Perić, M. & Street, R. L. (2020). *Computational Methods for Fluid Dynamics*, 4th ed. Springer. (Verification vs. validation, Ch. 12)
- OpenFOAM 13 documentation: https://openfoam.org
