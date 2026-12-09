# Review of the MATLAB Assignment 3 submission

Reviewed 19 October 2026 against `AM5630_Assignment (2).pdf`, both sets of MATLAB scripts and data, the exported midlines, and the submitted PDF report.

**Verdict: the folder should not be submitted unchanged.** The solvers agree with each other, but there are concrete boundary-assembly and mass-conservation errors. The reported 14.5% heat imbalance is reproducible and has an identifiable implementation cause. It should not be presented as an unavoidable discretization error.

The original MATLAB files, data, exported results, and report PDF were left unchanged. This document records the review; it is not a corrected assignment report.

## Verification method and limits

MATLAB and Octave were unavailable in this environment. I inspected the MATLAB source and reproduced its arithmetic, loop ordering, boundary updates, stopping statistic, and heat audit in a standalone C++ translation. This is not a native MATLAB execution or a complete MATLAB compatibility check.

The translation reproduces all four supplied midline files to approximately 1e-13 in temperature and reproduces the report's fine-grid iteration counts. This strongly supports the numerical findings below. Source locations refer to the original MATLAB files; the 25- and 50-cell versions of each solver are text-identical.

| Mesh / solver | Iterations at coded tolerance 1e-3 | Flow-weighted outlet temperature | Reported boundary-transport imbalance |
|---|---:|---:|---:|
| 25 x 25 GS | 1892 | 40.15328259 | 14.51491895% |
| 25 x 25 TDMA | 1014 | 40.15306919 | 14.51468964% |
| 50 x 50 GS | 8308 | 38.76523284 | 12.76164411% |
| 50 x 50 TDMA | 4470 | 38.76511474 | 12.76158110% |

These values reproduce the existing implementation; they are **not validated physical answers**. Boundary transport quantities computed using Gamma = k/cp have units of heat rate divided by cp, rather than watts unless cp is supplied.

## 1. High priority: hot-wall diffusion is counted twice

Locations: `data and codes/mesh25_given/convectiondiffusionGS.m`, lines 130–136, 152–153 and 167; `convectiondiffusionTDMA.m`, lines 139–144, 160, 175 and 206. The same error occurs in both fine-grid scripts.

At the impermeable right wall, let

```
Db = Gamma * dy / (x_wall - x_P).
```

This denominator is already the centre-to-wall half-cell distance. On the supplied coarse mesh the wall-normal velocity is essentially zero, so the scripts set both `aE = Db` and `aE_bc = Db`. Both enter the diagonal, and the right-hand side receives both `aE*T_boundary` and `aE_bc*T_right`. Once the boundary node is set to `T_right`, the resulting wall contribution is

```
2*Db*(T_P - T_right).
```

The physical diffusive wall contribution is `Db*(T_P - T_right)`, which is also what the scripts' heat audit computes (GS lines 233–238; TDMA lines 271–276). The equations therefore impose twice the conductance used in their own conservation check.

**Required correction:** impose the centre-to-wall conductance once. With the existing explicit boundary-source arrangement, set the eliminated boundary-neighbour coefficient to zero and add `Db` to the diagonal and `Db*T_right` to the source once. Do not simply double the postprocessed wall heat to hide the discrepancy.

There is a smaller inlet inconsistency as well. GS lines 110–115 / TDMA lines 118–123 use `aW_bc = max(Fw, Db + Fw/2, 0)`, while the diagonal separately includes `-Fw`. The implied inlet boundary transport is

```
(aW_bc - Fw)*(T_P - T_inlet) - Fw*T_inlet.
```

The heat audit instead uses

```
Db*(T_P - T_inlet) - Fw*T_inlet.
```

For a prescribed inlet face temperature, direct boundary-flux assembly gives the latter expression. With this diagonal convention and `aW = 0`, that corresponds to `aW_bc = Db + Fw`. The interior hybrid coefficients do not need changing to make this boundary treatment consistent.

To isolate the cause, I tested these changes only in the external translation, on the coarse mesh with a tight stopping tolerance:

| Diagnostic assembly | Physical boundary-transport sum |
|---|---:|
| Original | +1.37745188476 |
| Remove duplicate right-wall conductance | +0.00422832240 |
| Also make inlet transport consistent | -3.10e-9 |

These diagnostics identify the boundary-accounting defect. They do **not** constitute a complete corrected model: the mass-continuity problem below remains, and the temperature bounds still fail. No diagnostic changes were applied to the submission scripts.

## 2. High priority: the face mass fluxes violate the assignment's continuity condition

Locations: GS lines 84–92 and 152; TDMA lines 92–100 and 160.

The assignment explicitly requires `DeltaF = Fe - Fw + Fn - Fs = 0`. Using the face fluxes actually assembled by the scripts, including their boundary overrides, I obtain:

| Mesh | Maximum absolute cell mass imbalance |
|---|---:|
| 25 x 25 | 0.00508303887734 |
| 50 x 50 | 0.00603456680661 |

Adding `DeltaF` to the scalar diagonal retains the conservative transport equation for the supplied non-solenoidal fluxes; it does not enforce incompressible mass conservation. In particular, a spatially constant temperature is no longer preserved in a cell with nonzero `DeltaF`.

For the coarse GS baseline, **interior** temperatures range from **19.22687876 to 50.61550175**, outside the prescribed 20–50 range for this source-free problem. These are not just unassigned corner values. The fixed plot colour limits clip the overshoots and undershoots, making them less visible.

The scripts use arithmetic averages of neighbouring nodal velocities. Because the mesh is stretched, these are not generally the coordinate-weighted linear interpolants at the faces. Coordinate weighting is a better initial interpolation, but it does not by itself guarantee zero cell divergence.

**Required correction:** construct one shared set of face mass fluxes, enforce the prescribed boundary normals, and enforce cellwise continuity before assembling either temperature solver. A documented conservative projection of coordinate-interpolated internal fluxes is defensible. Preserve the supplied nodal velocity files and report the reconstruction assumption and correction magnitude. Original solver face fluxes cannot be uniquely inferred from nodal samples alone without an additional reconstruction assumption; no method should be described as an exact recovery on this evidence.

The reshape transpose is **not an identified error**: these solvers store arrays with x as the first index and y as the second, and transpose again for plotting. That convention is consistent with the provided velocity-file ordering. Do not remove the transpose without changing the rest of the indexing convention.

Mass continuity and scalar heat balance are separate checks: a conservative scalar discretization can close its global heat balance while using a physically inadmissible mass field. Both must pass.

## 3. High priority: the interpolated fine-grid data introduce wall leakage

Locations: fine-grid GS lines 119, 133, 141 and 147; fine-grid TDMA lines 127, 141, 149 and 155.

Outside the identified ports, these scripts use the raw boundary-normal values from the interpolated data instead of enforcing impermeability. The fine-grid files contain significant nonzero values there:

| Nominally impermeable boundary | Integrated outward mass flux |
|---|---:|
| Left wall outside inlet | -0.00824532347 |
| Right wall outside outlet | +0.00927654422 |
| Bottom wall | +0.00185619113 |
| Top wall | -0.00166574005 |

For comparison, the prescribed port mass flow is about 0.135238. The largest bottom and top normal speeds are approximately 0.07395 and 0.03788. Thus this is not numerical roundoff. After applying the scripts' port-speed overrides, the fine-grid boundary fluxes also have a net outward mass imbalance of about 0.00122147.

The heat audit assumes zero transport on the left, top and bottom walls and counts only diffusion on the right wall. It consequently omits the convective transport caused by these leaking boundary velocities. The reduction from 14.5% to 12.76% cannot be used as validation of the refinement.

**Required correction:** preserve the inlet/outlet geometry and imposed speeds, explicitly enforce zero normal mass flux on impermeable boundaries, and conservatively reconstruct the interior field. Include the fine-grid generation procedure if those data are retained. A mesh study based on interpolation of one supplied velocity solution should state that limitation.

## 4. High priority: the reported boundary-condition sensitivity case is not a valid steady incompressible case

Location: report page 4, “Sensitivity to boundary conditions.”

The report changes **both** the right-wall temperature from 50 to 5 and the outlet speed from 1 to 10. The assignment asks for a change to one boundary condition.

More seriously, increasing only the outlet speed gives an outlet mass flow of about 1.352378 against an inlet mass flow of about 0.135238. With the other boundaries impermeable and no mass source, a steady incompressible velocity field cannot satisfy this prescription. Altering only the outlet coefficient while retaining the supplied interior velocities worsens the inconsistency.

A reproduction with those two parameter changes gives interior temperatures approximately **0.7572–20.2632**, including values below the cold-wall temperature of 5. The displayed 5–20 colour scale hides those violations.

**Required correction:** change only the wall temperature, retain a mass-consistent velocity field, and regenerate the sensitivity figure and discussion after the baseline model is corrected.

## 5. Medium priority: the convergence statistic is not the specified full-field residual

Locations: GS lines 154 and 172–174; TDMA lines 178 and 210–212.

The residual is accumulated during the sweep using a mixture of old and newly updated temperatures. It is not the residual of one completed temperature field, as specified in assignment Eq. (2). For GS this expression is tied to the local update; the TDMA expression likewise mixes iteration states.

**Required correction:** finish the sweep and boundary updates, then recompute every discrete-equation residual using the same completed field and the original coefficients. Normalize using the actual discrete inlet mass flow and a flow-weighted outlet temperature. The current normalizer uses the nominal port height 0.136, an unweighted outlet mean on a nonuniform mesh, and a hardcoded inlet temperature of 20.

This does not mean the supplied baseline runs fail the 1e-3 target. For example, coarse GS stops with a coded statistic of 0.000998661, while its freshly evaluated residual using that same normalizer is about 0.000481511. The problem is that the statistic is not the required one and does not support the report's iteration comparisons on that basis.

There is also no explicit failure check when `Max_Iter` is reached. With the existing fine-grid GS code and `tol = 1e-4`, all 10000 sweeps are used and the coded statistic remains approximately 1.98970e-4. Outputs are still written. Report convergence only when the chosen criterion actually passes; otherwise emit a clear failure.

## 6. Medium priority: midline coordinates are mismatched

Locations: GS lines 182–184; TDMA lines 220–222, on both meshes.

The exported `xc` values are face coordinates, but the associated temperatures are located at `xp(2:end)`. The maximum x-coordinate mismatch is about **0.0828083** on the coarse grid and **0.04140415** on the fine grid.

The y-index is selected from the face vector `yc` and then applied to the centre vector `yp`. It happens to select y approximately 1 on the coarse grid, but the fine-grid temperature slice is at **y = 0.95859555**, not y = 1 as labelled.

**Required correction:** pair temperatures with their actual centre coordinates and interpolate between temperature rows to obtain the requested physical line y = H/2. Agreement between two identically mislabelled exports does not validate the plotted coordinates.

## 7. Report corrections and assignment completeness

- **Page 5 heat conservation:** replace the explanation attributing the imbalance to a generic numerical limitation. Fix the assembly and mass fluxes, rerun, and report an independently evaluated physical boundary balance alongside the discrete residual.
- **Page 5 tolerance sensitivity:** the required 1e-2 case is missing. Include comparable results at 1e-2, 1e-3 and 1e-4 with a correctly defined residual and confirmed convergence.
- The statement that tightening 1e-3 to 1e-4 changes temperatures only in the third or fourth decimal is unsupported by the full field. In the existing coarse GS implementation, the maximum interior change is **0.02274011**. Against a tighter solution of those same equations, the respective maximum errors are approximately 0.252415, 0.025270 and 0.002530 for the three coded tolerances. These numbers assess iterative convergence of the current equations, not physical correctness.
- **Pages 6–7 refinement discussion:** solver agreement and similar contour appearance do not establish that either solution meets the specified boundary conditions, mass continuity or heat conservation.
- **AI disclosure:** the assignment explicitly requires a disclosure if AI tools are used. No disclosure was found in the submitted report. If this AI review or AI-assisted code is used in preparing the submission, add the assignment's prescribed disclosure truthfully, naming the service and its actual role. The authors must review and take responsibility for the final work.

## What was found sound

The Case 0 parameter choices `rho = 1`, `Gamma = 1/50`, inlet temperature 20 and right-wall temperature 50 are correct. The interior hybrid coefficient formulas have the expected form. The TDMA forward elimination/back substitution and GS update follow the intended methods, and their agreement is reproducible. The supplied coarse data are unchanged from the instructor files. The principal fixes belong in boundary assembly, face-flux reconstruction, residual evaluation and reporting; this review found no reason to replace the basic interior scheme or the solvers.

## Recommended correction order

1. Correct the temperature boundary assembly and use the same physical face transport in the heat audit.
2. Enforce prescribed boundary-normal velocities and reconstruct locally conservative shared internal mass fluxes; document the reconstruction rather than claiming unique recovery.
3. Evaluate the completed-field residual and stop only after verified convergence.
4. Rerun both solvers and verify local mass continuity, total boundary mass balance, interior temperature bounds and global temperature-transport conservation independently.
5. Regenerate the midline exports, the single-temperature-boundary sensitivity study, all three tolerance results, and the report figures and discussion.

The standalone audit source is saved separately at `assignments/assignment-3/review_tools/group_matlab_audit.cpp` in the workspace. It is review evidence, not a replacement assignment solver. Its optional diagnostic modes change only boundary assembly and deliberately retain the original mass-flux defects, so their outputs must not be submitted as a corrected solution.
