# Velocity reconstruction investigation — Assignment 3, Case 0

The current indexing and nonuniform linear interpolation are correct. The available files do not determine a unique original conservative face-flux field. The selected geometry-weighted projection is a defensible discrete Hodge reconstruction: it enforces finite-volume continuity with minimum discrete velocity change and preserves internal dual-loop circulation. There is no evidence-supported replacement that recovers the instructor's original momentum-consistent fluxes from these files alone.

The temperature coefficients, TDMA and Gauss–Seidel implementations, thermal boundary conditions, and convergence calculations were not changed. No additional arbitrary projection-weighting studies were added.

## 1. What the supplied files establish

`velocity.m` explicitly describes `xc` and `yc` as grid lines, places a control-volume centre between successive lines, and constructs `xp` and `yp` as centre coordinates plus physical boundary nodes. Therefore:

| Quantity | Location/layout |
|---|---|
| `xc.dat`, `yc.dat` | 26 physical face coordinates in each direction, from 0 to 2 |
| Interior temperature/velocity nodes | 25 × 25 cell centres |
| `u.dat`, `v.dat` | 27 × 27 cell-centre/boundary-node samples, 729 values each |
| Required `Fx`, `Fy` | Integrated normal face mass rates, shapes 25 × 26 and 26 × 25 |

With zero-based Python indices, the velocity value at column `i`, row `j` is at flat index `j + 27*i`. This is MATLAB column-major ordering, reproduced by `reshape((27,27), order='F')`. Explicit flat-index reconstruction agrees exactly with the notebook.

The script uses a square grid, so dimensions alone do not settle the axis interpretation. The physical boundary data do: the present orientation puts `u ≈ 1` on the upper left and lower right ports. Transposing it gives approximately zero normal speed at both side ports and a top-wall normal speed as large as 0.640729, contradicting Figure 1 and `V_D = 0`.

Neither the file sizes nor `velocity.m` supports reinterpreting these arrays as staggered face velocities or shifting them by one index. A 27 × 27 nodal array cannot simply be relabelled as a 25 × 26 face-flux array.

The assignment PDF supplies `Gamma = 1/50`; the helper's final `gamma=1/500` fragment is inconsistent with that physical specification. The notebook continues to use 0.02. This thermal diffusivity does not supply the missing viscosity or momentum-equation coefficients.

## 2. Is the interpolation responsible for the imbalance?

For an internal east face between centres P and E, the actual distances give

\[
u_e=\frac{\Delta x_Eu_P+\Delta x_Pu_E}{\Delta x_P+\Delta x_E},
\qquad F_e=\rho u_e\Delta y.
\]

The corresponding north-face formula uses the y widths. This is exactly what the notebook's coordinate-based interpolation computes. The boundary face itself uses the supplied boundary-node normal velocity; it is not averaged with the adjacent cell centre. Midpoint face integration is consistent with the current finite-volume spatial approximation.

Checks on the supplied coordinates give:

| Check | Result |
|---|---:|
| Explicit distance weights versus implemented interpolation | Agreement to machine precision |
| Affine, divergence-free manufactured field on this stretched grid | Maximum cell mass defect 8.72e-17 |
| Actual supplied data with geometric interpolation | Maximum defect 0.00429251051 |
| Actual data with unweighted arithmetic interpolation | Maximum defect 0.00508302114 |

The manufactured field was `u=1.3+0.4x-0.2y`, `v=-0.7+0.6x-0.4y`; its divergence is zero. Its successful test rules out an algebraic error in the implemented linear interpolation or centre-to-face geometry. Arithmetic averaging does not repair the supplied data and is not the geometric linear interpolant on this stretched grid.

Printed-precision uncertainty also does not explain the observed defect. Interval arithmetic allowing half of the last printed digit in every velocity and coordinate still bounds the worst cell's signed imbalance within

\[
[-0.00429625998,\;-0.00428876105],
\]

which excludes zero. This bound is conditional on ordinary rounding to the displayed precision; it does not assume that the generating flow solution was exact.

These checks do **not** identify the original cause. For example, the supplied nodal field may have been exported from a different discretization or from a collocated solver whose conservative face fluxes were calculated separately. The files contain no evidence identifying a particular generating pressure–velocity algorithm. Correct interpolation of point samples does not, by itself, preserve discrete divergence.

## 3. Why not recover the original FVM face fluxes using momentum interpolation?

In a collocated flow solver, a momentum-based face rate generally depends on pressure and on the discretized momentum equation, in addition to nodal velocities. The official [OpenFOAM pressure–velocity formulation](https://doc.openfoam.com/2306/tools/processing/solvers/pressure-velocity/) expresses the face flux using interpolated momentum terms, the momentum diagonal, and a pressure-gradient contribution. The supplied files include none of the pressure field, momentum coefficients, or original face rates.

Consequently, an original Rhie–Chow/momentum-consistent reconstruction cannot be evaluated from `u,v` alone. Inventing a pressure field, inferring momentum coefficients from thermal `Gamma`, or solving an unspecified new Navier–Stokes problem would add unsupported assumptions. A streamfunction or higher-order solenoidal fit would likewise choose additional interpolation and boundary rules; it would not establish that the original face rates had been recovered.

There are 1200 internal face rates and 625 cell-continuity equations. Once boundary compatibility is satisfied, only 624 of those equations are independent, leaving 576 circulation degrees of freedom. Adding an internal circulation leaves every cell's mass balance and all boundary rates unchanged. The nodal samples are not direct measurements of face integrals; converting them into further face constraints requires an assumed spatial reconstruction. In particular, insisting on both the present exact linear interpolant and exact continuity is inconsistent for this dataset.

## 4. Physical and numerical basis for the retained projection

For fixed compatible boundary rates, the selected reconstruction solves

\[
\min_{\delta F}\frac12\sum_{f\;\mathrm{internal}}
\frac{(\delta F_f)^2}{G_f},\qquad
G_f=\frac{A_f}{d_{PN}},\qquad
B(F^0+\delta F)=0,
\]

where B is the signed cell–face incidence/divergence operator. With rho=1 and `delta F = A delta u_n`, its objective is

\[
\frac12\sum_f A_fd_{PN}(\delta u_{n,f})^2.
\]

Thus it is the squared change in normal velocity weighted by associated dual volumes: a discrete, mass-lumped L2 metric on this orthogonal grid. The stationarity equations give

\[
\delta F_{P\to N}=G_f(\phi_P-\phi_N),\qquad
BGB^T\phi=-BF^0.
\]

This is the finite-volume Poisson correction already implemented in `project_face_fluxes()`. It is a discrete Hodge projection, using the same broad solenoidal-projection principle discussed by [Chorin (1969)](https://math.berkeley.edu/~chorin/chorin69.pdf). The claim for this notebook follows from the finite-dimensional minimization above; it is not an appeal to a Navier–Stokes convergence theorem for this particular grid.

The correction potential is an auxiliary Lagrange multiplier, not a recovered physical pressure. Its normal-speed correction is a discrete gradient, `delta u_n=(phi_P-phi_N)/d_PN`, so the correction circulation around internal dual loops vanishes. It removes the incompatible divergence with minimum change in this metric, without introducing arbitrary internal circulation. An independently assembled, gauge-fixed direct Poisson solve agrees with the notebook's iterative projection within 3.6e-15 in face mass rate.

This reconstruction constrains boundary-normal transport. It does not solve the momentum equations or construct a unique continuous no-slip velocity field between all supplied samples. The original tangential boundary-node values remain unchanged; no additional momentum or boundary-layer accuracy follows from the projection alone.

The retained method is therefore more specifically justified than choosing an arbitrary projection norm. It still cannot certify the instructor's original reconstruction, because the generating momentum/face-flux information is absent.

Simply leaving the interpolated face rates unbalanced and deleting `Delta F` from the temperature diagonal would not solve this issue: it would discard the discrete `T div(rho u)` contribution rather than produce conservative transport. The notebook continues to use genuinely shared, conservative face rates.

## 5. Preserving inputs and boundary conditions

All five supplied data/helper files are preserved byte for byte. The updated loader also preserves the loaded nodal arrays exactly and marks them read-only. Previously it replaced all values below 1e-8 by zero in its working arrays. There are no interior nodal components below that cutoff, so the previous cleanup did not alter the interior field; nevertheless, retaining exact input arrays is clearer and more faithful.

Zeroing is now confined to reconstructed wall-normal face rates where the assignment prescribes no penetration and the input contains 1e-10 placeholders. It does not clip internal velocity samples or tangential components. Separate copies retain the interpolated rates before boundary balancing and before the internal projection.

There is a small but unavoidable compatibility issue in the printed boundary data:

| Quantity | Value |
|---|---:|
| Inlet height | 0.135238 |
| Outlet height | 0.1352378 |
| Supplied inlet normal speed | 1 |
| Supplied outlet normal speed | 0.9999996 |
| Inlet mass rate | 0.135238 |
| Original outlet mass rate | 0.135237745905 |
| Inlet minus original outlet | 2.5409512e-7 |

An internal-only correction cannot remove a nonzero total boundary mass imbalance, because internal face rates cancel in the global sum. Retaining every printed boundary value, the printed geometry, and exact local continuity simultaneously is therefore impossible under the adopted boundary-face representation.

The existing uniform outlet factor 1.000001878877 is retained. It preserves the outlet profile, leaves the inlet and impermeable walls unchanged, and changes outlet speed from 0.9999996 to 1.000001478876—approximately 1.88 parts per million relative to the supplied value. This small boundary-data compatibility correction is separate from the internal projection. No claim is made that both port speeds remain exactly their original printed values.

## 6. Interpreting the size of the correction

The peak internal correction is a vertical component at approximately `(x,y)=(1.993137,0.1352378)`, immediately above the outlet junction:

- Interpolated vertical face speed: -0.5565085833.
- Corrected vertical face speed: -0.6978710233.
- Change: -0.1413624400.

This is a localized change in a strong-turning region; it is not a uniform 14% alteration of the flow. The unweighted face-component RMS change is 0.00831376. Under the actual dual-volume metric, its RMS is 0.00368739 and its norm is 1.6903% of the interpolated internal-face velocity norm. Maximum correction circulation around an internal dual loop is 1.52e-17.

These statistics explain the distribution and mathematical structure of the correction. They are not an accuracy bound, a proof that the original flow was recovered, or a reason to hide the peak local change.

## 7. Changes and Case 0 verification

The selected interpolation and conservative projection were retained. Changes are restricted to preserving exact read-only nodal arrays, applying prescribed numerical zeros only on wall-normal faces, recording the unbalanced boundary rates, and reporting the projection's physically relevant norms and circulation. No temperature algorithm or additional arbitrary weighting study was introduced.

After these changes, a fresh complete execution of `main.ipynb` reproduces:

| Verification | Result |
|---|---:|
| Inlet / balanced outlet mass rates | 0.135238 / 0.135238 |
| Maximum local mass imbalance | 2.85e-15 |
| Line-TDMA normalized temperature residual | 9.986e-10 |
| Line-TDMA complete sweeps | 2433 |
| Mean temperature | 31.13801924 |
| Mass-weighted outlet temperature | 42.14602335 |
| Minimum / maximum cell temperatures | 20.00168543 / 49.66069534 |
| Difference from point Gauss–Seidel | 1.595e-8 |
| Global outward temperature-transport defect | 2.991e-9 |

The heat-transport balance includes inlet diffusion as well as inlet/outlet convection and wall diffusion. The selected face fluxes and all primary Case 0 numerical outputs are unchanged from the previously verified reconstruction. Boundary and reconstruction assumptions remain explicit.
