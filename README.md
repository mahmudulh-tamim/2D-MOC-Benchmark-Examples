# Two-dimensional neutron transport by the method of characteristics

Consider a ray that enters a rectangular cell through its left face and leaves through the upper face. In the absence of a source, its angular flux decreases exponentially along the segment. With a uniform source the solution approaches a constant. If the source varies within the cell, two rays of equal length can sample different source distributions. This distinction motivates the flat-source and linear-source approximations.

## Running a problem

In a fresh MATLAB or GNU Octave session, from this repository, run

```matlab
cd examples/bwr_coarse
make_input
r = solution(false);
disp(r.k)
```

Use `solution()` for a plot of each group. The example generates `mesh.mat` and `input.mat` locally. Modify the readable `make_input.m` and regenerate both files to change the experiment. The solver receives its input as arguments. File generation, printing the final summary and plotting belong to the applications. The original source trees are preserved in `legacy/`. Keep them off the MATLAB search path.

| Example folder | Original problem | Cell width (cm) | Azimuths | Requested track spacing (cm) |
|---|---|---:|---:|---:|
| `square`, `square_reflected` | 4 by 4, vacuum or mirror | 0.1 | 128 | 0.05 |
| `square_fine_tracks`, `square_reflected_fine` | New Attempt 4 by 4 | 0.1 | 64 | 0.01 |
| `square_linear` | Linear source 4 by 4 | 0.1 | 32 | 0.01 |
| `stripes`, `stripes_linear` | Brantley–Larsen incomplete stripes | 0.1, 0.2 | 20 | 0.02 |
| `pool`, `pool_linear` | Stepanek pool | 1 | 40 | 0.1 |
| `checkerboard` | Alternating 4 cm squares | 0.4 | 32 | 0.01 |
| `checkerboard_linear` | Same layout, linear source | 0.1 | 40 | 0.005 |
| `bwr`, `bwr_linear` | Two-group BWR cell, thesis Section 4.4 | 0.05, 0.1 | 40 | 0.01 |
| `bwr_coarse`, `bwr_coarse_linear` | Reduced angular rule for testing | 0.1 | 4 | 0.07 |

Paired values follow the order of the folders. The two reduced cases use the same cell map and angular rule. The checkerboard linear-source calculation has the largest track count. Begin with a reduced angular rule when exploring a new mesh.

## 1. Transport problem

Let $D=(0,X)\times(0,Y)$ be partitioned into rectangular cells $D_i$ of area $V_i$. Assume steady transport, invariance along $z$, isotropic emission and scattering, and constant cross sections in each cell. For each group $g=1,\ldots,G$, denote by $\psi_g$ the angular flux multiplied by $4\pi$. The scalar flux is then its angular mean. The governing equations are

$$
\Omega\cdot\nabla\psi_g+\Sigma_{t,g}\psi_g=Q_g,
\qquad \phi_g=\frac{1}{4\pi}\int_{S^2}\psi_g\,d\Omega ,
$$

$$
Q_g=q_g+\sum_{h=1}^{G}\Sigma_{s,h\to g}\phi_h,
\qquad q_g=\frac{\chi_g}{k}\sum_{h=1}^{G}\nu\Sigma_{f,h}\phi_h .
$$

Here $\Sigma_t$ is the total cross section, $\Sigma_{s,h\to g}$ is the scattering cross section from $h$ into $g$, $\nu\Sigma_f$ is the production cross section, $\chi$ is the emission spectrum and $k$ is the effective multiplication factor. For a prescribed source, set `p.eigen=false` and give `p.external` in place of the fission term.

For an outward unit normal $n$, inflow corresponds to $\Omega\cdot n<0$. Vacuum prescribes zero inflow. Specular reflection assigns the outgoing value in the paired direction $\Omega-2(\Omega\cdot n)n$. The entries of `p.reflect` refer to left, right, bottom and top. A ray that remains in the first column after crossing an interior horizontal face receives the preceding segment's outgoing flux. The boundary is applied once at the track origin.

### Data convention

The material map and returned flux have indices `(iy,ix)` and `(iy,ix,g)`. In the sweep, $i=i_y+n_y(i_x-1)$, with one-based indices. The arrays `p.total`, `p.nuF` and `p.chi` have size $N_{\rm cell}\times G$. The entry `p.scatter(i,h,g)` transfers neutrons from $h$ to $g$. For example, if only $\Sigma_{s,1\to2}=0.2$ is nonzero, the flux vector $(3,5)$ contributes $(0,0.6)$ to the source.

## 2. Planar tracks and angular integration

Let $\theta$ denote the azimuth and $\rho$ the magnitude of the projection of a unit direction onto the plane. In the first quadrant the projected vector is $\rho(\cos\theta,\sin\theta)$. For a requested spacing $d_0$, choose the numbers of launches from the bottom and left,

$$
n_b=\lceil X\sin\theta/d_0\rceil,\qquad
n_l=\lceil Y\cos\theta/d_0\rceil .
$$

Matching the projected launch spacings gives $\tan\widehat\theta=Yn_b/(Xn_l)$ and $d=X\sin\widehat\theta/n_b$. Midpoint launches therefore meet matching locations on the outgoing faces. The angular weight is the width of the corresponding azimuthal interval divided by $2\pi$. The three polar weights sum to one and already account for both signs of the out-of-plane direction.

`trace_tracks.m` sorts intersections with horizontal and vertical mesh lines by distance. Coincident crossings at a corner give one cut. For one azimuth let $\ell_j$ be the projected length of segment $j$ in cell $i$. Finite track spacing generally gives $d\sum_{j\in i}\ell_j\ne V_i$. Define

$$
\ell_j^*=\ell_j\frac{V_i}{d\sum_{r\in i}\ell_r},\qquad
L_j=\ell_j^*/\rho .
$$

It follows that $d\sum_{j\in i}\ell_j^*=V_i$. This is the area correction. Geometry and slope coordinates use the physical segment endpoints. Optical thickness uses the corrected path length. A missed cell is reported before iteration.

One quadrant suffices to represent the geometry. `direction_data.m` mirrors the cell indices and signs for the other three. Each track uses a contiguous range of entries. For instance, `start = [1;4;6]` describes two tracks with three and two segments. The coefficient arrays required by a sweep exist only for the active direction, polar factor and group. `result.trackBytes` measures the stored track data. It excludes solver work arrays.

## 3. Characteristic solution

Use the dimensionless distance $u=s/L$ along a segment and write $Q(u)=Q_0+uQ_1$. Here $Q_1$ is the difference between the exit and entrance source values. Setting $Q_1=0$ gives the flat-source equation. Multiplication by the integrating factor gives

$$
\psi(u)=e^{-\tau u}\psi_{\rm in}
 +L\int_0^u e^{-\tau(u-v)}(Q_0+vQ_1)\,dv,\qquad \tau=\Sigma_t L .
$$

Let $E_0=e^{-\tau}$ and $E_j=(1/(j-1)!-E_{j-1})/\tau$ for $j=1,\ldots,4$. Equivalently, $E_j=\int_0^1 e^{-\tau v}(1-v)^{j-1}/(j-1)!\,dv$ for $j\ge1$. Evaluating the characteristic at $u=1$ and integrating it over the unit interval gives

$$
\psi_{\rm out}=E_0\psi_{\rm in}+L(E_1Q_0+E_2Q_1),
\qquad
\bar\psi=E_1\psi_{\rm in}+L(E_2Q_0+E_3Q_1).
$$

The first moment follows by multiplying the solution by $u$ before integration,

$$
\int_0^1u\psi\,du=(E_1-E_2)\psi_{\rm in}
+L[(E_2-E_3)Q_0+(E_3-E_4)Q_1].
$$

Near zero, `segment_weights.m` evaluates the series $E_j=\sum_{m\ge0}(-\tau)^m/(m+j)!$. For a void with $L=2$, $\psi_{\rm in}=1$ and $Q(u)=3+2u$, direct integration yields $\psi(u)=1+6u+2u^2$. The exit value is 9 and the mean is $14/3$. Substitution of $E_j(0)=1/j!$ gives the same values.

`transport_sweep.m` writes the recurrence for all segments of one direction as a lower bidiagonal system. Each track starts a new block with prescribed incoming flux. Forward substitution is the usual sequential sweep. There is no global transport matrix coupling cells across angles.

## 4. Linear-source moments

Let $x_c,y_c$ denote cell-centred coordinates divided by the respective cell widths. Denote the normalized area and angular average on the tracks by $\langle\cdot\rangle$. The weight of a segment is $w_\theta w_\rho d\ell^*/V_i$. Define $z=(x_c,y_c)^T$ and $\bar z=\langle z\rangle$. Approximate the flux by $\phi_0+b^T(z-\bar z)$. Matching its zeroth and first moments gives

$$
\phi_0=\langle\psi\rangle,\qquad
(\langle zz^T\rangle-\bar z\bar z^T)b
=\langle z\psi\rangle-\bar z\phi_0 .
$$

On a straight segment $z=z_m+(u-1/2)\Delta z$. Consequently the segment mean of $zz^T$ is $z_mz_m^T+\Delta z\Delta z^T/12$. `moment_matrix.m` accumulates this geometry once. `project_moments.m` solves the two-by-two system for each cell. A nearly singular covariance indicates inadequate directional coverage. The code reports the cell index so that the track spacing can be revised. The returned slopes are dimensionless-coordinate coefficients. Divide them by the respective cell widths for physical derivatives.

## 5. Iterative solution

`solve_moc.m` forms the source from the old field of every group. The same group transfer applies to the mean and both slope coefficients. The fission term remains fixed during each inner solve. With `p.singleSweep=true` an eigenvalue update follows each complete group sweep. Set it to false to converge the coupled scattering and boundary iteration before updating $k$. A fixed-source problem always uses the inner convergence criterion.

For $P(\phi)=\sum_{ig}V_i\nu\Sigma_{f,ig}\phi_{ig}$ and trial flux $\widehat\phi$, let $r=P(\widehat\phi)/P(\phi)$. The new eigenvalue is $rk$, and the trial mean, slopes and reflected intensities are divided by $r$. Both production totals are formed afresh. With old production 10 and successive trial totals 12 and 11, the two multipliers are 1.2 and 1.1. The normalized production is 10 after either update.

Each group, each retained coefficient, the reflected inflow and the eigenvalue have separate change tests. The maximum absolute change must be at most the absolute tolerance plus the relative tolerance times the maximum absolute new value. `p.verbose` prints the scaled change, for which one is the acceptance threshold. `p.trace` reports the first segment of a selected direction in each group. The solver distinguishes failure of the inner and outer iterations. `result.balance` is the integrated source less removal and net outward leakage.

## 6. Verification

From the root, run

```matlab
addpath(fullfile(pwd,'tests'))
run_tests
storage_check
check_bwr(false)
```

`run_tests` checks the segment integrals against numerical quadrature, a rectangular grid, a corner crossing, zero source slope, production normalization and deliberately failed convergence. For a homogeneous reflecting cell the independent reference is $k=(\nu\Sigma_f)^T[\operatorname{diag}(\Sigma_t)-\Sigma_s^T]^{-1}\chi$, obtained by eliminating the constant flux from the group balance.

`storage_check` reproduces the revised side of a one-sweep comparison on a 4 cm square with 16 by 16 cells, 40 azimuths, three polar factors, 0.05 cm track spacing, unit total cross section and $Q_i=i/256$. The reference used the original flat-source BWR routines with vacuum inflow applied only at the first segment of each track. Without this change the maximum difference was approximately 0.074. After correcting it the maximum difference over all 256 means was $6.7\times10^{-16}$.

| GNU Octave 9.4, separate processes | Padded reference | Compact sweep |
|---|---:|---:|
| Peak resident memory, including runtime | 169800 KiB | 49264 KiB |
| Tracing and one transport sweep, one run | 24.6 s | 0.17 s |

The compact track structure occupied 212754 bytes. The original length and attenuation arrays alone occupied 49152000 bytes combined. The timings include different implementations of the boundary and sweep operations and vary with hardware. For the full flat-source BWR mesh, one former padded array of size $178^2\times40\times3\times100$ required 2.83 GiB of logical storage.

### Two-group cell

The reduced examples ran directly from uniform initial flux. `check_bwr(true)` selects the substantially longer calculations at the thesis settings. The last two rows below are fixed-point checks. A separate compiled sweep used the generated geometry to obtain candidate fields. One further full iteration with the MATLAB routines in Octave verified the change criterion, including reflected inflow, and the balance defect. For a second check, 350 ordinary iterations of the compiled recurrence from uniform flux followed by one Octave iteration gave 1.19019432 and 1.19018296. Both satisfied the default tolerance. The compiled calculation was a separate verification experiment. The repository runs in MATLAB or Octave alone.

| Source | Cell width (cm) | Azimuths | Spacing (cm) | Computed $k$ | Absolute balance defect |
|---|---:|---:|---:|---:|---:|
| Flat | 0.1 | 4 | 0.07 | 1.19381865 | 8.72e-6 |
| Linear | 0.1 | 4 | 0.07 | 1.19378606 | 8.74e-6 |
| Flat | 0.05 | 40 | 0.01 | 1.19019600 | 1.63e-8 |
| Linear | 0.1 | 40 | 0.01 | 1.19018465 | 7.52e-9 |

The historical linear-source result of 3.6262 is inconsistent with these checks. The reference calculations in Table 4.11 of the thesis range from 1.2114 to 1.2136. The residual discrepancy requires a separate comparison of model data, domain specification and refinement. Agreement of the two source approximations establishes internal consistency only.

### Further calculations

The vacuum square gave 0.76161002 with flat sources, 0.76160284 with the finer track spacing and 0.76236051 with linear sources. Both reflected square calculations gave 1.3 within $3\times10^{-7}$, consistent with $0.39/(1-0.7)$. The stripes, pool and checkerboard checks used the original material meshes with four azimuths and track spacing equal to 0.7 times the cell width. Their default fine angular calculations require separate convergence studies.

| Reduced angular rule | Flat source | Linear source |
|---|---:|---:|
| Stripes | 0.78436113 | 0.78487435 |
| Pool | 0.99922141 | 1.00857281 |
| Checkerboard | 1.05632422 | 1.05969221 |

The problem definitions and historical results follow M. H. Tamim, *Development of the 2D Boltzmann Neutron Transport Equation Solvers Based on Method of Characteristics Incorporating Flat Source and Linear Source Approximations in MATLAB*, University of Dhaka, 2024, Chapters 3 and 4.
