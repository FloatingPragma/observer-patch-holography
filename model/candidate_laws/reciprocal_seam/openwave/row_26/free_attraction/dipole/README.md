# Can a neutral probe move inward for either sign of a distant electric source?

**Yes for a selected preparation.** At observer 4 on the enrolled Level 4 sphere, observers measure the neutral probe's position before release and after a quarter of an exchange action. With the negative source near, the calibrated inward displacement is \(5.62\times10^{-6}\) face spacings. With the positive source near, it is \(3.61\times10^{-6}\). Selecting the other spectral line reverses both signs. Keeping the line unresolved cancels the entire polarity-even initial acceleration.

The effect comes from the response of a polarized electric probe to a spatially varying field. It has an inverse-square leading term on a regular screen. Its sign depends on which spectral line the observer prepares, and its magnitude depends on the probe. **OW-26 remains open.** This experiment cannot identify a universal coupling to mass. The position, clock and calibration below specify exactly what the observers can compare.

[All releases and controls](result.json) · [Independent position counts](counts.json) · [Lean response identities](Response.lean) · [Source and chart](../../../experiments/star_source/chart.py) · [Transport outside the tree](../../operational_coarea/star_transport/)

At [longer exposures without selecting a member](UNFILTERED.md), five of 80 guides give inward motion for both polarities. The inverse-square coefficient of that response has opposite radial signs on opposite bearings. The [independent four-hub audit](AUDIT.md) uses the same probe to distinguish a changed correlation from a change of mean source energy. A [test with coincident waves](COINCIDENCE.md) separates changed interference contrast from changed clock and wave phases.

## What the observers do

The probe contains three distinct colour stocks and one lower weak stock. Their electric readings in thirds of a unit are \(+1,+1,+1,-3\). Six more owners carry neutral upper singles. Use the three-colour antisymmetric line. The ten owners form a central home, its three neighbours and the two remaining neighbours of each of those three. For the first eligible Level 4 home the ordered addresses are 4, 48, 7, 1032, 24, 51, 5, 6, 1035 and 1080. Every one of the nine tree contacts acts during release. The exterior material contacts and field advance are parked during the pulse. There is no instruction to move toward the electrode.

On the same sphere put a weak lower at 253 and three positive colours at the tips of 3579. Reverse the preparation by interchanging the roles of the two hubs. All other background stocks are neutral. In each case prepare the minimum squared electric field on the entire enrolled component, subject to the individual Gauss readings. Add the probe's own flux as described below. The three tip charges give the field of three units at their hub outside its star. Indeed, three units on a three-arm hub minus the three tip charges are the graph Laplacian of the hub indicator. The two source fields on each disjoint probe tree are thus exact negatives. The [source replay](../../../experiments/star_source/chart.py) checks both Gauss systems independently. This is a prepared static source and compensator. The local pulses are commissioned experiments on the archived carrier.

Use local face spacing \(\Delta=1\), with adjacent owner spacing \(1/\sqrt3\) on the developed regular patch. Each owner reads its stock. The ten reports determine the centroid \(X\) of the four charged stocks and their charge dipole \(D\). Both have an inward and a transverse coordinate. A separate calibration determines the position \(Z=X-AD\) insensitive to a spatially uniform electric field. All placements enter the reading, including ones in which the four constituents are separated. The uncorrected \(X\) is also reported.

| Preparation at 4 | Negative near | Positive near |
|---|---:|---:|
| Raw initial inward acceleration of \(X\), lower line | +0.0006586062 | −0.0004211525 |
| Calibrated initial inward acceleration of \(Z\), lower line | +0.0001769985 | +0.0001201667 |
| Independent radial inverse inertia | 0.022568989 | 0.021905253 |
| 99% interval for the lower-line shift at \(t=1/4\), in millionths of \(\Delta\) | +5.24035 to +5.97276 | +3.24971 to +4.00017 |
| 99% interval for the upper-line shift at \(t=1/4\), same units | −3.99179 to −3.24133 | −5.96882 to −5.23642 |

The intervals come from [simulated count banks](independent.py) using \(2^{48}\) virtual trials per setting. The two-mode hand on the separate neutral vacancy–upper contact 0–1024 gives \(0.24999879\) to \(0.25000113\) exchange actions on the first rising transfer branch. The shift intervals compare positions directly at the booked pulse. They require no division by the clock estimate. The hand and the stock records share a 99% Hoeffding envelope over at most 601 readings. This is a check of detector resolution in the finite simulation. It does not include errors in constructing a spectral filter or a spacetime ruler.

## How the launch is selected

In each labelled word the electric flux on a tree edge, oriented toward the children, equals minus the sum of downstream probe charges. Call these readings \(f\). They give the probe charge by divergence, and a stock swap alters only the crossed flux by exactly the registered charge transfer. With the external readings \(F\), the [released generator](release.py) is
\[
 H(F)=\sum_{a\to b}\left[8(n_a-n_b)^2+\tfrac12(1-S_{ab})\right]
       +b_{\rm el}\sum_e(f_e+F_e)^2 .
\]
Here \(n\) is load and \(S\) is the dressed stock swap. Use the [deposited-work convention](../../neutral_composite_release/README.md) \(b_{\rm el}=1/18\) and repeat with \(1/36\). On this alphabet every intervening primary material check is quiet. The experiment changes the booked material exposure, never a global scheduler time.

The isolated central four-site star suggested the test. It has a two-dimensional angular line at \(5/2+11 b_{\rm el}\) when the charge field is absent. Translation out of a sharp four-site placement requires multiple exchanges. For the actual release we instead diagonalize the **whole ten-site guide** with \(F=0\), retaining all 840 colour-singlet placements. The [independent replay](independent.py) uses all 5,040 distinct labelled words. The lowest isolated twofold line of the free guide starts at index 4 counting from zero, energy 1.2002968077, and has gap 0.0184703337 to the nearest other energy. A signed threefold arm rotation commutes with the generator. On this line it has no invariant vector. Since the generator is real symmetric, the pair forms a degenerate angular doublet. Both the rotation and the spectral residuals are checked.

Let \(P\) be this doublet. The nonconstant work added by the source is
\[
 W=2b_{\rm el}f\cdot F=2b_{\rm el}\sum_i q_i\phi_i,
 \qquad F_{ij}=\phi_i-\phi_j .
\]
Resolve the two levels of \(PWP\) and release either the lower or upper eigenvector into \(H(F)\). The field chooses the orientation. **The experimenter chooses to resolve the lower member of an excited doublet.** This is a supplied spectral preparation. The ordinary unfiltered evolution has no demonstrated rule that selects it. The controls use the other member, an equal mixture of the two and the free ground sector. Reading the ground sector on the upper-single medium uses the unique ground vector. On the vacancy medium it uses the unresolved ground triplet. No final position is discarded.

## What the acceleration meter measures

For a real launch \(v\), diagonal coordinates \(X,Y\) and the source-free material generator \(H_0\) define
\[
 \chi_{XY}=-\sum_{ij} v_i(H_0)_{ij}v_j
        (X_j-X_i)(Y_j-Y_i).
\]
Indices here denote words. This is the derivative of the velocity of \(X\) after a small phase impulse generated by \(Y\). It can be read without the source. On each contact measure exchange parity alongside the unordered stock pair. The product of coordinate changes is invariant under a swap. Half this product times the signed parity, summed over contacts, gives \(\chi\). The independent replay samples these joint outcomes. It bounds the errors of both calibration blocks and transports those bounds through the matrix inverse to the measured position. A separate small impulse of \(1/2048\) on the unforced launch reproduces the predicted radial mobility within \(10^{-8}\).

In two directions use
\[
 A=\chi_{XD}\chi_{DD}^{-1},\qquad Z=X-AD.
\]
The same formula applies to each prepared launch. On every inspected arm \(A\) is symmetric and each eigenvalue \(e\) lies in \((-1/12,1/4)\). Along that principal direction the position gives each colour weight \(1/4-e\) and the lower stock \(1/4+3e\). All weights are positive and sum to one. Changing the prepared member can change these measured weights. No source-induced displacement enters their calculation.

The exact source contribution to the initial acceleration is \(-\langle[W,[H_0,Z]]\rangle=-\chi_{ZW}\), since \([W,Z]=0\). It vanishes for either uniform electric challenge by construction. The independently checked finite pulse uses \(e^{-itH(F)}\) and measures all final populations. The calculations at \(t=1/32\) and \(1/64\) also recover the initial curvature by extrapolation. [Meter](measure.py) · [Counts and pulse test](study.py)

**Why the split matters.** For every fixed launch and fixed calibration the instantaneous acceleration change is odd in the incident field. The bare source energy is a constant on the probe's words. The [finite Lean proof](Response.lean) checks this cancellation for any fixed mixture of launches as well. Reversing the source and selecting the lower member exchanges the two launch vectors. This change permits the polarity-even response. Averaging without resolving the line cannot recover it. This is an exact statement about the initial curvature. Nonlinear responses at later times are separate.

## How often does the response point inward?

Keep every eligible tree in the local chart. Level 4 uses a 16-contact development around the source. Level 3 uses ten, before the first inconsistent walk. The full-enrollment control reuses the Level 4 sources and wiring. The entries count trees with **positive initial inward acceleration for both polarities**, using the upper-single medium and \(b_{\rm el}=1/18\).

| Chart | Lower, calibrated | Lower, raw | Upper, calibrated | Unread | Ground |
|---|---:|---:|---:|---:|---:|
| Level 4, enrolled | 57/80 | 4/80 | 15/80 | 0/80 | 0/80 |
| Level 3, enrolled | 9/13 | 1/13 | 3/13 | 0/13 | 0/13 |
| Level 4, all gateways | 291/291 | 0/291 | 0/291 | 0/291 | 0/291 |

A separate challenge removes both charged sources and puts the same **mean bare electric energy** on a disjoint closed cycle. On Level 4 the squared field sum is 48.40473587. The six-edge control uses two or three turns, with three turns on fraction 0.8134911955 of the copies. Each turn preserves zero divergence. The probe sees no changed electric field or displacement under the parked release. The control checks that stored energy alone does not identify this response. It has no independently measured gravitational mass.

## Predicting the leading term before the long-range calculation

On the [regular continuation](../../../experiments/star_source/chart.py), let \(x\) point toward the negative electrode and let \(y\) be transverse. Away from the source the two sublattices reduce to the triangular-lattice Green function and its three-neighbour mean. In face-spacing units the threefold honeycomb Laplacian has long-wave coefficient \(1/4\) per owner and area \(\sqrt3/4\) per owner. Thus the source of magnitude three gives logarithmic coefficient \(3\sqrt3/(2\pi)\). For the fixed-size probe at distance \(R\), the leading work terms are
\[
 W_1/R+W_2/R^2,\quad
 W_1=2b_{\rm el} kD_x,\quad
 W_2=b_{\rm el} k\sum_i q_i(x_i^2-y_i^2),\qquad
 k=-3\sqrt3/(2\pi).
\]
The opposite polarity reverses \(k\). The harmonic quadratic is preserved by averaging the three nearest neighbours. The leading uniform term selects a nondegenerate split line and cancels exactly in the calibrated acceleration for **every** orientation. Therefore the predicted leading coefficient is \(-\chi_{Z_x,W_2}\) on the lower line of \(PW_1P\). The [replay](study.py) computes this coefficient without using any of the released displacements. The following values test the long-wave calculation numerically on the continued lattice. They do not describe a resolved three-dimensional proper radius.

**Control of the remainder.** Eliminating the unsourced sublattice gives the triangular Laplacian with demand \(-9\) and cell area \(A=\sqrt3/2\). Its symbol in Cartesian wave numbers is \(w(k)=\tfrac32|k|^2+O(|k|^4)\), from the six unit neighbours. Take any voltage difference between two fixed offsets of a distant triangular site. Its Fourier multiplier carries a factor \(e^{ik\cdot u}-e^{ik\cdot v}=O(|k|)\). Subtract the periodization of \(2e^{-|k|^2}/(3|k|^2)\) from \(1/w(k)\) before applying this factor. The remaining difference multiplier is \(O(|k|)\), with bounded first derivatives and second derivatives \(O(1/|k|)\) near zero. These bounds follow by differentiating the trigonometric symbol and its Taylor remainder. It is smooth elsewhere on the reciprocal torus. Twice integrating by parts and applying the Riemann–Lebesgue lemma therefore gives \(o(R^{-2})\). The subtracted term unfolds to the plane. Its radial derivative for a negative source, \(6A(1-e^{-R^2/4})/(2\pi R)\), follows by integrating the Gaussian over the disk. This gives exactly the two stated logarithmic terms through order \(R^{-2}\). The other sublattice takes a three-neighbour mean, which preserves the linear and harmonic quadratic terms. A separate [two-dimensional quadrature](AUDIT.md) checks the normalization.

| \(R\) | \(R^2\ddot Z_x\), negative near | Positive near |
|---:|---:|---:|
| 2 | 0.00280807108 | 0.00221774052 |
| 8 | 0.00203160195 | 0.00188364002 |
| 64 | 0.00193634869 | 0.00191782158 |
| 256 | 0.00192895584 | 0.00192432388 |
| Leading prediction | 0.00192661018 | 0.00192661018 |

The predicted transverse coefficients are \(-0.00039020598\) and \(+0.00039020598\). The radial coefficient changes to **0.00091503097** when the electric rate is halved. Substituting vacancies for the six neutral upper spectators at the original rate gives **0.00017569874**. Each comparison includes a newly measured inertial calibration and uses the lowest isolated doublet of that guide. These changes, the signed controls and the clock and range premises prevent calling the coefficient Newton's constant. The distinct [shared-source test](../../../experiments/star_source/) compares many charges on the same instrument.

## Replay

Use release `20261203-electric-seams-v1`. The receipt records both sphere digests and the run register SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. From the RER root run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.free_attraction.dipole.study --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.free_attraction.dipole.independent --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_26/free_attraction/dipole/Response.lean)
~~~
