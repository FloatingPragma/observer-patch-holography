# What mass do the observers enclose?

The same two guards can supply a positive modular charge to one receiver and zero to the next receiver, even when both can distinguish the preparations perfectly. The difference arises because one receiver can complete a missing record. A measurement of the change in available information on one boundary therefore needs a test of how it enters a common spatial geometry.

We found a shorter way to do that test. Two enclosing area comparisons at fixed proper volume eliminate the unknown radial distribution of a compact source. In a static weak field the remaining dynamical input is a boundary stress comparison. The integrated result allows interior pressures. A separate check on the spherical dust model predicts **18 of 18** released-clock endpoints from a spatial survey. The Reciprocal Seam histories fail a necessary consistency test if their successive pooled entropies are used directly as the spatial source. That identifies a specific error in one proposed source measurement. Both OW-19 and OW-26 remain open.

[Design and controls](DESIGN.md) · [Exact records](readings.json) · [Source calculation](weigh.py) · [Independent endpoint calculation](transfer.py) · [Finite Lean implications](Monopole.lean) · [OpenWave criteria](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md)

## One number predicts all 64 groups of observers

Keep both heralds of the [six-owner comparison](../shared_source_closure/GRAVITY_CHAIN.md). On each commissioned opening the observers pool their local stock histories, initial balanced electric readings, incident flux increments and collars through five primary services, one booked swap and its inverse. All Born branches enter. A menu selects which owners contribute their own records. The event tags identify common services. No global time assignment is used.

The ordinary bank has 132 sharp openings. Classify each by its initial charges and its complete electric and birth transcript distribution. The resulting 36 classes have rectangular guard tables. In each class vary the table while leaving its two separate marginals unchanged. For an $m$ by $n$ rectangle there are $(m-1)(n-1)$ independent changes. Together the tables give **30 directions**. If only the unconditional individual-stock frequencies and the overall electrical law are fixed there are **88 directions**. The following formula uses the stronger test. The [weaker test and alternative field preparations](../../row_19/active_profile/) probe its scope.

Let $U,V$ indicate that guards 1597173357 and 1597173370 each open with a single. For any of the 30 directions, define $J=-\ln 2\,\delta\langle UV\rangle$. For every menu $C$ of the six source owners we find exactly

$$
 \delta S_C=J\,\mathbf1\{\text{both guards in }C\}
  \mathbf1\{\text{neither 1597173349 nor 1597173351 in }C\}.
$$

Only four menus are sensitive. The 29 independent directions in the kernel of this one scalar leave *all* these entropy derivatives unchanged. Twelve menus can respond under the weaker controls. To check the strong identity the program calculates the ordinary histogram of each history directly, expands its log probability into prime coefficients, and checks every coefficient on a rational basis. Vanishing of the coefficients proves equality for every real linear combination. No assumption about independence of prime logarithms over the reals is needed.

For a menu that resolves both initial stocks, the compensated outside electric data are already determined from those stocks. Otherwise the program checks the distribution of the whole menu and the extra outside readings is a channel from a fixed class and at most one guard. This covers any subset of these prepared exterior readings. Appending the first birth sign earlier can erase the slope despite a fixed marginal for that sign. Once the entire opening is resolved, further reports with preparation-independent conditional laws depending only on its fixed electric class add zero entropy derivative by the chain rule. Reports carrying a new physical dependence require a new comparison.

### Move the boundary

We checked both manifests of release `20261203-electric-seams-v1`, cuts 3,000 and 7,904. These cuts cover the same preparation. [Manifest digests and full menu census](readings.json) · [Release instructions](../../../RUNS.md)

| Enrolled hops | Centres including both guards | Centres with nonzero slope | Owners at home 1597173365 | Slope there in bits |
| ---: | ---: | --- | ---: | ---: |
| 0 | 0 | none | 1 | 0 |
| 1 | 1 | none | 3 | 0 |
| 2 | 5 | 1597173365 | 7 | 1/66 |
| 3 | 11 | none | 14 | 0 |
| 4 | 19 | none | 23 | 0 |
| 5 | 29 | 1597173367 | 36 | 0 |

These are the signed slopes for the previously specified eight-word change of preparation. Reversing it reverses the nonzero entries. At the original home, two hops give 656 distinguishable histories. At three hops the first exterior observer joins, giving 2,112 equally likely histories. The two four-word arms still have total variation one. The observers have *more* information when the derivative disappears. Hop counts only define whose records are available. Equal-volume comparisons and proper distances require independent calibration.

## From an area survey to attraction

Use $c=\hbar=1$, an ordinary entropy per proper area $\eta>0$ and a common static reference, with the same vacuum term removed. First take a weak perturbation of flat space. Write $h_{ij}$ for the change of the proper spatial metric, $K=\delta G_{00}$ for the rest Einstein contraction, and $D_R(x)=(R^2-|x|^2)_+/(2R)$. In a static slice $2K=\partial_i\partial_j h_{ij}-\nabla^2 h_{ii}$ to first order. Two integrations by parts, using $D_R=0$ and its outward derivative $-1$ on the sphere, give

$$
 \int D_R K\,d^3x=-\tfrac12\oint(h_{ii}-h_{nn})\,dA+
                  \tfrac1R\int_{B_R}h_{ii}\,d^3x
              =-\delta A+\tfrac2R\delta V .
$$

A normal displacement of the survey surface contributes $2/R$ times as much to area as to volume, so cancels here. For the OPH stationarity comparison, let $s_R$ be the entropy change at fixed proper volume, including the change of records when the boundary is moved. To use only an omitted charge, difference at independently matched ordinary stress. The [stationarity theorem](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) then requires

$$
 s_R-e_R=\eta \int D_R K\,d^3x .
$$

The allowance for $e_R$ must include stationarity, survey and finite-resolution errors, background and nonlinear corrections, and any imperfect matching of the visible inventory. The continuum calculation is analytic. The Lean file checks the finite cancellation of the boundary displacement, weighted sums and the subsequent implications.

**Two enclosing radii.** Take $0<a<b$. Form
$$
 Q_{ab}=\frac{2[b(s_b-e_b)-a(s_a-e_a)]}{b^2-a^2}.
$$
A cell at distance $d\le a$ contributes its entire integrated $\eta K$. At $a<d<b$ it contributes the fraction $(b^2-d^2)/(b^2-a^2)$ and beyond $b$ it contributes zero. This holds for signed inputs. With the support inside $a$ it eliminates the second moment and returns $\eta\int K$. For $|e_i|\le E_i$ the error in using the raw readings is at most $2(bE_b+aE_a)/(b^2-a^2)$.

**One scale, many centres.** Alternatively use properly calibrated windows $D_c$ and weights $w_c$ with $\sum_c w_c D_c(x)=1$ everywhere on the changed source. Then $Q=\sum_c w_c(s_c-e_c)=\eta\int K$. The weights can be checked on unit cells independently. This route does not ask for a modular first law on a larger region. Missing coverage contributes at most $\eta\sum_i |K_i||1-\sum_c w_cD_{ci}|$ for integrated cell values $K_i$.

**Clock and motion.** Let $P_{ij}=\delta G_{ij}$ and let $B=\oint x_iP_{ij}n_j\,dA-\int x_i\partial_jP_{ij}\,d^3x$. By integration by parts $B=\int P_{ii}$. The divergence term vanishes under the static linearized Bianchi identity. The rim term vanishes on a vacuum boundary, even when there are interior pressures and supports. Neither conclusion follows from a single rest-frame measurement. Trace reversal, $R_{00}=\nabla^2\Phi$ and the flux of the inward acceleration of freely released clocks give

$$
 -8\pi\eta r^2\,\delta\bar a_r=Q+\eta B .
$$

This predicts the angular mean at a surveyed radius $r$ enclosing the source. Spherical symmetry gives the same reading in each direction. In an exterior with $B=0$, every positive $Q$ forces attraction once its lower bound exceeds the propagated errors. A calibrated ordinary first law $s_R=2\pi\int D_R\,\delta\rho$ gives $Q=2\pi\Delta M$ and $G_N=1/(4\eta)$. It must be checked against independently weighed matter. A positive area signal with $B=-Q/\eta$ instead gives zero release. This difference is why a test of the pressure or the exterior remains essential.

## The galaxy test uses a radial reading

For a static spherical metric with areal radius $r$, lapse $N$ and $F=(dr/d\ell)^2=1-2m/r>0$, the measured proper radial thickness $d\ell$ and the shell areas determine $m$. At each radius compare small proper balls of a stationary observer and a radial observer of Lorentz factor two. In a static frame with zero radial energy flux, their Einstein contractions $k_0,k_2$ give $G_{\hat r\hat r}=(k_2-4k_0)/3$. The radial curvature identity and geodesic equations give the exact spherical relations

$$
 -r^2\ddot r_{\rm release}=(r-2m)v_{\rm circ}^2
       =m+\frac{r^3}{6}(k_2-4k_0).
$$

Here the release starts at rest, dots use the released clock's proper time and the circular speed is measured locally where a circular timelike geodesic exists. This formula uses the total metric. Difference the two predictions for a source contrast. The same observations give $(\log N)'=v_{\rm circ}^2/r$. One clock normalization fixes $N$ and a ray of impact parameter $b_\gamma$ then obeys $|d\phi/dr|=b_\gamma/[r^2\sqrt{F(N^{-2}-b_\gamma^2/r^2)}]$ between turning points. This is an optical prediction once the geometry and endpoint frames are calibrated. [Independent orbit and light tests](../../row_19/active_profile/)

## What the checks decide

* If the raw pooled slopes at the original home are proposed as $s_R$ on successively larger concentric proper balls, the positive reading followed by zero excludes an everywhere nonnegative $K$ at zero error, for **any** increasing radius assignment. This follows from monotonicity of $R D_R$. If two zero readings enclose all changes, even a signed compact source has zero integrated rest signal. A compensated three-shell control gives the same positive-then-zero pattern. None of these statements identifies the hop apertures as proper balls.
* If the two-hop and three-hop families are each proposed as exact positively weighted covers of the same source, the former gives $w_{\rm home}\ln(2)/66$ and the latter zero. The discrepancy lower-bounds their combined errors even for signed sources. An aperture on one scale alone cannot decide that both cover the full source. The [exchange-area tests](../../row_26/operational_coarea/) directly examine equal-volume and shifted boundaries.
* In the [separate dust control](../../gravity_submissions/areal_mass/README.md), eight strips of stationary clock, echo and angle records give disjoint intervals for three spatial mass lengths. The survey starts at areal radius 8. On the specified pressure-free static exterior, extend each constant-mass interval inward and outward to predict positions at radii 3, 6 and 12 after 1/8 and 1/16 of the released clock's own time. All 18 archived endpoints lie in the corresponding interval and outside both alternative intervals. A static lapse on the same spatial slices would miss all 12 populated endpoints. This is a retrospective cross-check with separate readouts. That construction supplies the relation of the metric to the source. Its coupling cannot be credited to Reciprocal Seam.

On Reciprocal Seam a viable positive result still needs a responsive calibrated proper survey on the same source, a controlled boundary moment and a coupling to independently weighed matter. OW-19 further requires a law for how the signed contributions populate the galaxy before observing its motions or light. The comparisons above test two shortcuts for deriving that law and delimit the records to which their conclusions apply.

## Replay

From the repository root with the Level 202 observations mounted, run

~~~sh
python -m model.candidate_laws.reciprocal_seam.openwave.experiments.modular_monopole.weigh --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/experiments/modular_monopole/Monopole.lean)
~~~
