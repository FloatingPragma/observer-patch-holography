# Can exterior electric measurements tell two journeys apart?

[Spacetime paper, Propositions N.113–114](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=308) · [Two-way field comparison](inner_field.md) · [Positions and clocks](outer_space.json) · [Common intervals](outer_agreement.json) · [Independent calculation](outer_check.json) · [Lean identities](OuterEcho.lean) · [Tests](test_outer_echo.py)

**2a · Measurements.** P and W collect signed electric returns from two disjoint panels on the surface. Neither touches the nine charge sites, clocks, source or guards. Each panel at one late stop suffices to recover the order and amount of the transfers during the release from P in the tested class. There is no in-flight colour turn, intermediate inspection, source label or destination question in the inversion. A second launch from Y decides the one contact the first launch cannot see. The reconstruction uses many fresh copies and separate pilot measurements.

**2b · Shared space.** The panels give histories of a charge distribution. The [endpoint comparisons](local_axes.md) separately give a rank-three Gram and oriented unit steps. Matching the nine named sites and the repeated preparations lets P and W assign positions and bearings to the histories. They agree on all 36 ranges, the six cut distributions and five finite differences in their own modular units. Two runs give almost the same terminal probability at T but predict different speeds of the centre of the distribution.

| Reading | First release | Delayed release |
| --- | --- | --- |
| Strict change is possible just after interval | 2 | 3 |
| Contact VH opens in interval | 4 | 5 |
| Probability at T from both panels | 0.0624568–0.0624758 | 0.0624566–0.0624759 |
| Speed of the centre in interval 4 | 7.368–7.453 | 12.592–12.629 |
| Speed of the centre in interval 5 | 3.692–3.728 | 6.621–6.673 |

Speeds are measured in material steps per unit of P’s passive modular clock. The bounds are rounded outwards. The unit comes from a local comparison on separate copies. A clock advance is matched to one interval of the split experiment by the protocol. This supplies no common time zero or free light speed.

## Domain and apparatus

The registrations are from release **20261203-electric-seams-v1**, Level 202, level202-r3000, seed 2026120202, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The [14 rings of field support](outer_chart.json) have SHA-256 **8d413b97cb24d774d0cdda00883ffb0134475c03c71730f48b72cb15ca95d0b3**. Propagating the 52 detector rows back through ten field writes reaches no unresolved boundary edge. The archive supplies the network. The new trials are simulated follow-ups, separate from the r13952 catalogue event.

Use the [joint split action](../../openwave/joint_field/ACTION.md) and [balanced charge preparation](joint_passage.md), exchange angle \(g=\pi/4\), field step \(h=1/3\), electric coefficient \(1/108\). This is a specified joint extension. P is 1549354416, W is 1549354392 and T is 1549365880. Use the [strict double and vacancy](light_motion.md#the-measurements) at 1549365844 and 1549365876. Its flux increment is three or zero. Each trial keeps both possibilities without asking which occurred. The decoder allows an arbitrary fraction of changes and three possible times. The search permits any disjoint grouping of the nine material unit pairs, at most one visit per pair across five intervals, including skipped pairs and empty intervals. This is a restriction on the class of preparations.

After five intervals park the charge and keep the field running for five more. Each home receives the [listed 26 electric counts](outer_returns.json) at that last stop. The first 22 are selected by pilot response, the last four reserved. Use private clocks on 1549354378–1549354425 and 1549365877–1549365879. The [clock reader](joint_plan.py) calibrates the passive phase by its own rest contrast and two marks. Ratios to the first mark remove offsets and uniquely locate the two stops at five and ten advances within the supplied first branch. The passive durations are [0.00842671, 0.00842931] at P and [0.00842675, 0.00842936] at W. The data do not imply that one untouched observer journal already contains all these comparisons.

## What the two inversions need

1. **Measure the response.** At a fixed home, compare nine parked preparations over ten waits. For each tree edge \(e=x y\), delivery to \(y\) differs from delivery to \(x\) by one persistent electric step \(-e\). Subtract to obtain \(D_e(l)\) after \(l\) waits. Use a [direct Y to T pilot](outer_shortcut.json) for the ninth edge. Substituting the tree preparation at T would change the circulation. A separate pilot supplies the full strict response \(R(l)\).
2. **Reconstruct the motion.** Let \(Q_e\) be the signed change at the head of an edge in its exchange, and let \(J_e\) integrate that change from the start through the unit exchange interval. In the first moments the magnetic shear sees \(-J_e e\), while the outgoing electric change before the second shear is \(-Q_e e\). This is equivalent to a transfer of \(J_e\) before the update and \(Q_e-J_e\) after it. For visit \(n_e\), write \(l_e=11-n_e\). The late change from the parked launch obeys

\[
 y=\sum_e [(D_e(l_e)-D_e(l_e-1))J_e+D_e(l_e-1)Q_e]
        +\lambda R(10-s).
\]

The source fraction \(\lambda\), time \(s\), all visits and both current coefficients are unknown. The decoder uses no field incidence matrix or simulator amplitudes. The [tree calculation](outer_echo.py) on 22,080 ordered assignments is a restricted check. The wider [search](outer_net.py) enumerates 58 disjoint sets per interval and 1,746,566 possible schedules. Dropping visits to two unreachable vacancies leaves 16,916 distinct patterns. They act identically because the two vacancies are unchanged and the same field update runs. The enumeration retains collisions of two reachable ends. Testing three source times gives 50,748 hypotheses per panel and release.

3. **Exclude incompatible patterns.** Let \(M\) be the measured columns. Every unknown has modulus at most one. With mean allowance \(\epsilon=5\,10^{-9}\), the right side costs \(2\epsilon\) and the strict pilot at most \(2\epsilon\). Each transfer column costs \(2\epsilon\), each integrated column \(4\epsilon\). On a disjoint set the instantaneous current per contact is bounded by \(2g\sqrt{p_i p_j}\le g(p_i+p_j)\). The sums of the absolute transfers and residence changes over five intervals are at most 5 and \(5g/2\). Allow \(110\,10^{-9}\) per row. For any vector \(w\) the ratio

\[
 \frac{|w^\top y|-\sum_j|w^\top M_j|}{\|w\|_1}
\]

must lie below that allowance or equal it. A numerical projection proposes \(w\), then integer arithmetic decides the inequality on the actual counts with denominator \(2^{67}\). Every rejected pattern has a witness above \(1.50\,10^{-7}\). The [survivors](outer_net.json) independently reproduce the order and strict time in the [tree result](outer_echo.json).

4. **Propagate uncertainty.** On the identified tree the furthest child has depth three, so \(\sum Q_e\le3\). Integrating the off-diagonal drive into an empty child bounds its occupied amplitude at time \(u\) by \(gu\sqrt{p_i+p_j}\). Thus \(\sum J_e\le5g^2/3\). Use the tighter allowance \(\delta=75\,10^{-9}\). For a rounded left inverse \(L\) of the 17 columns, each radius is the absolute row sum of \(I-LM\) plus \(\delta\) times the absolute row sum of \(L\), with a rounding allowance. Even including pilot errors, the maximum row sum of the inverse defect is below .01031, strictly less than one. The four reserved means per panel agree within \(1.89\,10^{-9}\) at the central estimates. The reported radii apply to every compatible decoding, conditional on the mean allowances.

## Resolve the silent visit

From P, YT could have opened at any of the first three intervals or remained unused. Both endpoints would have been empty. No late measurement can distinguish these alternatives on the first launch. Repeat the same schedule from Y and include all three altered controls on fresh copies in random order. The [blinded counts and opening key](outer_visit.json) are separate. Identifying the matching repeat is a preparation record. The observer can predict the YT setting for **each** run before reading the key. Without a match between the preparations only the conditional predictions for the repeats would follow.

At Y, only YW at five and, following a transfer, TX at four can also carry the charge. The [second inversion](outer_follow.py) reverses those two pilot signs and leaves the strict fraction free. The parked field at YT through two waits has mean of modulus below .73 and standard deviation below 4.25 from the [field calculation](outer_check.py). The strict change has zero incident response there for the allowed early times. Using the weaker bounds 2 and 6 gives at least .96 probability on \(|E|\le32\). On that window

\[
 \omega^2=g^2+((1-2E)/216)^2,\qquad
 \frac{g^2\sin^2\omega}{\omega^2}
 \ge \frac{g^2}{2(g^2+(65/216)^2)}.
\]

The product exceeds .418. A fitted zero crossing therefore excludes a real early visit in this calibrated preparation. Allow \(120\,10^{-9}\) per row and test every possible visit with its own left inverse and residual. [Both panels](outer_follow.json) distinguish the two unchanged repeats and all six controls. The independent calculation gives crossings .49972801, .49994615 and .49984616 for the three times. All reserve errors are below \(3\,10^{-9}\).

## Which positions and velocities are fixed?

Use the [endpoint angles](local_axes.checks.json). Two perfect opposite readings at the remote end fix all three off-diagonal entries of each home Gram from the other contrasts. In the tested four-value filter alphabet they all give \(-1/\sqrt5\), with diagonal 1. The least eigenvalue \(1-2/\sqrt5>0\) forces three independent material directions. This uses the material unit, reversal, equal-arm identification and additive displacements. The rank of an internal mode alone would leave the interpretation undecided.

In P’s local arm order, T has word \((-1,1,1)\), hence \(PT^2=3+2/\sqrt5\). W assigns it \((0,-1,1)\). The transformation fixed by the common records sends W’s \((a,b,c)\) to \((-c,1-a,-b)\) at P. It preserves the Gram and matches all nine words. Subtraction gives displacements. Divide by the length for the bearing or by the calibrated duration for the interval velocity. On subtracting, the translation drops out. For matched intervals, multiply W’s transformed velocities by the ratio of W duration to P duration in [0.99969, 1.00032]. At the independent central stock estimates, the largest position discrepancy is below \(2.82\,10^{-7}\) steps and the largest difference of unit bearings is below \(1.66\,10^{-7}\). These are [point comparisons](outer_space.py), separate from the interval bounds.

For each terminal, the unique sequence of sites at the matched cuts follows by reversing the contacts on the identified tree. T gives PPVXTT on both releases. Its moving intervals have speed between 118.633 and 118.671 steps per P modular unit. A stationary interval has speed zero. The predicted T frequency on the first release is \(0.062466310\pm0.000009430\) from P and \(0.062466286\pm0.000016228\) from W. The [fresh direct charge comparison](light_blind.json) gives .062466262. The largest difference over the nine site checks is below .00000921. The direct checks use the first source time only.

The [joint bounds](outer_agreement.py) intersect the independent intervals for the same transfers. Sum the unit displacements times those transfers to obtain the motion of the centre of probability. The sum \(b\) of their half-widths bounds the vector error about \(z\). The bearing error has sine at most \(b/\|z\|\), below .00546 in every interval. For a local duration in \([l,u]\), the velocity lies within \(b/l+\|z\|(1/l-1/u)/2\) of \(z(1/l+1/u)/2\). These predictions concern measurements on repeated preparations. They assign neither a continuous trajectory within a visit nor a position on a particular unobserved copy.

## Accuracy and scope of the checks

* Each simulated field setting uses \(2^{74}\) signs with mean equal to the electric value clipped at ±64 and divided by 64. The generator samples binomial counts in blocks using the linear mean with a clipping allowance. For fewer than 6000 settings the ideal sampling union bound \(2(6000)\exp[-2^{74}(4.9\,10^{-9}/64)^2/2]\) is below \(1.1\,10^{-20}\). This is conditional on independent samples and the numerical probabilities. The repeated copies and such high precision are supplied. This is a simulation, with no laboratory sensitivity claim.
* For the simulated coherent sums, component means have modulus below 8.31 and widths below 5.38. The sum over terminals of squared absolute amplitude sums is below 15. Cauchy–Schwarz on the positive tail and a Gaussian integral bound the clipping correction by \(30(5.38)\exp[-(64-8.31)^2/(2(5.38)^2)]<10^{-18}\). The sign probability rounding costs below \(10^{-12}\) in field units. The clock counts instead use \(2^{48}\) trials and a per-bin allowance of \(2.5\,10^{-7}\).
* The [independent calculation](outer_check.py) uses [ordered products and simplex moments](joint_audit.py). The residence in a visit is the derivative with respect to a far-site price on the ket. The expansion in time-ordered exchanges gives crossing and return densities with positive magnitudes and a separate no-exchange atom. The integrated absolute weights per fraction are at most \(1+g^2/2\). For five Gaussian quadrature nodes in each continuous measure the squared monic norm is bounded by \(2^{-18}\) times its mass using the shifted Chebyshev polynomial. On a circle of radius 15 about a real residence, the two real-path drive norms sum to at most 1.2, the drive derivative is below .1, and the scalar phase derivative has modulus at most \(5/108\). The ordered exponential with an optional residence factor is bounded by \(16\exp[(.12+5/108)15+1.5^2/2]\). Divide by \(15^{10}\) and multiply by \(10(1+g^2/2)^9 2^{-18}\) for the telescoped ideal quadrature error below \(4.44\,10^{-13}\) per terminal integral. The solver uses a finite moment series and floating point. The Lean proofs cover algebraic identities and inequalities. The numerical solver, detector assumptions and sampling model are outside those proofs.
* After opening the controls, propagate the independently calculated currents forward through the traced faces. The largest difference from any of the recorded electric means is below \(1.70\,10^{-9}\), inside the \(5\,10^{-9}\) allowance. The controls reject a reversed clock, a flat response, inconsistent angles and incompatible crossing intervals. The full [replay commands](RECONSTRUCTION.md#provenance-and-replay) include both generators and inversions.

This is a finite inverse for selected surface records with a specified joint action and class of releases. The [coherent comparison](light_coherence.md) uses another instrument at the endpoint. Neither measurement establishes that the r13952 excitation enters a common continuum field. The additional light calibration and [proper-area response](beam_tides.md) remain open on the same source.
