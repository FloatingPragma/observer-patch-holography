# Do two moving beats keep the same time?

**The slower preparation loses more time.** If the two electric settings use a common velocity ruler, these raw beats cannot both serve as ideal clocks with a universal nonincreasing slowdown. A separate comparison with stored lithium ions tests the required accuracy without assigning a particle mass or a duration in seconds.

[Local returns and frequencies](moving_clock.json) · [Reproduction](moving_clock.py) · [Checks](test_moving_clock.py) · [Stationary action](pair_action.md)

## 2a · Read velocity and phase separately

Use [the same free pair](branch_ratio.md), entry 1235, Level 202 r13952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Supply the repeating guide and coherent preparation as there. The initial reports identify a path. The following queries are simulated follow-ups. Count two continuing local writes per sweep.

1. For the low line at pitch π+j and high line at π+k, holder 1370899719 separately measures the probability of the lower before and after the first turn. The [current identity](centre_current.md) gives each velocity in cells per sweep. Choose j<0<k by these currents alone. First use j=−k and their average v. Then require each to have velocity v.
2. On fresh copies superpose those two profiles with relative phases 1,i,−1,−i on the five-cell plateau. Keep the four launch norms and every trial. Reconstruct C as in the [rest test](pair_action.md). Read 1370899719 at writes 0,2,4 and 1370899724 at release one cell to the right. Read the spatial half-difference Q=arg(C_right/C₀)/2 and temporal half-difference H=−arg(C₄/C₀)/4. The intermediate write checks consistency on the selected phase branch. Integer sweeps leave whole-turn aliases unresolved. No scheduled step substitutes for a clock record.
3. The relative phase is 2(Qr−Hs). Along a trajectory with r=v s its rate relative to the stationary beat 2m is **L=(H−vQ)/m**. The trajectory is inferred from the charge currents. Identifying this phase with a travelling clock is the hypothesis under test. The records establish local phase gradients. They do not track a durable wristwatch.

## 2b · One velocity comparison

Both lines in each row have matched currents. Each setting uses its own stationary reference. No inter-site clock origin or speed of light enters.

| f | Current (cells/sweep) | L |
|---|---:|---:|
| −1 | .1500 | .942011638 |
| 0 | .1500 | .941516307 |
| 0 | .1499 | .941596680 |

The strict ordering in the first and last rows survives errors below .00004 per speed and .0002 per rate factor. Any common increasing conversion of velocity preserves the order. A setting-dependent delay or ruler could change the verdict. In particular a charge moving in different fields need not act as an ideal clock.

The difference is already present near rest. For matched currents let the signed line frequencies be Ω₋,Ω₊ with leading changes −a j²,+b k². Then Ω₋′(j)=Ω₊′(k)=v. Differentiating 2mL=Ω₊(k)−Ω₋(j)−v(k−j) gives 2mL′=−(k−j). Thus

    L(0)=1,    L′(0)=0,    −1/L″(0)=4mab/(a+b).

The two values of the square root are .446987361 and .445154917 cells/sweep. For j=−k the analogous value is √(m(a+b)) from the squared splitting. A constant shift of the mean frequency drops out. Even in one field the symmetric schedule cannot be exactly relativistic on a neighbourhood. If L=√(1−v²/c²) and v=W′(q), differentiating mL=W−qv forces q=mv/(c²L) and W=m/L. That requires W²=m²+c²q². The [nonzero fourth coefficients](pair_action.md) exclude this on the fixed guides. Taking q to zero at fixed m also takes v to zero. It cannot establish equality at a prescribed nonzero speed. A joint scaling of gap and pitch needs its own calibration.

## 2a → 2b · A laboratory comparison

[Botermann et al., Table I and equations 1–4](https://arxiv.org/pdf/1409.7951#page=4) give two rest frequencies and two resonant frequencies for lasers parallel and antiparallel to stored lithium ions. Divide each moving frequency by its corresponding rest frequency to obtain r,t. Test both associations of the two rest lines. Assume the same propagation speed in either direction and the same moving-clock factor for both transitions. Counting wave crests on the trajectory then requires

    r = L/(1−β),       t = L/(1+β),
    β = (r−t)/(r+t),   L_lab = 2rt/(r+t).

No Lorentz factor is needed to obtain this necessary clock reading. The published diagnostic is ε=√(rt)−1. The four central frequencies give 1.47 × 10⁻⁹. Varying each across five quoted widths in either direction gives −1.69 × 10⁻⁸ to +1.99 × 10⁻⁸. These are sensitivity boxes, with no distributional assumption.

Use the ratio r/t alone to choose a speed. For this trial take the speed standard from the appropriate rest curvature above. This is an extra physical identification. Tune the launch by its currents, then compare L to L_lab and predict ε=L/√(1−β²)−1. The product was known in advance. It was never used to tune the launch. A square-root wave passes this calculation at either speed. These are the central readings using the first listed rest frequency for the parallel beam.

| f | Launch | β | Predicted ε |
|---|---|---:|---:|
| −1 | opposite pitches | .33837722 | −9.665 × 10⁻⁸ |
| −1 | matched currents | .33837722 | −9.667 × 10⁻⁸ |
| 0 | opposite pitches | .33837722 | −2.331 × 10⁻⁶ |
| 0 | matched currents | .33837722 | −2.354 × 10⁻⁶ |

For either association the eight prepared L readings fall below even the lower ends of their respective laboratory boxes by over 7 × 10⁻⁸ at f=−1 and 2.17 × 10⁻⁶ at f=0. Changing the speed of light after these launches cannot fix their harmonic means. A different speed calibration before launch would choose different preparations. The [neutral pilot](neutral_pilot.md) tests one independent choice. The comparison tests equivalence of the proposed clocks and propagation conventions. The guide has no established lithium transition or optical detector.

## Resolution

The contrast exceeds .079 in motion and .044 at rest. With fixed preparation and norm weights summing below 8.01, a probability error of 10⁻¹³ contributes under 2.003 × 10⁻¹³ to each complex fringe. Bound each angle error by the arcsine of this error divided by its contrast. The [checks](test_moving_clock.py) allow 6, 4 and 2 × 10⁻¹² on m, Q and H respectively, 3 × 10⁻¹³ on v and 10⁻⁹ on the speed standard. Interval propagation gives under 2 × 10⁻⁹ on L and 3 × 10⁻⁹ on ε. The full-line trial residuals are below 10⁻¹². Extending the current comparison to the isolated infinite-guide lines also costs under 4.6 × 10⁻¹⁰ per current by the .009 spectral gap. Including this and the residual phase errors allows 3 × 10⁻⁹ on L and 4 × 10⁻⁹ on ε. The precision budget describes simulated rates with fixed controls. No finite archive or physical shot count is claimed to resolve such small errors. The strict ordering above needs much less precision.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.moving_clock"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_moving_clock" "$p.test_pair_action"
~~~
