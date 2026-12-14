# Can the two observers keep different clock units?

**Yes. Comparing two preparations cancels the unknown ratio of their tick units if it stays fixed.** On the registered three-holder experiment, two signals sent 536,870,912 continuing records apart have the same separation on reception in both preparations. The measurements resolve changes in the signal probability. A static interpretation of the two intervals conflicts with one proposed geometry even with eight counts of latency drift per preparation.

[Data](paired_lapse.json) · [Propagation](paired_lapse.py) · [Independent recurrence](test_paired_lapse.py) · [Earlier million-count trial](long_tags.md)

## 2a · Read the same signals on two preparations

Use the Level 1 path 0–16–12, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Repeat the [two-tag protocol](tag_intervals.md#two-records-per-trial) on the reference and on the mixture of 99% reference and 1% uniform. Each station counts its own continuing records including waits. The [experiment supplies](../../SPEC.md#which-clock-and-which-order) fresh copies, the long horizon and the release alignment. No such duration is claimed for the archived home record.

At 0 and D=2²⁹ replace 0's colour with an independent random ray. At 12 test for the first ray after three records, keeping both outcomes. Use fresh trials to compare the second match against a blank at each possible first stop. A statistical onset is the first difference in ensemble frequencies.

| Preparation | First match at 3 | Second at D+3 | Second without first test |
|---|---:|---:|---:|
| Reference | .472636 | .500269 | .501443 |
| 1% change | .472845 | .500267 | .501432 |

The earlier three comparisons and blank reads give 1/3. The first test changes the second probability by over .001. The calculation advances the same 27-dimensional comparison by repeated squaring. A separate scalar recurrence checks the final joint branches to 10⁻⁶. These are calculated probabilities, with no claim of that many physical samples or a resolved single-shot arrival. At every even D≥4, the [joint effect](tag_intervals.md#why-the-second-arrival-cannot-disappear) gives a contrast of at least 1/12 at D+3. Keep both appointments at the same phase of the contacts.

## 2b · What this would imply for objective reality

Try a static interpretation for each preparation i. Let zᵢ=Nᵢ(12)/Nᵢ(0) be the lapse ratio. Let g be the proper duration of one count at 0 divided by that at 12. It can differ from one. Require the same g across preparations, uniform calibrated ticks, known emission boundaries and the physical arrival of each tag inside its first detection bin. Bound the change of total delay between the sends by bᵢ receiver counts, including back-reaction. Then

    |D(g zᵢ−1)| < 1+bᵢ.

The unit allowance is the difference of the two unknown positions within their bins. Taking the ratio between the changed run c and reference r gives, for positive lower endpoints,

    (D−1−b_c)/(D+1+b_r) < z_c/z_r < (D+1+b_c)/(D−1−b_r).

At bᵢ=8 the excess must be below 3.353 × 10⁻⁸. The [thin-layer example](../row_26/rim_tide.md#a-control-that-evades-the-finite-test) against its flat reference requires 3.787 × 10⁻⁸. It would need a common drift allowance greater than 9.16 counts or a change in the other assumptions. Multiplying its layer exponent by sixteen passes this timing comparison even at zero drift. Changing g inversely with z would also cancel the effect.

**A stronger limit requires uniformity across horizons.** If the same two static interpretations, apparatus and clock calibrations work for arbitrarily long finite releases with bᵢ/D tending to zero, the two lapse ratios must agree exactly. On a flat inertial reference this gives z_c=1. A central lapse minimum then forces the left outward derivative of N at the changed rim to be nonpositive. With a smooth join this conflicts with a strictly positive inward [release acceleration](../row_26/one_echo.md) there. The finite evidence supplies no such unbounded physical clock. The conclusion restricts this mapping of appointments to arrival times. It leaves other clocks, nonstationary sources, a different station placement and [other geometries](../row_26/same_interior.md) open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.paired_lapse"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_paired_lapse"
~~~
