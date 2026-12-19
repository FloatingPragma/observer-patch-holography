# Can a charge keep its sign along a route?

**An independent field reading resolves the same sign early and
late on a route of 2,465 moves.** On the complete L4-3805 Unison
Arc sphere, receivers 0 and 5119 read −1.060 ± 0.059 before
write 1189 and −0.946 ± 0.059 after it. They find the route with
the initial inventory, transfer words and field estimates hidden.
The hand signs at arrival depend on the receiving clock. A separate
pulse changes the field reading while leaving the route intact.
Spindle is the reference law. The final law has not been found.

[Reader](charge_identity.py) · [Independent checks](test_charge_identity.py)
· [Reconstruction and forecast](../../../CHARGE_IDENTITY.md)
· [Meter calibration](UNITS.md) · [Replay](#replay)

## 1 · Which reports enter?

Take the 20 complete unforced settlements at levels 0 through 4.
Home 0 compares with 19, 79, 319, 1279 or 5119 respectively.
The [archive reader](archive.py) verifies the files and both receipts.
The paired [pulse reader](flight.py) checks matching addresses, signs
and write counts. The SHA-256 digests of the release manifests are

* 20261218-unforced-v1 `b993374aed660ec108de2ee7f9c03019fa8fc00ec03f03fe010230543b11d621`
* 20261218-spectra-v1 `a16924a79d171568b4d6d84876bbc6272068f22a7ab90d16cfe354e6851d75c8`

For the unforced L4-3805 settlement the manifest has SHA-256
`5b21379d5ecbcfc35105bfaa82387128ba080c346d3232a7143eb028fbf76bb1`
and the common active receipt has SHA-256
`340724460414e820852465ec21a137424a9439f4cc09d1dcbb454107240708d8`.
The reader prints both identifiers for each preparation. A write
matches contact records. No duration is assigned to it.

## 2a · Recovering a track

Count all requested directions through the first complete map as
opening requests. The following columns apply only after that map.
A move exchanges a signed charge with a single. A loss consumes a
vacancy and a double. A meeting of like charges ends both identified
segments. The last column asks how many survivors have a unique
origin at the first complete map if an invisible tag can move
through either exit of a meeting.

| Level | Complete maps / runs | Opening requests on these runs | Later writes | Later requests | Moves | Losses | Meetings | Unique / survivors |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 3 / 4 | 300 | 4 | 8 | 18 | 3 | 0 | 3 / 3 |
| 1 | 3 / 4 | 1,320 | 62 | 103 | 402 | 7 | 11 | 10 / 19 |
| 2 | 4 / 4 | 8,160 | 340 | 1,209 | 5,160 | 58 | 166 | 0 / 18 |
| 3 | 4 / 4 | 42,240 | 851 | 8,475 | 37,448 | 218 | 964 | 0 / 69 |
| 4 | 4 / 4 | 184,320 | 4,930 | 65,996 | 318,184 | 908 | 5,409 | 0 / 92 |

Every inferred close and later transfer matches the withheld reports.
Level 4 needs 65,996 of 37,862,400 available later directions given
the firing masks. L0-41001 reaches the first complete map at settlement,
leaving no forecast. On L0-2801 and L1-2802 the search uses all
60 and 360 directions respectively. Four and five closing addresses
remain unresolved by local elimination. At least one genuine ambiguity
survives on each. After unsealing, change the L0 opening at 16 from
single to vacancy. The same votes give the same firings and settlement
flags yet change the final load at 6. On L1 changing the opening at 33
from single to vacancy changes the final load at 36 under the same test.
These alternatives agree only for this restricted reader.

With only the preceding reports available, forecast each next map by
averaging in partner order. The [finite comparison](../../../CHARGE_IDENTITY.md)
gives the saving S in squared error and predicted separation D.
All 17 settlements with a later write give a positive saving against
each rival. Each individual comparison lies within the stated bound.

| Level | Hold S / D | Uniform S / D | Reverse S / D |
| ---: | ---: | ---: | ---: |
| 0 | 11.04 / 12.71 | 0.84 / 1.37 | 1.94 / 3.19 |
| 1 | 249.26 / 248.90 | 49.01 / 44.10 | 63.70 / 60.46 |
| 2 | 3303.17 / 3313.46 | 717.29 / 708.20 | 878.26 / 865.69 |
| 3 | 23619.87 / 23756.09 | 5084.42 / 5087.69 | 6236.18 / 6211.25 |
| 4 | 199765.13 / 200054.26 | 42399.19 / 42532.40 | 52222.23 / 52245.34 |

## 2a · A separate field measurement

Select the longest segment by move count for each sign in each run,
breaking ties by first move in contact order. Let the edge vector
\(w_t\) be +1 toward the lower address, −1 toward the higher and
zero elsewhere. Use the [calibrated side difference](restoring.py)
G, pin \(m=\sqrt{1.5}/(2R)\), step \(h=1/3\) and precision
\(s=1/3\) of the [reference meter](../../law.py). The surface
weights enter this check only. They play no role in finding the route.

Set \(f_t=G^T w_t\). Drop corners touched by any other transfer
that write and set magnitudes below \(10^{-12}\) to zero. Read
rates Y, closing sides Z and closing pins U from the quiet delivery.
Use the [two half kicks](UNITS.md) to form
\[
 D_t=Y_t-Y_{t-1}+hG^TZ_{t-1}+hmU_{t-1},\qquad
 \hat q=\sum_t f_t^TD_t/N,\quad N=\sum_t\|f_t\|^2.
\]
At retained corners the conditional mean of D is \(q f_t\) on
the support of f. If N vanishes, report no reading. Given the route,
the opening differences that selected it are independent of these
meter errors. Under the Gaussian calibration the variance of the
numerator is
\[
 \frac{N-\sum_t f_t^T f_{t+1}}s+
 (h^2/s+s/2)\sum_t(\|Gf_t\|^2+m^2\|f_t\|^2).
\]
The shared rate at adjacent writes enters with opposite signs.
The second term retains the common side error between corners and
the two independent half kicks. Numbers below give one conditional
standard deviation. To keep the two halves independent omit the
entire write containing the middle move from both halves.

| L4-3805 | First write, contact, origin | Last write, contact, destination | Moves | All | Before | After | Omitted write |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Vacancy | 353, 7509, 3903 | 2025, 167, 3728 | 2,465 | −1.002 ± 0.041 | −1.060 ± 0.059 | −0.946 ± 0.059 | 1189 |
| Double | 1258, 7281, 4015 | 2025, 6418, 3627 | 1,134 | +1.051 ± 0.061 | +1.082 ± 0.085 | +1.021 ± 0.087 | 1643 |

## 2a · Whose hand turns?

Group moves on a segment by write. The last destination in one
group is the next group's first departure home. Check that its hand
fired at both ends of this wait with no intervening reset. For a wait
of one local write, even homes read plus with probability
\((1+\cos\theta)/2\) and odd homes read minus with probability
\((1+\sin\theta)/2\) under a common [turn and reset rule](../../../versions.py).
Use equal-tailed exact binomial intervals with error 0.05/80 for
each quadrature, covering two signs on 20 histories. If both lower
bounds on the quadratures are positive, take the extreme angles
of the rectangle. Every integer multiple of a full turn per write
remains invisible.

For the L4-3805 vacancy, 1,461 intervals contain 1,672 local write
increments in total. The one-write counts are 579 of 620 even and
496 of 654 odd. The turn lies in **0.403 to 0.672 radians** modulo
full turns at this confidence. The double gives 0.372 to 0.766.
These are readings at successive homes.

For each group after the first, test the sign at its last destination.
Let A count that home's writes since its own preceding reset or
preparation. Score the plus forecast
\((1+0.99\cos(A\pi/6))/2\) at even destinations and
\((1-0.99\sin(A\pi/6))/2\) at odd ones. The factor 0.99 mixes in a
fair draw to give every outcome positive probability. Compare with
the best independent plus probability in each group defined by the
inter-move gap, current hop count and parities of departure and arrival.
These competitors know the route summary and can fit the observed
fraction in every group. They omit the receiving home's reset history.

Conditional on the transfer schedule, the ratio of the forecast
likelihood to the maximum grouped likelihood has expectation at most
one under any fixed such competitor. Replacing the denominator with
that competitor's own likelihood can only raise the ratio. This uses
independent sign draws. For 40 possible segments the 5% union threshold
in log units is \(\log(800)\). The comparison is retrospective.
The L4-3805 log gains are 380.70 and 180.61. All eight level 4 gains
exceed 51. The shorter records can fail this test. The L2-3803 vacancy
gives −2.32. The comparison leaves open a carried clock with additional
memory or a different calibration.

## 1 · Does a launch change the motion?

This is a calculation on the law with paired detector noise.
On every matched pulse preparation the first rate at corner 0
changes by \(2^{18}\) to within a relative error of \(3\times10^{-16}\).
All 20 pairs have identical home journals and hand signs. This
checks the [common shift argument](../../../CHARGE_IDENTITY.md)
on the published matched noise.

## 2b · What do the clocks and the charge establish?

The two receivers agree on the order of the moves and the reported
waits. Their agreement leaves the duration and physical length of a
move unresolved. The charge track lacks a response to this drive. A
clock transported with an independently identified particle and
a measure of its rest energy remain open.

## Replay

Use the [paired archives](FLIGHT.md#replay) with ROOT pointing to
the pulse release and its unforced subdirectory. Run from the repository root.

~~~sh
p=model.candidate_laws.unison.round_screen.spectra.identification
python -B -m "$p.charge_identity" ROOT
python -B -m pytest -q model/candidate_laws/unison/round_screen/spectra/identification/test_charge_identity.py
~~~
