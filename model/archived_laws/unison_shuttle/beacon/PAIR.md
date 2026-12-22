# Two readings during the same journey

**Home 0 sees both a charge following a path and a changing
electric circulation along that route on three of eight
passages.** Two survive the wider allowance for earlier tests.
The same openings support both measurements. Each signal
can be separated from the other exactly in this comparison.

[Plan](PAIR_PLAN.md) · [Source at 0](pair.py) · [Check at 1279](audit_pair.py)
· [All readings](pair.json) · [Tests](test_pair.py) · [Proof](Pair.lean)

## 1 · A test during passage G

Consider the [double followed from 0 to 1019](../transit/CARRIERS.md)
on the fully settled L3 Shuttle survey 1020040. There are
190 closes from 561 through 750. The [long numerical
forecast](PRECISION.md) for that departure failed. We can
still compare two actual instruments during the journey.

Read the opening means at labels 562 through 751, one per
edge per write, and the loop measurements at 562 through 750.
The transaction words establish the path, with each identity
ending when two nonzero signs meet. This test needs no
integrated field forecast or initial difference. Use exactly
the same procedure on every passage A through H, including
the negative signs. Home 0 has these reports at its seal.
Home 1279 checks the same history. Align the reporting
references at $\pi/(6\log 3)$ per active write. The selection
uses the completed journeys, including later visits.

## 2a · Two directions in the opening measurements

Write $Y_s$ for the vector of opening means immediately
**after** close $s$. Let $D$ sum signed readings at each
home and $A$ form oriented rings, with $DA=0$.

* **Path.** Put the travelling sign at the visited home and
  zero elsewhere, for each of $N$ closes. Multiply by $N$
  and subtract each home's sum over the trip, giving $h_s$.
  Weight $Y_s$ by $v_s=D^\top h_s$. This compares the
  signed reading at each visit to its mean at the same home
  during this trip. The prediction from [charge balance](../../unison_loom/BALANCE.md)
  is $\sum_s h_s^\top q_s$, using all recorded charges.
* **Circulation.** For each close after the first, retain
  rings on which no participating home moved charge on
  **any** side during that write. Use its recorded loop
  combination $Z_s=(2\Im X_3-3\Im X_2)/5$. On rings of
  length $r$ set $u_s=-\mathrm{round}(2048Z_s/r)$, zero
  elsewhere. Compare $Au_s$ to $Y_s-Y_{s-1}$. The sign
  follows the loop contribution to [electric balance](../cycles/METHOD.md).
  The net opening weights are $w_s=A(u_s-u_{s+1})$,
  zero-padding $u$ outside its labels.
* **Along the route.** Repeat the circulation comparison with
  rings touching a home visited during the passage. The sign
  can be elsewhere at the instant of observation. A positive
  result need not have been caused by that sign.

Both weights cancel fixed edge offsets. At each close
$v_s^\top w_s=h_s^\top Dw_s=0$ exactly. Arbitrary changes
of home potentials leave the circulation unchanged. They can
affect the path contrast. Only fixed offsets are removed from
the signal used for the joint bound.

Condition on preparation, opening differences, steering errors
and loop measurements. Under the [instrument calibration](../cycles/METHOD.md)
this fixes both weights, leaving independent variance 3 in
the opening means. The loop meter chooses a direction. Its
noise can reduce sensitivity. No comparison treats its reading
as an exact prediction of the electric magnitude. For either
weight the error is $\sqrt{3B}$ with $B$ its squared norm
after folding repeated uses of each opening.

| Trip | Origin closes | Path | Path minus prediction | All quiet rings | Quiet on route |
|---|---|---:|---:|---:|---:|
| A | 204–273 | 5.16 | 2.49 | 13.88 | 3.67 |
| B | 33–80 | 2.70 | 0.48 | 14.21 | 4.99 |
| C | 81–121 | 2.60 | 0.59 | 12.05 | 2.24 |
| D | 570–745 | 3.12 | −1.24 | 23.36 | 8.89 |
| E | 542–813 | 5.04 | −0.39 | 28.03 | 12.80 |
| F | 499–557 | 3.27 | 0.79 | 13.36 | 3.92 |
| G | 561–750 | 5.16 | 0.62 | 23.62 | 8.79 |
| H | 705–815 | 3.31 | −0.13 | 19.06 | 7.05 |

Entries are in detector standard errors. Use 3.60472 as
the two-sided cutoff, rounded up for 32 simultaneous tests
at 1% total error. The path and route circulation both clear
the cutoff on A, E and G. At 3.76483, including the earlier
28 station and path comparisons, only E and G clear both.
All path contrasts agree with the unit prediction at this
precision. This is a retrospective family on studied records.
Overlapping passages cannot count as independent histories.

The [second calculation](audit_pair.py) at 1279 rebuilds the
paths and quiet rings from each home's own contact words. It
sums differences of openings around each ring. All 24 integer
weight digests, squared norms, ring counts and path predictions
match exactly. The absolute differences in continuous scores
are below $4\times 10^{-9}$.

## 2b · What follows for the same flux

For a positive measured contrast $C$ take its positive lower
limit $L=C-z\sqrt{3B}$ when available. The [finite implication](Pair.lean)
uses two such limits simultaneously for the same mean opening
signal $\mu$ after fixed offsets. Orthogonality permits addition,

$$
\sum_i \mu_i^2\ \ge\
L_{\rm path}^2/B_{\rm path}+L_{\rm route}^2/B_{\rm route}.
$$

On G the two terms exceed 7.23 and 80.51 respectively at
the planned cutoff. Under the [aperture, flux, energy and
optical premises](BALANCE.md#2b--what-the-measured-premise-gives)
the area-weighted six-direction focusing ratio
$\sum_i a_i F_i/(\kappa e^2)$ exceeds 58.49. This calculation
uses one circulation comparison only. The all-ring and
route weights overlap. The ratio describes the selected
openings and says nothing about a particular beam without
further calibration.

The measured parts are the two contrasts on the same delivery.
A network of currents and local turns can also produce them.
No measurement here establishes a stable particle species,
a radial distance, a physical stress tensor or a gravitational
change in a light return.
