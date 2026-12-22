# Electric balance from three contacts and two loops

**1 · Repair, 2a · Local readings, 2b · Shared records.** In Unison Loom
the ordinary transfer predicts the change in a home's outward electric sum.
The measured loop traces also predict a circulating force which that sum
cannot see. This checks the central component of the specified update.
Arc remains the reference law. Loom is a candidate and the final law is open.

[Plan](PLAN.md) · [All eight deliveries](manifest.json) · [Reader](balance.py) ·
[Estimates, sufficient products and receipts](balance.json) · [Checks](test_loom_balance.py)

## Which records enter

Home 0 and the last home (79 or 319) agree on the active records. Use every
origin write before delivery, including the last repair. L1 supplies 58 writes
across four trials, L2 supplies 362 across four. The sensitivity check omits
L2-6093, leaving 197 L2 writes. No reconstructed link, electric matrix, seed,
hand trajectory or physical clock enters the estimates. Write number matches
the two ends of a transaction.

Let \(f_e\) be the gain of the lower-numbered home and \(D\) have entries +1
there and −1 at the other end. The three before/after tuples telescope to
\(Df=\Delta q\), where \(q\) is load minus that home's own initial load.
The rival marked source multiplies each transfer by the gaining home's
end-of-write sign, as in [Weave](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/CONTINUITY.md). A delayed
source uses the preceding write's transfer, initially zero. All alternatives
keep the observed loads, trigger paths and signs as conditioning information.

Write \(e=\Im\operatorname{tr}_3 E\). On each edge the mean opening report
\(o=(\mathrm{lo}+\mathrm{hi})/2\) measures \(e\) and the closing report
\(c\) measures \(e'\). Both errors have variance \(1/s\), with declared
\(s=1/3\). Under the [Gaussian instrument](law.py), condition on openings
of the loads, ballots and all admitted comparator **differences**. Those
differences cancel the electric reading. They determine the transfers,
stopping and link evolution. Hand signs can depend on the links but use fresh
draws. Conditioning on those signs too leaves the mean, closing and loop
imprecisions independent. Conditioning on the mean reports would invalidate
this argument. A check using 171,840 L2 differences of closing and next
opening gives \(s=0.33459\), individual 95% interval 0.33236–0.33683 from
the chi-square law of \(s\sum(c_t-o_{t+1})^2/2\).

## Gauss comparison

Each home tests \(Do=q\) and \(Dc=q+\Delta q\) in expectation.
The local panel scans homes by ID, keeping one whenever no neighbour was
kept. Its 31 or 133 homes share no edges. For all homes, covariance per
read is \(L/s\), \(L=DD^T\), rank \(N-1\). Remove one redundant home and
whiten using the principal minor. Testing the increment \(D(c-o)\)
doubles that covariance. A global sum alone vanishes identically.

| L2 readings | Gain ± model SE | Unit over zero | Over reversed | Over marked | Over delayed |
|---|---:|---:|---:|---:|---:|
| Home 0 only, levels | 0.708 ± 0.530 | 0.74 | 5.03 | 268.30 | 1.00 |
| Local panel, levels | 0.993 ± 0.017 | 1,800.44 | 7,250.43 | 33,336.81 | 299.22 |
| Local panel, increments | 0.985 ± 0.079 | 76.76 | 311.86 | 302.78 | 223.50 |
| All homes, levels | 0.996 ± 0.008 | 8,656.33 | 34,756.98 | 84,196.93 | 966.31 |
| All homes, increments | 0.984 ± 0.045 | 235.63 | 958.11 | 812.74 | 639.75 |
| Circulation increments | 1.013 ± 0.049 | 216.24 | 853.78 | 561.81 | 412.73 |
| Complete edge increments | 0.998 ± 0.033 | 451.86 | 1,811.88 | 1,374.55 | 1,052.48 |

The last four columns are differences in conditional log likelihood in nats,
using fixed unit gain. Each fitted gain is a separate diagnostic from the
whitened scalar regression. Home 0's increment alone actually favours zero
by 0.46 nats. The local panel's levels give 1.111 ± 0.084 on L1 and
0.971 ± 0.022 on L2 without the longest run. These comparisons reuse data.

## Testing the force missed by every charge cut

Orient each ring from its smallest home to the smaller ring neighbour.
Let \(C\) be the signed edge by ring incidence, \(m\) the ring lengths
and \(B=h C\,\mathrm{diag}(6/m)\), \(h=1/3\). Each edge borders two rings.
Use their noisy opening traces to form
\[
 z=(2\Im\operatorname{tr}_3 W-3\Im\operatorname{tr}_2 W)/5.
\]
Denote the noiseless value by \(g\). Taking the skew part of a loop and
subtracting its common trace gives exactly this central combination.
Reversing the traversal changes its sign, and cyclic reordering preserves
the trace. Thus the [specific force](connection.py) predicts
\(e'-e=f-Bg\). Since \(DC=0\), this propagates Gauss from zero opening.
The same balance would survive dropping the force completely.

The statistic \(c-o+Bz\) has mean \(f\) and covariance
\((2I+\alpha BB^T)/s\), \(\alpha=13/25\). This likelihood integrates the
loop imprecision into the residual. The rank-319 cut space and rank-161
circulation space on L2 are orthogonal. In the circulation row, zero means
omitting just the circulating source while retaining the same charge
balance. Fitting ordinary and marked sources together on all edges gives
rank two and coefficients 0.989 ± 0.038 and −0.017 ± 0.038. Without the
longest run, the ordinary source alone gives 0.943 ± 0.040 and beats
omission by 277.13 nats.

To test a proposed force multiplier \(b\), fix the ordinary source.
Set \(x=c-o-f\) and form
\[
 r=x+b Bz,\qquad v=B(z-\alpha b B^T x/2),\qquad
 V=(2I+\alpha b^2 BB^T)/s .
\]
Under that hypothesis \(r\) has zero mean and covariance \(V\). The two
error terms in \(\mathrm{Cov}(r,v)\) cancel, so joint Gaussianity makes
\(r\) independent of \(v\). Consequently
\(\sum v^T r/\sqrt{\sum v^T V v}\) is standard normal conditional on
the directions. Sums include all writes and trials in the panel. The
reader uses singular coordinates of \(B\). The tests repeat this directly
in edge coordinates.

| Panel | Nominal +1 | Omitted 0 | Reversed −1 |
|---|---:|---:|---:|
| L1 | 0.48 | −7.19 | −10.52 |
| L2 | 1.45 | −23.97 | −34.77 |
| L2 without longest | 0.67 | −18.72 | −26.75 |

These test statistics distinguish the three stated responses. The results
depend on the noise model and the trace convention. A classical source
of the same joint readings remains possible.

## What the source pays in one step

With the declared metric \(-\operatorname{tr}(XY)/5\) and central generator
\(Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)\), one has
\(\langle E,Y\rangle=e/6\). Applying the source first changes half the
squared electric norm by a quantity estimated by
\(W_s=f^T o/6+\|f\|^2/12\). The midpoint work estimate is
\(W_m=f^T(o+c)/12\). The conditional error variances are respectively
\(\|f\|^2/(36s)\) and \(\|f\|^2/(72s)\). Across L2 the totals are
294.69 ± 22.15 and 280.95 ± 15.66 in model units. The difference −13.75
compares with \(-\sum f^T Bz/12=-13.31\). Its residual SE is 16.35 from
\(\sum f^TVf/144\) at unit force, too large to resolve this correction.

There is a load-only prediction for the cut part. Put
\(P=D^T L^+D\). Then the expectation of \((Pf)^T(o+c)/12\) is the
change in \(q^TL^+q/12\) by \(Df=\Delta q\). The L2 total predicted
is 24.40 and the reading 20.68 ± 11.03. Regressing these individual
write readings on their predicted changes with variance
\(\|Pf\|^2/(72s)\) gives gain 1.027 ± 0.091. These are derived work
readings. No independent energy meter, exact nonlinear energy conservation,
complete non-Abelian Gauss measurement or physical charge unit follows.
The [linear energy theorem](../../../Lean/Screen/TemporalMaxwellEvolution.lean)
has different evolution hypotheses.

From the repository root run

    python3 -B -m model.candidate_laws.unison_loom.balance
    python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/unison_loom/test_loom_balance.py
