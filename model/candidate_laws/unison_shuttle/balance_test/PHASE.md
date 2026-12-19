# What can the crossing itself imitate?

**A stopped or half-speed hand remains distinguishable on each
of the six histories if a crossing has opposite scalar phases
in the two directions.** Let each direction choose its own phase
and this test resolves none of the alternatives.

[Question and hypotheses](PHASE_PLAN.md) · [Same signs](README.md)
· [Scores](phase.json) · [Proof](Phase.lean) · [Checks](test_phase.py)

## 1 · Two directions constrain one phase

Keep the recorded settings for every [pair](pairs.py). Order the
two signs from the lower to the higher home number and back.
After the crossing the two blocks evolve separately until read.
For a trial speed the positive probabilities are
$p_s=|u_s+e^{is\phi}v_s|^2$ for $s=1,-1$. Thus the two-vector
of means has form $a+B(\cos\phi,\sin\phi)^T$. Here
$a_s=|u_s|^2+|v_s|^2$ and row $s$ of $B$ is
$2(\Re(\bar u_s v_s),-s\Im(\bar u_s v_s))$.
The phase can differ on every pair.

For positive sign indicators $X$ and affine score $k+n^T X$,
the largest conditional expectation is at most
$k+n^Ta+\|B^Tn\|$. This works for any dependence within the
pair. The [reader](phase.py) chooses among 128 slope directions
and nine mixtures with a constant, retaining a constant fallback.
It maximizes expected log gain under the nominal independent
model using only the settings. The bound covers the full circle
for each candidate. The 128 directions restrict the search for a
good score, with no restriction on the trial phase.

Normalize each score to have conditional mean at most one under
the trial. The product then has expectation at most one if the
conditional predictions hold given past pairs and settings.
A separate test allows unrelated phases in the two directions.
It clips each nominal probability to the interval
$[(|u|-|v|)^2,(|u|+|v|)^2]$ and takes the likelihood ratio
against that endpoint or interior point. For a single sign
the expectation is linear in its actual probability and
maximal at the clipped end if the nominal lies outside.
Multiplying these two factors requires conditional independence
within a pair for given phase choices.

[Lean](Phase.lean) proves the marginal, support, clipping and
rounding implications. The offline check converts the recorded
binary64 amplitudes and scores to integers on common scales.
It bounds any non-affine residue by the positive part of the
four-corner difference and checks all corners for the independent
case. This checks the inequalities for 37,219 pair and speed
combinations. The path reconstruction, detector calibration and
logarithm sums remain numerical.

## 2a · Results

The threshold is $\log 8400=9.036$ to three decimals across
84 tests. The two left columns show reciprocal log scores.
The last column takes the maximum over all seven trial speeds.

| L3 start | Frozen | Half speed | Largest with separate phases |
|---|---:|---:|---:|
| 717002 | 33.68 | 24.72 | 3.60 |
| 818010 | 26.45 | 23.35 | 3.85 |
| 919006 | 36.17 | 18.22 | 3.90 |
| 1020040 | 31.87 | 24.75 | 5.65 |
| 1130007 | 28.18 | 12.90 | 3.96 |
| 1240030 | 34.66 | 29.66 | 7.46 |

Only $g=-1$ on 717002 also crosses under reciprocity, at 13.83.
In [file order](phase.json) the seven alternatives are frozen,
half speed and $g=1,1/2,1/4,-1/2,-1$ for the earlier-mean
exposure. This family uses known histories and its own 1%
allowance. It leaves arbitrary rotations within either block open.

## 2b · What if the reference can also change?

At the nominal calibration, give the whole history one free
rate offset $\delta$ in $1+\delta-gU$. The [design calculation](reference.py)
differentiates the ordered operations on the 1279 delivery.
Divide each probability derivative by $\sqrt{p(1-p)}$ for the
independent binary instrument. In each pair project the two
derivatives onto the line perpendicular to the reciprocal phase
derivative. Stack the surviving components over pairs into
vectors $r$ for the reference and $d$ for exposure.
The local information left about $g$ is
$\min_b\|d+br\|^2$. This allows a different phase for each
exchange, with one common offset per history.

[Results](reference.json) give 29.39 to 32.15 units rounded
outwards, 32.8% to 42.7% of what remained after removing the
phase alone. The best compensating offset per unit $g$ ranges
from 0.135 to 0.166. Numerical differences at spacing $1/8192$
change the information by less than 0.000005. A constant
exposure loses all sensitivity in the [control](test_reference.py).
The calculation uses no sign values. It identifies a possible
way to distinguish small changes near nominal calibration.
It neither detects a shift nor extends the finite tests above
to arbitrary reference speeds.
