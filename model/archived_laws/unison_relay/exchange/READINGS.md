# Which results from the gravity literature can we test here?

**The most useful distinction is between locating an impulse and recovering
what another detector would report.** A small set of readings separates
all 48 signed preparations by their means. It still loses too much
information to reproduce another detector's full noise distribution.
The difference can be tested without assigning any interior coordinates.

These are retrospective analyses of [actual Relay settlements](README.md).
Each home advances its own reference clock by $\pi/(6\ln3)$ per active
write. Receiver 14 compares the sealed histories after consent, using one
copy of each selected channel. All twenty receivers agree on those histories.
The paired calibration compares separate executions with shared input errors.
The 256 independent trials have fresh errors. None of the probability maps
below generates evidence or replaces a repair.

## 2a · Which correlation carries geometry?

[Saravani, Aslanbeigi and Kempf, §II and App. C](https://arxiv.org/pdf/1510.02725)
use the short-distance structure of a specified scalar Green function.
[Perche and Martín-Martínez, §IV](https://arxiv.org/pdf/2111.12724#page=9)
give an operational route through localized probes, a Wightman function
and nearby event labels in a chart of specified dimension. Both routes
need a physical identification of the measured function and a controlled
distance limit. [Fewster and Verch, §3](https://arxiv.org/pdf/1810.06512#page=11)
specify how a prepared probe and localized coupling induce an observable.
Their composition results require causal factorization. Agreement under
two repair orders alone cannot establish that assumption.

**A confounding effect the observations can test.** Use one randomly
signed run in each of the 128 [remote triplets](REMOTE_PLAN.md). At 14
take the local waveform used in the sign test. At 4 use the imaginary
block traces on 0, 10 and 11 at writes 2–25. These channels share no
meter errors. For each vector $X$ of readings and calibrated positive
response $\mu$, form $Z=X\cdot\mu/(\sqrt3\|\mu\|)$. The sign $s$ is
withheld for this projection. Under the held preparation the conditional
mean is $s\|\mu\|/\sqrt3$ and the noise has unit variance.

| Across the 128 runs | Pearson correlation | Mean product |
|---|---:|---:|
| Recorded projections | 0.5640 | 1.0366 |
| After removing the common signed drive | 0.1209 | 0.1086 |
| Model with independent errors after removal | 0 | 0 |

For the raw product the shared drive alone predicts 1.1358.
The residual correlation has an approximate Fisher 95% interval
$[-0.054,0.288]$ and two-sided Gaussian-null $p=0.174$.
The raw signals share a measurable cause. This detector leaves
additional correlations unresolved. It gives no license to put the
driven mean into a propagator formula. The next experiment needs
independently calibrated local probes, a variation of their separation
and resolution, and a response that survives control for the common
preparation. See also [Spindle's noise test](../../unison_spindle/THERMAL.md)
and [Loom's quantum comparison](../../unison_loom/QUANTUM_SURFACE.md).

## 2a · Can an incomplete record reproduce another meter's statistics?

[Jafferis, Lewkowycz, Maldacena and Suh](https://arxiv.org/abs/1512.06431)
relate boundary and bulk relative entropy for nearby states to leading
order in the gravitational coupling. [Dong, Harlow and Wall](https://arxiv.org/abs/1601.05416)
and [Harlow](https://arxiv.org/abs/1607.03901) connect subregion
reconstruction to quantum error correction. We borrow the question
of what remains distinguishable after discarding measurements.
The following is a classical statistical experiment. No AdS dual,
code subspace, quantum recovery or entanglement wedge is assumed or
established.

[Reader](information.py) · [All results](information.json) ·
[Tests](test_information.py) · [Bearing experiment](BEARING_PLAN.md)

**Inputs.** Keep 14's imaginary traces on 3, 8 and 9 and its outward
closes on 2–24, plus the corresponding opening midpoints on 3–25.
An extra corner contributes both imaginary traces on 2–24. The target
is the imaginary trace pair at corner 1, copied by 19. Ask separately
about write 25 alone and the whole stream on 2–25. Only the first is
a forecast of one later loop reading. The second is a reconstruction
after withholding one channel across time.

**Test.** For each of the 24 positive impulses, take half the difference
from its negative partner in the controlled sweep. Stack the input means
as rows of $A$ and the target means as rows of $B$. Oddness supplies the
opposite rows. The [independent check](test_information.py) repeats the
comparison with all 48 means from the calibrated response. Both detectors
have independent channel variance three. Seek one map for every setting,
with no source label. We require the right marginal distribution at
each setting. Recovering the actual noise realization or its joint law
with the observed input would be a stronger task.

* **Exclusion for any stochastic rule.** For two source means the
  Gaussian relative entropy is $\|\Delta\mu\|^2/6$ and the optimal
  equal-prior error is $\Phi(-\|\Delta\mu\|/\sqrt{12})$. Processing
  the inputs cannot make distinguishing the two settings easier.
  With 14 alone, impulses +6 and +10 have identical input means but
  different target means at 25. With corners 6 and 4 added, +5 versus
  +6 gives 0.895 nats in the inputs and 1.431 in the full target.
  Optimal decisions on the target would improve accuracy by 5.30
  percentage points. These inputs cannot reproduce the whole stream.
* **Constructive test.** For an input row $X$, the rule $XR+\eta$
  with $AR=B$, $\|R\|_2\le1$ and independent Gaussian noise of
  covariance $3(I-R^\top R)$ has exactly the required Gaussian law.
  This is feasible precisely when $AA^\top-BB^\top$ is positive
  semidefinite. Indeed the inequality makes the map from any linear
  combination of rows of $A$ to the corresponding combination of
  rows of $B$ well defined and contractive. Extend by zero on the
  orthogonal complement. The reader uses the minimum-norm solution
  and checks both its residual and its largest singular value.

| Target | Extra corners beyond 14 | Largest singular value | Result |
|---|---|---:|---|
| Last report | None | — | Identical inputs for a distinguishable pair |
| Last report | 2 | 0.212 | Sufficient |
| Last report | 6, 4 | 0.259 | Sufficient |
| Full stream | 6, 4 | 2.318 | Pairwise obstruction |
| Full stream | 0, 2, 5, 7 | 0.997 | Sufficient with little margin |
| Full stream | All eight other available corners | 0.921 | Sufficient |

Only corner 2 works as a single addition for the last report.
Among the eight optional corners the unique smallest full-stream
set for a **linear Gaussian rule** is the four listed above.
The pair test excludes every set of at most two and 52 of 56 triples.
Four triples remain undecided for arbitrary nonlinear rules.
The fitted four-corner operator has mean error below $3\times10^{-15}$
and covariance margin $1-\|R\|_2^2=0.00683$. These are numerical checks
on this calibration. Different channel errors can change this threshold.

**Independent check.** For the 256 actual independent trials use the
recorded residual $Y-XR$. Its expected covariance is
$3(I+R^\top R)$ because the two real meters have disjoint errors.
The plus sign matters. The four-corner whitened sum of squares is
12,255.33 for 12,288 degrees of freedom (upper tail 0.581).
The one-extra-corner last-report comparison gives 473.26 for 512
(upper tail 0.889). A variance check alone cannot establish recovery.
The construction supplies the implication under the stated instrument.
A detector with less noise or a new source family requires a new test.

## 2b · Which entropy could enter a gravity argument?

The [cut comparison](CUT.md) tests a necessary condition inspired by
[Cao, Carroll and Michalakis](https://arxiv.org/pdf/1606.08444#page=10).
A graph with one weight per measured pair misses at least one
signal-class entropy by 0.212269 bits. This excludes substituting that
specific graph and classical count for the area premise. In
[Cao and Carroll, equations 30–31](https://arxiv.org/pdf/1712.02803#page=14)
a spatial curvature test requires changes of area at parallel offsets
in a linearization about a flat geometry. The angular readings constrain
directions. They supply no offsets or area changes. A second difference
at three calibrated offsets would cancel an unknown affine background
and test a weighted average of the second derivative. This remains
a conditional alternative to the [small-diamond test](DIAMONDS.md).
