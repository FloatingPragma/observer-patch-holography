# What does a moving charge contribute to the field?

**Receiver 0 on L1-990073 follows 293 transfers of positive charge,
270 of negative charge and nine opposite meetings between active
cuts 1 and 114.** Even allowing the field to respond differently
to meetings, both moving currents contribute to its circulating
part. The coefficients are $1.053\pm0.158$ and $1.065\pm0.165$
in the declared units, with one detector standard error. The
specified values are both one. The receiver can also distinguish
this prediction from using the preceding write's current.

[Sealed survey](fresh/shuttle/L1-990073/quiet/home.json) · [Seals](fresh/receipts.json)
· [Plan](SOURCES_PLAN.md) · [All coefficients](sources.json)
· [Decoder](sources.py) · [Separate receiver](test_sources.py)

## 1 · Which observations enter

The [ordinary runs](fresh.py) use the unchanged law and native
instruments. Receiver 0 gets each home’s transactions, three
appointments per write, two opening offers, closing meter and
corner reports. Its own comparisons also include its seal.
Receiver 79 gets the same survey separately. Neither receiver
can use the later survey to intervene in earlier motion.
The reported times are active labels on the origin clocks.
One reference interval is $\pi/(6\log 3)$. No propagation time
is inferred from the alignment.

Use the lower home’s gain $f$ on each edge. A change of one
gives a signed transfer. The two entering loads classify it.
Sum three moves a positive discrepancy, sum one a negative
discrepancy, and sum two with a nonzero transfer removes a
pair. This classification needs both entering loads and the
sign. A parity bit misses strict losses.

## 2a · Which part of the field responds?

[Gauss balance](../../unison_loom/BALANCE.md) fixes the divergence
of the electric signal. On 80 connected homes that constrains
79 directions among 120. A field can also circulate around closed
paths. To test that part, use an orthonormal basis $U$ of the
remaining 41 directions. An arbitrary charge gradient on every
write is invisible to this test.

Use the [following opening meters](../cycles/METHOD.md) $Y_t$
and terminal close for the electric signal $E_t$. The corner
reading $Z_t$ combines two imaginary channels with weights
$2/5,-3/5$. In the stored corner convention let $B$ be oriented
ring incidence times $2/m$ for ring length $m$. The model predicts

$$
E_t-E_{t-1}=f_t-Bz_t,
$$

where $z_t$ is the ideal corner reading. The detector errors of
$Y_t,Z_t$ have respective variances 3 and $39/25$. Condition
on opening contrasts and all nonterminal close errors. This fixes
the schedule, transfers and stopping label, leaving the scored
errors independent in the ideal Gaussian instrument. The following
opening average is independent of its difference. The last close
cannot affect the route. The [time and motion reader](volume.py)
uses no intermediate close as a fresh reading.

Between cuts $i$ and $j$ take the measured vector
$U^\top(Y_t-Y_{t-1}+BZ_t)$ for $t=i+1,\ldots,j$.
In spatial eigenvectors of $BB^\top$ with positive eigenvalues
$r$, the noise variance after the orthonormal sine transform in
time is

$$
3\left(2-2\cos\frac{k\pi}{j-i+1}\right)+\frac{39}{25}r,
\qquad 1\le k\le j-i.
$$

This includes the reuse of one meter with opposite signs at
adjacent differences. Divide by the square root to obtain $y$
and apply the identical projection and division to the currents.
With $X$ the three resulting columns, the coefficient diagnostic
is $(X^\top X)^{-1}X^\top y$ and its covariance is
$(X^\top X)^{-1}$. Drop a column only if absent. A remaining rank
failure gives no estimate. The single total coefficient uses
the sum of the columns $x$. For timing, project $y-x$ on the
whitened late current minus $x$. The tested values are zero
for on time and one for a complete delay.

The calibration fixes the coefficients before observation.
Under the specified equation the conditional distribution of the
diagnostic is exact. A different response can have the same
projections. The [other receiver's calculation](test_sources.py)
uses the higher endpoint, a null space of the incidence, block
Cholesky factors and a separate regression.

### Results per history

Allow 0.01 over eleven comparisons on each of sixteen starts.
The four coefficient intervals and timing interval have half
width 4.026 standard errors, rounded up. The six additional
checks cover the circulating norm, two directional contrasts,
the full balance and both omissions. The first three use a
one-sided threshold. Both tails enter each residual test.

| Receiver 0, L1 | Positive gain | Negative gain | Total gain | Delay fraction |
|---|---:|---:|---:|---:|
| 990026 | 0.107 to 1.979 | 0.268 to 1.874 | 0.467 to 1.695 | −0.454 to 0.824 |
| 990047 | 0.175 to 1.676 | 0.417 to 1.828 | 0.527 to 1.538 | −0.505 to 0.516 |
| 990073 | 0.415 to 1.691 | 0.403 to 1.728 | 0.601 to 1.530 | −0.280 to 0.651 |
| 990113 | 0.292 to 1.996 | 0.083 to 1.879 | 0.374 to 1.601 | −0.377 to 0.861 |
| 990154 | 0.229 to 2.030 | 0.097 to 2.141 | 0.461 to 1.841 | −0.985 to 0.437 |

These five histories resolve both coefficients. Every interval
on the full panel contains the specified coefficient. Six resolve
the positive contribution, nine the negative, thirteen the total
and none the separate loss term. Fourteen exclude a full delay.
Neither the signed counts nor these coefficients identify
particle species, free motion or rest energy.

All sixteen reject omitting the loop term. All retain the broad
balance test, and that test also retains omission of all
transfers in every history. The directional test concentrates
on the signed pattern the recorded motion predicts. A test of
overall squared error spends most of its precision on other
directions. For example on [the two surviving tracks](../rest/ONE.md)
the overall test without transfers gives $p=0.454$, while the
total coefficient differs from zero by 7.53 detector errors.

### The earlier panel

[Initial six tests](VOLUME_PLAN.md) · [Results](volume.json)
· [Independent check](test_volume.py)

The sixteen starts above are separate from the 32 ordinary
rest starts and ordinary 4912. In the earlier set 29 of 33
histories resolve time-varying circulating power, 30 resolve
the integrated circulation contrast and 22 the gradient
contrast. These are the six-test limits. The eleven-test
follow-up resolves the two source coefficients jointly on
six of 33 histories, the total on 18 and the delay on 22.

The additional selected interval on L1-910326, cuts 15–127,
was chosen for work. Allow all 1,906 eligible intervals in
the earlier 32 starts alongside the 33 complete histories.
At the eleven-test threshold the positive coefficient is
0.124 to 2.010, negative 0.029 to 1.928, total 0.338 to 1.707,
and delay −0.649 to 0.799. The interval has no pair loss.
The [two tracks](../rest/one.json) and this test use the same
records. The choice of a follow-up model after inspecting data
has no universal error guarantee.

## 2b · What remains to measure

The two signed responses are observable in a network description.
In the [three-dimensional test](BALL.md) they are the current
through internal faces. An independent prediction of the induced
field on these very same records fails for that vacuum closure.
The [gravity comparison](VOLUME.md) gives a conditional source
bound. It requires an independently justified field calibration,
geometry and coupling.
