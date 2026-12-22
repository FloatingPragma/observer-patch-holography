# Can a remote cap change cost an entire sample of the local signal?

**No, for this matched electrical comparison.** The release settings
first give a phase-independent time marker on write 4. Reversing
the distant cap raises the measured dipole cost, yet the local
detector reports exactly the same readings on 4. Even a clock
model allowed to rotate every reading separately cannot replace
those readings by the previous ones. The test identifies the
progress of a particular signal. It leaves proper time, signal
travel time and gravitational redshift open.

[Retrospective plan](PLAN.md) · [Additional equal-reading test](COLLISION_PLAN.md)
· [Reader](read.py) · [Results and all misses](results.json)
· [Verified recordings](../shape/pair/README.md)

## 1 · 2b · Which comparisons match?

Use all 1,024 complete L1-159 [exhaustive](../pair_motion/PLAN.md)
and [reversed](../pair_motion/STOCK_PLAN.md) repairs. The two seeds
are 1591006 and 1591014. Receivers 0, 79, 47 and 11 agree on each
active history. We checked all 184 original settlements used for
the bounds below against their deliveries again. Each reporting
home counts $\pi/(6\log3)$ per active write. All references to
writes below are to origin labels in this protocol.

* At 11 reverse the cap at 4, holding its three release choices
  at 47 fixed. At 47 reverse the cap at 7 and hold the three
  choices at 11 fixed. Keep the other polarity fixed in each
  comparison. Try all eight settings of the reporting home's
  three offers on 2. These eight settings make one group. Every
  baseline is pp or mm. Each higher-cost arm reverses one sign.
* Require all eight pairs to match in every transfer on 2 and 3
  and in the reporting home's appointments and words through 3.
  All 128 groups match locally. The transfer requirement retains
  94 and excludes 34. This restricts the conclusion to those
  histories. No selection uses a loop answer.
* All five changed boundary gains reverse. The first closing
  meters shift by the corresponding signed differences. The
  [dipole cost](../shape/pair/README.md) rises from 0.00954044
  to 0.04317224 or 0.08160636. The full squared opening gain
  norm is unchanged. The experiment changes a measured angular
  component, with no assumption of added total energy or mass.
  None of the changed edges belongs to the three corner loops
  at the reporting home.

The initial difference is a gradient, so it leaves the loop
forces unchanged. The [gradient induction](../shape/pair/README.md)
predicts matching loops through 4 on these histories. All 564
retained groups of readings (94 groups, three corners per home,
two complex traces) match exactly between the two arms through
4. This checks the surface explanation. To test a timing
interpretation we still need a marker that distinguishes 3 from 4.

## 2a · The marker and the missed sample

For a fixed seed, corner, block and write the detector reports
$Y_b=\mu_b+\xi+r_b$, indexed by the local setting $b$. The
unknown complex error $\xi$ is the same across the matched arms
and settings, including both probe orientations. The [protocol](../pair_motion/settle.py)
preserves those draws. We allow an additional complex discrepancy
$|r_b|\le\epsilon=10^{-7}$ per report. This is an arithmetic
allowance. The detector error itself is much larger. Distinct
labels can have different errors. True means satisfy
$|\mu_b|\le m$ for a block of size $m=3$ or 2.

On 2 the reading precedes the release kick. It is the same across
all eight settings. On 3 the transfer can only rotate the trace
of this block. For signed circulation $c_b$ of the gains on 2
the relative phase factors are $z_b=\exp(i c_b/9)$ or
$\exp(-i c_b/6)$. The predicted form $Y_{3b}=a+z_b u$ fits
every group to within $5\times10^{-15}$. Arbitrary phases and a
common gain can therefore hide the change at this step. On 4
the loop forces have also acted. The readings no longer lie on
a common circle in **any** of the 564 comparisons.

A direct check takes weights $w$ orthogonal to the constant,
real and imaginary columns of the readings on 4, with
$\|w\|_1=1$. Then

$$
 \left|\sum_b w_b |Y_b|^2-\sum_b w_b |\mu_b|^2\right|
 \le 2m\epsilon+\epsilon^2.
$$

Expanding $|Y_b-\xi|^2$ cancels the arbitrary error exactly.
The reader uses a least-squares projection and checks the result
with the four distinct readings and rational arithmetic. The
absolute contrasts range from 0.00002830 to 0.07241. Using the
earlier common power on 3 in place of 4 would give zero even
with a free common gain. A fixed phase or a separate rotation
at every reading would make no difference to this test.

### A bound with a specified continuous reading

Let $P_b$ be the low-cost power on 4, $Q_b$ its power on 3,
and $P'_b$ the higher-cost power on 4. Matching detector reports
give $|P'_b-P_b|\le\delta=6m\epsilon$, conservatively allowing
an extra $\epsilon$ difference between the displayed numbers.
Test a loss of fraction $\lambda\in[0,1]$ of the last change,

$$
 P'_b=g[(1-\lambda)P_b+\lambda Q_b]=\alpha P_b+\beta Q_b.
$$

Here $g$ is a nonnegative power gain common to the eight settings.
Only **if power interpolates linearly with elapsed clock time**
does this bound a fractional delay in ticks. Without that
calibration it tests the stated mixture of two powers.

The strongest group is 1591006 with a double at 47, reported
at 11, corner 12, doublet, mm to pm. The changed cap is three
corner steps from the detector. Fix 47's release assignment at
zero. The full settings 0, 16, 24 and 56 give the four distinct
answers. The power contrast is 0.07241324. Under the first
rotation calibration, $Q_b=Q$ and

$$
 Q\ge\left(\frac{(|Y_{3i}-Y_{3j}|-2\epsilon)_+}
 {|z_i-z_j|}\right)^2=2.52265\ldots
$$

using the widest phase spacing. Subtract $2m\epsilon+\epsilon^2$
from the absolute power contrast to get $D$. The contrast forces
$|1-\alpha|\le\delta/D$. Hence $\beta Q\le\delta(1+m^2/D)$.
Using $\lambda=\beta/(\alpha+\beta)$ gives a limit of
**0.0000268**. At fixed unit gain the limit is **0.0000166**.

### Removing the rotation calibration

The [second test](COLLISION_PLAN.md) uses pairs of settings
with identical low-cost readings on 3 and distinct readings
on 4. A missed sample predicts equal magnitudes on 4 across
each such pair, for arbitrary phases and a gain common within
each group. All pairs at a fixed seed, corner and block must
then have a common centre for their perpendicular bisectors.
Take three pair differences, choose unit 1-norm weights
annihilating the real and imaginary differences, and apply
the weights to the differences of squared readings. The
unknown centre cancels. Six of the 24 seed, corner and block
choices give an incompatibility. Keep the other 18 open.

The strongest is 1591006, home 47, corner 21, doublet.
Hold the remote release assignment at zero. Use local settings
2 and 7 with a vacancy at 47 and mm to mp, then 0 and 4 with
a double at 47 under each of pp to pm and mm to mp. The
absolute weighted difference is 0.00842154. Thus at least one
pair has $|\Delta P|\ge d=0.00842154-4m\epsilon-2\epsilon^2$,
while $|\Delta Q|\le e=4m\epsilon$. For each of these three
groups, at least one third power exceeds $A=0.10354$, by half
the observed diameter less $\epsilon$, squared. It follows
in the group containing that pair that

$$
 d|1-\alpha|\le 2\delta+\beta e,
 \qquad \beta A\le\delta+m^2|1-\alpha|.
$$

For a **common missed fraction across these groups**, these
give $\lambda\le0.01095$ allowing a separate gain per group.
At unit gain $\lambda\le2\delta/(d-e)<0.000286$. The
inequalities use no prediction of a field mean. They require
matched detector errors and the block magnitude bound.

## Limits and replay

These are retrospective laboratory comparisons. The same
settlements enter several contrasts. No single observer has
all arms in its history. With a single measured complex reading
and known template magnitudes, the best separation of two
specified magnitudes under free phase is the radial gap divided
by $\sqrt3$. The largest such benchmark for the full missed
sample at unit gain, using the surface predictions on these
records, is only 0.819 standard deviations rounded up.
Neither comparison excludes time-dependent changes of gain
specific to each release, an arbitrary clock interpolation,
a response arriving later, or a model that distinguishes the
records through altered transfers. The measured response
calibrates an internal marker without proving that the angular
cost couples to gravitational time dilation.

Run from the repository root. The last command uses the full
archives for the optional delivery check.

```sh
p=model.candidate_laws.unison_thread.trace_clock
python -m "$p.read"
python -m pytest -q model/candidate_laws/unison_thread/trace_clock
python -m "$p.receipts" ../runs/thread-pair-159
```
