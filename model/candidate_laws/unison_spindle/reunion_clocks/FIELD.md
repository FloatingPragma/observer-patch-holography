# Can two instruments see a wait on the same journey?

**The field responds on quiet reports.** Across 11,991 fresh
returns the two receivers find 7,337 contact readings beside
a waiting charge. Even with no forecast of the field and
no transfer on the contact, the electric level changes with
the neighbouring loop readings. The same field data reach
homes 0 and 319 in Unison Spindle and its Loom control.

**The later sign carries a second reading.** On Spindle
the pooled signs reject a stopped hand even when the
detector can choose its final rotation according to the
charge, crossing count and wait length. Loom leaves this
alternative open. Giving each arrival its own calibration
removes almost all power to tell the two accounts apart.

**A common duration is possible.** The measurements still
allow different rates. Identifying either response with
proper time requires a stable calibration across the
compared intervals. The final law has not been found.

[Design](DESIGN.md#can-the-field-and-the-arriving-hand-both-refute-stopping-during-a-wait)
· [Reader](study.py) · [Earlier starts](archive.json)
· [Fresh starts](repeat.json) · [Checks](test_results.py)

## What the two instruments report

The [earlier comparison](README.md) left a transfer effect
in the electric reading. Here the measured contact itself
carries zero transfer. These are counts of **contacts**, so
a single wait can contribute several. Intervals enclose
the allowed electric fall per unit of loop response using
the direct test below. Round all interval endpoints outwards.

| Opening | Earlier count | Earlier multiplier | Fresh count | Fresh multiplier |
|---|---:|---|---:|---|
| Home | 59,540 | 0.944–1.180 | 60,348 | 0.955–1.195 |
| Traveller | 50,722 | 0.903–1.207 | 51,422 | 0.818–1.114 |
| Traveller quiet | 7,187 | 0.685–1.490 | 7,337 | 0.472–1.294 |
| Traveller crossing | 43,535 | 0.881–1.224 | 44,085 | 0.819–1.151 |
| Vacancy travelling | 25,174 | 0.770–1.189 | 25,691 | 0.712–1.115 |
| Double travelling | 25,548 | 0.915–1.364 | 25,731 | 0.799–1.245 |

On the quiet reports the scores against zero are 10.28
and 8.06 standard errors. The guide using a forecast of the
field gives 0.748–1.236 and 0.640–1.135. The guide using
only opening means leaves zero possible on both samples.

Allowing a **different fixed gain on each contact** gives
these ratios with the forecast guide. The opening guide
leaves every nonnegative ratio possible in all six cases.

| Ratio | Earlier | Fresh |
|---|---|---|
| Traveller to home | 0.825–1.112 | 0.831–1.128 |
| Quiet to crossing | 0.655–1.420 | 0.562–1.334 |
| Vacancy to double | 0.672–1.108 | 0.717–1.211 |

### Does the hand turn during the wait?

All 2,993 quiet reports on the fresh travelling arms have
at least one such contact. They end in 2,646 recorded signs.
Of these, 2,345 follow a single quiet report. The remaining
301 follow longer waits. A further 21,403 signs are immediate.

Each entry below is a lower bound on log evidence against
stopping, rounded down. Use the cutoff 10.492 rounded up.
The flexible comparisons use independent draws of final
angles within a group. A common unreported phase linking
the answers could violate that assumption.
The last column allows the detector to remember the wait.
The other flexible column groups by charge and crossing
count alone.

| Signs after a wait | Fixed terminal | By crossings | Also by wait |
|---|---:|---:|---:|
| Spindle, together | 309.92 | 45.87 | 16.60 |
| Spindle, 1,308 vacancies | 130.94 | 18.36 | 8.71 |
| Spindle, 1,338 doubles | 178.98 | 27.50 | 7.89 |
| Loom, together | −166.98 | −29.10 | −26.91 |
| Loom, vacancies | −53.54 | −12.47 | −14.27 |
| Loom, doubles | −113.44 | −16.63 | −12.65 |

Including the immediate moves leaves these decisions
unchanged. In particular with 54 groups the pooled evidence
on Spindle is above 16.55. The split charges fall short
separately. The Loom result says only that this Spindle
forecast fails to reject stopping on the Loom signs.

A check of the test's power gives each sign its own final
settings. Apply the [triangle construction](../registration/stopped.py)
to the three complex amplitudes left when the hand stops
during a wait. It matches 2,557 of the 2,646 plus probabilities
of the learned Spindle forecast exactly in the calculation.
For the others take the nearest attainable probability.
At size 0.001 **any** test on these conditional signs that
controls that competitor has at most **1.425%** power
against the learned forecast by the [moment bound](README.md#could-a-better-test-on-just-the-arms-decide).
The competitor uses the settings of each measurement.
It need not read its answer.

### How large is one quiet turn?

| Angle in radians | Spindle | Loom |
|---|---|---|
| Immediate triplet | 0.322–0.919 | −0.200–0.426 |
| Immediate doublet | 1.256–1.730 | 0.342–0.880 |
| Quiet triplet | −0.313–1.603 | −1.081–0.491 |
| Terminal triplet after one wait | −0.460–1.259 | −0.786–0.884 |
| Total doublet after one wait | 2.200–3.723 | 0.114–1.539 |
| Quiet doublet with shared terminal calibration | 0.471–2.466 | −0.765–1.196 |

Both terminal triplet ranges intersect their immediate
calibrations. The one-wait triplet bounds still cover zero.
The stopped-hand rejection uses longer waits as well and
a different test. On the displayed branches the Spindle
doublet gives a quiet to immediate ratio of 0.272–1.962
if the terminal calibration transfers. This overlaps the
field ratio and leaves a wide range of discrepancies.

## 2a · What reaches homes 0 and 319

Each settlement gives both homes copies of the active reports.
Count each report once. Pool preparations externally. Use
[the same selection of first returns](README.md#2a--what-the-receivers-compare)
on both sets of starts. Remove shared beginnings, equal-charge
meetings and repeated uses of a free turn. The law transfers
the hand before reading it. Attribute a wait to the address
where it began, tracing backwards from the address that
reports its sign. The selection uses no sign value.

On each report keep a contact only if precisely one of its
ends opens on a selected arm, its own transfer vanishes and
the next opening is available. Drop the last report if
necessary. A travelling hand can cross elsewhere on that
report. Call a report quiet for this hand if its opening
address issues no read. Count a quiet contact once and
match it to the later sign ending this wait. A sign can
cover several such contacts. The matching checks both
the opening address and the delivered charge.

### Compare the electric levels and the neighbouring loops

Use the [meter calibration](../registration/METERS.md#2a--three-readings-of-one-settlement)
and the [orientation of the electric balance](../../unison_loom/BALANCE.md).
At each contact take the lower address as positive. Write
\(o_t\) for the mean of the two openings, \(c_t\) for the
closing and \(B\) for the signed difference with weight
\(2/m\) on a ring of size \(m\). At zero transfer the
predicted fall of the electric level equals the loop force.

\[
 X_t=\tfrac12(o_t+c_{t-1}-o_{t+1}-c_t),\quad
 Y_t=Bz_t,\qquad
 z_t=(2\Im\operatorname{tr}_3-3\Im\operatorname{tr}_2)/5 .
\]

Condition on the transactions, opening differences and
preparations. Under the Gaussian calibration the errors
in \(X\) and \(Y\) are independent. Compute their covariances
on the selected rows. \(V_X\) has diagonal 3 and entries
\(-1.5\) for adjacent reports on the same contact. \(V_Y\)
has blocks \(3(13/25)BB^\top\) within each report. All
other entries vanish. Keep different histories separate.

The [direct test](direct.py) asks whether, within a group,
\(\mathbb E X=b\,\mathbb E Y+\delta_e\) with any constant
offset on contact \(e\). Hold that offset fixed across
starts. No forecast of the loop waveform enters. Subtract
the mean on each contact with the projection \(P\). Form

\[
 R=X-bY,\qquad W=P(Y+bV_Y V_X^{-1}X).
\]

Their cross covariance vanishes since
\(V_X V_X^{-1} V_Y=V_Y\). Joint normality gives independence.
At the true \(b\), conditional on \(W\), the score \(W^\top R\)
has mean zero and variance \(W^\top(V_X+b^2 V_Y)W\). A zero
variance and zero score leave the candidate possible.
Test both tails at joint risk 0.001 for the six groups.

Put \(v=b/(1+b)\) and multiply **both** vectors by \(1-v\).
The squared score minus the squared normal cutoff times
the variance is a quartic \(F\). On each of 65,536 equal
cells the linear interpolation error is at most
\(\sum_k k(k-1)|F_k|/(8\cdot65536^2)\), using the coefficients
in ascending powers. Reject only if both endpoints exceed
this bound plus \(10^{-10}\sum_k |F_k|\). Keep all remaining
cells, including disconnected sets and unbounded rates.

### Two checks with independent guides

The [guided comparisons](gain.py) use the same contacts.
For one guide, forecast the force using the transactions
and opening differences. Check the replay against its
electric update. For a second, take \(o_t-o_{t+1}\) as
guide and use only \(c_{t-1}-c_t\) as electric reading.
Its covariance doubles. In both cases the errors of the
tested readings remain independent of the guide.

Within each group and contact centre the guide across all
starts and divide by the square root of one plus the sum of
its centred squares. Project the two readings on these weights,
giving \(x_i(e),y_i(e)\) for group \(i\). For a single rate
sum over contacts and invert the two-sided normal test of
\(\sum_e (x_i(e)-b y_i(e))\) by solving the quadratic. Allow
risk 0.0005 across twelve tests.

Now allow the gain \(\lambda_e\) to vary by contact with
\(\mathbb E x_i(e)=\lambda_e b_i\mathbb E y_i(e)\). Compare
groups \(i,j\) at \(v=b_i/(b_i+b_j)\) for nonnegative rates
with positive sum. Set \(U=x_i^\top y_j,\ V=x_j^\top y_i\).
The mean of \((1-v)U-vV\) vanishes by independence of the
two meters and [cancellation on each contact](Rates.lean).
No division by a noisy contact reading is needed.

Keep cross covariances \(D_{ij}\) of the projected electric
readings and \(C_{ij}\) of the projected loop readings. The
first is diagonal. Form both from the shared levels and
corners. The squared gradient of \(U\) in standard Gaussian
coordinates is \(y_j^\top D_{ii} y_j+x_i^\top C_{jj} x_i\).
Its inner product with the gradient of \(V\) is
\(y_j^\top D_{ij} y_i+x_j^\top C_{ij} x_i\). Interchange
the indices for the squared gradient of \(V\).

The Hessian of \(U\) has only the two transposed mixed blocks.
Its norm squared is the largest eigenvalue of
\(D_{ii}^{1/2} C_{jj} D_{ii}^{1/2}\), bounded by the maximum
absolute row sum. Combine the two norm bounds with weights
\(1-v,v\). Use the [Gaussian transport bound](../REUNION.md#a-finite-bound-with-shared-contacts)
for either sign with prices \(2^1,\ldots,2^{10}\) and
\(t=\log(2\cdot2\cdot3\cdot10/0.0005)\). This spends 0.0005
across the two guides and three pairs. For each sign and
price the rejection margin is concave in \(v\). Drop a
cell only when that same margin exceeds \(10^{-7}\) at both
ends. [Lean](Rates.lean) checks the finite interpolation
step for rational inputs. The error laws, floating-point
margins and replay checks are separate.

## 2b · Can the detector save the turn for the end?

Use only the fresh deliveries here. The [stopped hand](waiting.py)
keeps every ordinary pulse and exchange. It skips both free
rotations on quiet reports. Check this replay by a second
calculation that sets the turn to zero at those addresses.
The numerator for both laws is the Spindle forecast learned
on the [earlier unit loads](../registration/BLIND.md#2a--a-clock-built-from-the-readings).

Compare three alternatives. First take the fixed terminal
calibration of the tested law. Next allow a distribution of
the two terminal angles for each charge and number of
crossings. Finally allow a separate distribution for each
wait length as well. Use independent draws conditional on
these settings. The last two tests bound the mean likelihood
ratio for **every** distribution in their groups using the
[continuous angular bound](../registration/LOCAL_TURN.md#how-to-cover-all-detector-angles).
Use 192 directions with the curvature allowance, subtract
\(10^{-6}(1+\sum_i |w_i|)\) from the log evidence with
\(w_i=(p_i-q_i)/(q_i(1-q_i))\) as in that test. For a fixed
competitor increase each outcome probability by \(10^{-7}\)
up to one. Use the independent conditional sign model.
The common cutoff is \(\log(36/0.001)=10.4913\) rounded up
for display. Count both laws, both samples, three charge
selections and all three alternatives.

### Separate turns on one quiet report

On immediate moves calibrate the triplet and doublet angles
from the signs. On waits with exactly one quiet report and
a retained contact, use three independent angles. Write
\(r,s\) for the quiet and terminal triplet phase factors
and \(h\) for the total doublet phase factor. The amplitude is

\[
 a+b s+d r+e r s+c h .
\]

The ordinary polynomial in a common triplet phase gives
\((a,b+d,e)\). Stopping during the wait gives \((a+d,b+e)\).
Together they recover all five terms including the unchanged
doublet coefficient. [Check distinct angles](test_waiting.py)
against direct propagation. Since doublet rotations commute
with the intervening operations, the data identify only
their product. Subtracting the immediate doublet turn assumes
that terminal calibration carries over to the waiting sample.

Use the [quadratic lower bound](../registration/crossing.py)
on the log likelihood ratio with a reference frozen at each
law's earlier calibration. Cover the two circles by 2,048
cells each and the three circles by up to 128 each. Keep
the enclosing coordinate ranges of every surviving box.
Use a cutoff of \(\log(4/0.001)\) across the two calibrations
and two waiting samples. Ratios refer to representatives
on the indicated branches. No sign resolves full turns.

Check both continuous probability formulas against direct
propagation in the opposite contact convention. For the
stopped hand take terminal angles \((t,3t)\) at seven
equally spaced points. For one quiet report take quiet,
terminal and total angles \((3t,t,9t)\) at nineteen points,
as in the [earlier check](../registration/LOCAL_TURN.md#independent-check-of-the-full-angle-family).
Distinct frequency differences stay distinct on each
circle. The sum of absolute Fourier coefficients of each
difference bounds it everywhere in the original angles.
The largest such bound in the Linux replay is below
7.19 × 10⁻⁸. This checks two numerical implementations of
the declared instruments. It cannot certify the physical
calibration of either one.

## Which elapsed times are still possible?

The two meters use different errors and the detector receives
a separate sign. They all respond to the same sequence of
settings. A shared duration on two arms requires stable
calibrations across those arms. Let one duration multiply
a force gain and two angular rates. Replace that duration
by any positive multiple and divide all three gains by
the same factor. Every predicted reading survives.
[Lean](Rates.lean) checks the identity. If the gains can change
with the arm, even the **ratio** of durations can change.

To test a physical clock, compare repeated signals emitted
and received over these same intervals with the detector
responses calibrated independently of the waits. Match
signals before differencing either receiver's clock. Such
a comparison could constrain a change of frequency with
distance. A longer list of reports gives no such constraint.
No absolute time unit, rest energy or particle name follows
from the present comparison.

## Replay

The initial design is at `bc81e3625`, the fresh test at
`fe23fb31b` and the angle comparison at `64f5bf80a`.
The original [288 L2 starts](../registration/LOCAL_TURN.md#replay)
use seeds 642093 to 929093 by thousands. The fresh 288 use
930093 to 1217093 by thousands. On each start check both
settled copies. Require identical preparations and field
files between laws. Analyse through active report 48 or
settlement. The two sets have separate risk allowances.
The original set informed the fresh design. These bounds
cover the stated comparisons under their meter and sign
models, with no adjustment for a wider research search.

Use the [standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at the pinned revision in both result files. Generate in
a new directory with the [same environment](../registration/BLIND.md#reproduce).
The manifests bind the file digests and receipts. The saved
results use Linux. A different numerical library can change
the directions chosen in the iterative likelihood bound.
Windows and Linux gave the same decisions. The flexible
log evidence changed by less than 0.002 in these replays.
Use the unrounded scores for every decision.

~~~sh
p=model.candidate_laws.unison_spindle.reunion_clocks
python -B -m "$p.study" temp/held --jobs 3
python -B -m "$p.fresh" temp/again "$STANDALONE"
python -B -m "$p.study" temp/again --repeat --jobs 3
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/reunion_clocks
~~~
