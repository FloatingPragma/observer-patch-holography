# What does the last hand tell its owner?

**The clocks resolve a large imposed slowdown. There is no
detected electrical redshift.** On three settled L3 spheres
3,796 owners can predict their own final signs without recovering
any transported hand or propagating the field through a long
history. With arbitrary central phases independent of the
specified settings, the test rejects the largest of three proposed
slowdowns. The two smaller changes remain unresolved on that test.
Thread is a candidate. The final repair law is open.

[Follow-up plan](PLAN.md) · [Owner signs](owners.json) ·
[Forecasts](view/hashes.json) · [Measurements](results.json) ·
[Second calculation](audit.py) · [Controls](test_clock.py)

## 1 · Last preparation and custody

The [Compass manifest](../compass/view/manifest.json), SHA-256
`f5c13bd46eb49de4e24a8148ef5fea0c769d9d3b5db913cddaeaff6cc30b7864`,
identifies the original full Thread runs and the Collider kernel.
Use every L3 start. For every receiver [verify](delivery.py) the
active commitments, individually flood the actual journal packets,
check all delivered objects, then verify that receiver's private
terminal sign against its own active root, actual arrivals and
local root. Identical active packets, sorted by origin, can be
decoded once. **Only the owner reads its seal sign.** All 3,840
receivers get the active data. The joint statistics below compare
separate owners' files outside the simulation.

Select homes whose final load is one. If any contact ever changed
that home's load, consider the last write containing a change.
By finality the write ended at one. By [Thread's rule](../law.py)
this write fired the hand and reset it. Hence after this reset
there is no load change, even within a write. A swap would require
a change. Without any change since opening the initial hand is
already the same preparation. We check every contact in the
selected suffixes. For the 44 homes ending at other loads this
argument is unavailable. Their signs receive no weight.

Let $r$ be that last read or zero, $T$ the last active write and
$S_h$ the owner's seal. On writes $r+1$ through $T$ apply the
registered [free turn](../../unison_spindle/law.py), then the three
[port turns](../../unison_loom/law.py) in the owner's actual order.
The lower end uses $(\mathrm{lo}-\mathrm{hi})/\sqrt{12}$ and the
upper end the opposite angle. Append $S_h-T$ bare free turns, seal
included. The Born probability of the registered even or odd
analyser is then a function of the records and instrument alone.
No intermediate binary measurement is inserted. The supplied clock
unit is $\pi/(6\log3)$ per write. There is one sign per owner.

| L3 start | Active writes | Owners | Last reset of 0 | Seal of 0 | Predicted plus at 0 | Sign at 0 | All plus counts, observed / predicted |
|---|---:|---:|---:|---:|---:|---|---:|
| 1573001 | 622 | 1,276 | 296 | 670 | 0.279 | − | 254 / 267.7 |
| 1573002 | 75 | 1,240 | 70 | 123 | 0.079 | + | 309 / 286.3 |
| 1573003 | 1,400 | 1,280 | 327 | 1,448 | 0.132 | − | 262 / 262.3 |

For example, home 0 on the third history uses 1,073 triples and
48 delivery turns. It predicts 0.077 for plus under the local
slowdown at $\beta=0.001$. Its one minus cannot separate that
prediction from 0.132. Across the separate files the prediction
is $816.35\pm22.72$ plus signs (conditional standard deviation).
There are 825. With fixed calibration the padded log likelihood
ratio favouring ordinary delivery over a hand frozen only during
delivery is 979.67.

## 2a · A clock test using the measured dipole calibration

At close $t=22,\ldots,T-1$ use the [transfer prediction and opening
meters](../compass/LATE.md) for the same three modes. Their
least-squares opening gains with calibrated zero and independent
variance three are $0.971\pm0.021$, $1.015\pm0.083$ and
$1.004\pm0.008$ (one standard error). Hold the gain at one in
the clock comparison. With $G$ the orthonormal gradient columns,
$u=Gx$ the predicted field and $n=1280$, set
$$
 E_h(t)=\frac n{24}\sum_{e\ni h}u_e(t)^2,\qquad
 \bar E(t)=\frac1n\sum_h E_h(t)=\frac{\|x(t)\|^2}{12}.
$$
Summing over both ends proves the equality. The equal split,
dipole truncation, zero and unit gain are calibrations. The
opening meters check the template collectively. They do not
determine each local cost exactly. A gain $g$ rescales the
proposed costs by $g^2$.

Change the next active free turn at write $t+1$ to rate
$1/(1+\beta E)$ using either $E_h$ or $\bar E$. Use unit rate
at other times. This is a conditional comparison on the observed
settings. Both costs are even in the electrical amplitude. Aligning
write labels for the dipole calculation supplies no synchronization
of proper time. An owner can compute the template at seal after
receiving every origin. The rule itself is unchanged.

### Two different calibrations of the detector

| $\beta$ | Fixed local | Fixed mean | Free phase local | Free phase mean |
|---:|---:|---:|---:|---:|
| 0.00001 | −0.11 | −0.28 | — | — |
| 0.0001 | 4.78 | 3.08 | — | — |
| 0.001 | 141.91 | 236.65 | −0.45 | −0.19 |
| 0.01 | 327.67 | 313.10 | 3.45 | 4.75 |
| 0.1 | 599.88 | 637.43 | 41.47 | 50.55 |

The fixed columns are log likelihood ratios favouring unit rate
with $10^{-7}$ adverse padding on probabilities. Use all 3,796
signs, both frequencies changed together, all gates fixed.
The [full grid](results.json) includes negative coefficients.
These point comparisons give no interval between grid points.

For the last two columns allow an arbitrary extra relative phase
per owner, including phases even in charge. Scalar changes on the
doublet commute through all pulses. Each resulting relative
phase can be included in this nuisance, leaving the triplet turn
to distinguish the rates. The forecast tables use both scaled
frequencies to check consistency with the fixed columns. Rotating
the doublet phase by any amount independent of the assignment
only rotates the two nuisance coordinates of the same disk. This
is exactly equivalent to keeping its rate nominal for this test.

Use the [conditional phase bound](../compass/ORBIT.md) on 600,
484 and 610 mutually nonadjacent owners within the three starts.
Each has at least 16 eligible contacts. The earliest 16 late
magnitudes after its reset have distinct edge-write addresses.
After the first write only the signs of these contrasts enter
the repair and field choices. Under the independent Gaussian
instrument the magnitudes are exchangeable conditional on the
remaining physical settings and paths. Do not condition on
sign outcomes, hashes or the random seed. Condition on cyclic
orders up to rotation. Each chosen owner now has one uniform
index out of 16, independent across this panel. The joint
extra phases must be independent of the whole index vector.
Detector draws are conditionally independent given settings and
phases. The [weights](score.py) use the entire table before
looking up the realized index and outcome. There are 1,694
observations in this subset. Alternative settings contribute
no observations.

The last two columns are log products. Each product has mean at
most one under its stated rival, including the numerical allowance
of the [original test](../compass/Orbit.lean). Of six comparisons
only the last pair crosses $\log600=6.397$ at combined conditional
error at most 0.01. The fixed columns reuse owners and are
descriptive. A phase that can depend on the realized settings
breaks the bound in a [control](test_clock.py). An unrestricted
unknown noncentral turn at each clock step could absorb any rate
change by composition with its inverse. That ambiguity is outside
this test.

### Sensitivity near unit rate

At $\beta=0$ differentiate the gate products, divide each
probability derivative by $\sqrt{p(1-p)}$, and project away
the indicated nuisance derivatives. The inverse length of
the remainder is a local Fisher scale. Its unit direction
dotted with standardized sign residuals gives the score.

| Target | Nuisance directions | Fisher scale | Score |
|---|---|---:|---:|
| Local | None | 0.0000236 | 0.39 |
| Mean | None | 0.0000266 | 0.90 |
| Local | Common late rate and two phases | 0.00118 | 0.37 |
| Mean | Common late rate and two phases | 0.00135 | 0.75 |
| Local | Same three and mean slowdown | 0.00275 | −0.72 |

The two relative phases are linear in accumulated local and
spatial mean costs. The common late rate is a uniform change per
eligible write. This is a tangent calculation at one calibration,
with no confidence coverage or claim about distant phase aliases.
Much of the apparent fixed-gate sensitivity can be reproduced by
electrical phase alone.

## 2b · What remains open

A changing dipole cost is measured. The local rule for converting
it into rate is a hypothesis. Neither exposure is a measured
potential. Even a common clock change could leave ratios of
different instruments unchanged. The [clock premises](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
require calibrated comparisons. A single private binary reading
after many pulses does not resolve two separate compensated
fringes. For gravity one still needs an identified source and
a finite implication to matched clock, signal or free-motion
records. This test supplies no independent area response, depth
or particle motion.

## Reproduction

Use the [Compass setup](../compass/REPLAY.md) to generate
`$work/full`. From the repository root, with the same environment,
run the following. The final two commands use the compact files
alone.

~~~sh
set -e
p=model.candidate_laws.unison_thread.last_clock
d=model/candidate_laws/unison_thread/last_clock
python -m "$p.delivery" "$work/full" "$work/resident"
python -m "$p.forecast" "$work/resident" "$work/forecasts"
python -m "$p.score" "$work/resident" "$work/forecasts" "$work/owners.json"
diff -qr "$work/forecasts" "$d/view"
cmp "$work/owners.json" "$d/owners.json"
cmp "$work/owners.npz" "$d/owners.npz"
python -m "$p.audit" "$work/full"
python -m "$p.score" > "$work/seal-report.json" && cmp "$work/seal-report.json" "$d/results.json"
python -m pytest -q "$d"
~~~

[Independent replay](audit.py) uses displacement potentials,
different eigenspace calculations, direct trigonometric turns and
a Cartesian clock. All 79,716 fixed point probabilities agree
within $3.6\times10^{-11}$. All shifts and three extra phases on
three selected owners per start agree within $2.2\times10^{-11}$.
The compact score recomputes the [private seals](owners.npz)
from active roots, arrival lengths and signs. It cannot certify
the original repair without the full files. Byte comparisons are
for the original environment.
