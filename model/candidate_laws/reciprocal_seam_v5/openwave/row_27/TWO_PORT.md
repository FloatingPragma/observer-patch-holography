# Which end saw the return, and how long did it wait?

**2a · OW-27.** After a single launch setting, A waits about ten visits
on the runs it detects and C waits about two and a half on its runs.
Their complete mean is exactly three. Exchanging the two electrical
settings leaves every one of those timing and detection probabilities
unchanged. A different question on fresh launches tells the two sides
apart. Its sign is already decisive at the fourth visit.

**2b · Interpretation.** The experiment measures an electrical
contrast in the [v5 holographic World](../world/README.md).
It demonstrates a way to distinguish paths with identical sharp
arrival records. The [published test](README.md) requires light bending
and gravitational time dilation or delay. Those require an independently
calibrated ray, source and clock on the same reconstruction. The
experiment supplies none of these identifications.

[Plan and sequence of controls](TWO_PORT_PLAN.md) · [Replay](two_port.py) ·
[All counts](two_port.json) · [Checks](test_two_port.py) ·
[Clock lemma](ReturnClock.lean) · [Phase calibration](reciprocal_port.md) ·
[Prediction from a different guide](../action/reverse_step.md)

## The observers and their clock

Start with Level 202 job `20261216-v5-r13952-02`, shot zero, manifest
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [World registration](../../research/holography/common/settled/sky/sky.py)
checks seven receivers' opening comparisons and the five contacts of
fork 204. In path order D B A C H J, add 1600534000 to
782, 777, 730, 731, 728 and 776. The archive supplies the locations and
priorities. Each release is a simulated follow-up with isolation,
fresh stock, oriented fields, exposure and questions supplied. Hold
the exterior fixed within a flight.

Place one label 1 at A and label 5 elsewhere. Orient AB, BD, CH, HJ
outward and AC from A to C. Start every link at +2 except HJ at
$2+d$. For the moved source use BD instead. On **separate** sharp
pair trials both homes record their charges and the field before and
after the turn. For the held setting $d=2$, the field goes from 4
to 0 on 523,005 of 1,048,576 trials. On a stay it remains 4.

A and C take one AC turn alone for launch ($s=+1$), or three for the
sign control ($s=-1$). During flight each full list uses CH and AB
together, then HJ, BD and AC together, following priorities 19, 20,
27, 28 and 31 for CH, HJ, AB, BD and AC respectively. Count one
appointment after **each AC turn** on the two local records. On a
joint miss keep both alternatives coherent. In particular, leave the
AC field unread. Stop on the first tag at A or C. Every launch,
including a timeout after 256 appointments, enters the denominator.
No distant clock or common elapsed second is assumed.

**Signed copies.** At the reserved second or fourth appointment,
after earlier joint misses, read D, B, H and J in place of the sharp
AC check. If all four report background, a return is certain without
learning its side. Use the [balanced sign detector](../../research/holography/common/settled/sky/README.md)
on B,A,C,H. For X, move the alternatives A,C to B,A by two AB
and two AC turns before analysis. For Y use A,C directly. Read the
result by local label reports. Earlier hits and failures score zero.
The extra analysis is outside the flight clock. X, Y and the sharp
answer are separate banks.

## Prediction without fitting returns

Use the [local exchange and electric action](../action/three_rates.md)
and its [phase alternatives](../action/lifts.md). A swap outward
changes the field by −4. Only at the far seat of the changed arm is
there a relative price per layer,
$$
\delta=\big((2+d-4)^2-(2+d)^2\big)/108=-2d/27 .
$$
Write $g=\pi/4$, $r=(1-i)/2$, $t=(1+i)/2$. In order centre, middle,
far, after dropping a scalar common to both arms the two turns are
$$
U_{\rm in}=\begin{pmatrix}r&t\\t&r\end{pmatrix}\oplus e^{-i\delta},
\qquad
U_{\rm out}=1\oplus\exp\left(-i\begin{pmatrix}g&-g\\-g&g+\delta\end{pmatrix}\right).
$$
The far seat keeps its relative phase during the inner turn.
Put $U=U_{\rm out}U_{\rm in}$, $e=(1,0,0)^T$, $Q=I-ee^\dagger$.
An arm returns amplitude $e^\dagger U(QU)^{n-1}e$ at visit $n$.
Call the left and right answers $f,h$. The final AC turn commutes
with the outer pair turns. The launch $(1,is)/\sqrt2$ and final AC
give the returned column up to a common phase,
$$
(a,c)^T=\tfrac12(f-sh,\ i(f+sh))^T .
$$
The sharp probabilities $|a|^2,|c|^2$ are symmetric under $f↔h$.
The X and Y differences per launch are
$-s\,\mathrm{Im}(\bar f h)$ and $(|f|^2-|h|^2)/2$.
Both are odd under exchange of arms. X also changes sign with the
launch, so a side inference from X requires the known preparation.

## Why the mean cannot diagnose a delay here

After a miss the outside block is $M=QUQ$ on the two outside seats
and $b=QUe$. Unitarity gives $bb^\dagger=I-MM^\dagger$ there. The
chance of still waiting after $n+1$ appointments is
$\|M^n b\|^2$. By the row identity this equals
$\|M^n\|_F^2-\|M^{n+1}\|_F^2$. The finite sum, including the first
appointment, is $3-\|M^N\|_F^2$ for a cap of $N+1$.

The outside norm goes to zero. Indeed the inner turn leaks half
the middle probability. For two consecutive turns to leak nothing
would require the middle amplitude to vanish twice. But the outer
turn takes far to middle with magnitude
$g\sin(w)/w$, where $w=\sqrt{g^2+\delta^2/4}$ lies strictly between
zero and $\pi/2$ on the tested settings. Only the zero vector can
meet both conditions. Compactness of the unit sphere gives
$\|M^2\|<1$. Each arm thus returns with certainty and has mean
three. The combined time law is the average of the two arm laws,
also with mean three. This is a finite instance of the
[monitored recurrence identity](https://arxiv.org/abs/1202.3903).
[Lean](ReturnClock.lean) checks the matrix telescope, its limit
given a vanishing tail and the balanced price identity. The argument
for tail decay and the physical detector mapping are given here.

## Results

Each row uses $2^{20}$ launches per question. Times below are
appointments. An empty detector has no conditional mean.

| Excess and launch | A hits | Mean at A | Mean at C | Mean over both | X at visit 4, per launch |
|---|---:|---:|---:|---:|---:|
| Blank + | 0 | — | 2.9993 | 2.9993 | −.00039 |
| HJ +1, + | 26,110 | 12.718 | 2.751 | 2.9989 | −.02941 |
| HJ −1, + | 24,339 | 11.868 | 2.791 | 3.0022 | +.02945 |
| HJ +2, + | 67,362 | 10.083 | 2.515 | 3.0009 | −.05611 |
| BD +2, + | 67,641 | 10.049 | 2.515 | 3.0014 | +.05664 |
| HJ +2, − | 981,192 | 2.511 | 10.100 | 2.9992 | +.05640 |

For HJ +2 and positive launch, the prediction is .064298 at A,
means 10.07736 and 2.51367, and X of −.056659 at four. Moving the
source predicts the opposite sign. The second-visit X of .00253 is
too small for our conservative individual-bank bounds.

**Resolution.** The [checks](test_two_port.py) compare native joint
evolution with the two independent arms. Complex interval arithmetic
bounds the probability beyond 256 below $10^{-20}$ and the missing
first moment below $10^{-18}$ on each setting. No timeout occurred.
For independent draws a Hoeffding union bound puts each checked
frequency within .0036, hence a signed difference within .0072, with
failure probability below $2\,10^{-8}$. The truncated $(n-3)$
times each hit indicator, zero on timeout, has second moment below
11 and range 255. Bernstein gives ±.03 per launch simultaneously for
the 18 centred moments with failure probability below $10^{-12}$.
These are simulation errors, allowing for rounded cumulative bins.
They exclude neither preparation errors nor a different clock model.

**One extra record.** Read the AC field just once after a first miss.
Its sign now says which arm the marker entered. Each subsequent
return enters AC from a known side and splits equally. The prompt
hit remains C with probability one half. For both blank and held
positive launches, A now gets a quarter overall (261,581 and
262,442 hits). The whole time distribution stays unchanged. This
separates coherent selection of the detector from a change of pace.

## Does every probe see it?

[Substitutions](probe_swap.py) · [Counts](probe_swap.json) ·
[Checks](test_probe_swap.py)

Keep the same fork, internal fields, turns and launch. In the
registered free sector of singles and vacancies let $q$ be the marker
charge minus the background charge in thirds. A balanced inner turn
requires $(2-q)^2=4$, so $q=0$ or $4$. The relative change at the
far seat is exactly $-2dq/108$. All **three** allowed ordered pairs
with $q=4$ give the charged result. For all **eight** distinct
equal-charge pairs, every marker position has the same electric
price. The electric action is then a common phase, which cancels
from every marker comparison in this protocol. The field itself is
still readable separately.

At HJ +2 neither a neutral 4 among vacancies nor colour 1 among 2s
ever returned at A in the sample. X at four was −.000195 and
+.000082 respectively. The [second clock experiment](first_arm.md)
uses a different fork and marker preparation. Substitution here
changes the stock and can require different exterior support between
runs. It rules out a universal delay inferred from this particular
electrical contrast. It does not compare two calibrated light rays
in a fixed gravitational field.

## Repeat from RER

```sh
m=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
d=model/candidate_laws/reciprocal_seam_v5/openwave/row_27
.venv/bin/python -B -W error -m "$m.two_port"
.venv/bin/python -B -W error -m "$m.probe_swap"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/ReturnClock.lean")
```
