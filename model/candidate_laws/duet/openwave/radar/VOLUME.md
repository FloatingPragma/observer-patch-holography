# Predict all twenty clocks from motion

**Movement probabilities alone predict each observer's next ready
probability on another kind of question.** This works with twenty
numbers, one determinant per home, and the [map inferred from
visits](FORCED.md). The result measures a rate per question. It is
insensitive to the angular scale and does not identify a physical
volume or the duration of a question.

[Reader](volume.py) · [Results](volume.json) · [Uniqueness proof](Volume.lean)
· [What the first rates miss](PHASE.md)

## 2a · The two readings

At each of the twenty homes $i$, compare the next question with that
of a neighbour $j$. Use replicas in which this is the first question
at both ends after their preparation, directed from $i$ to $j$.
On a reserve question, record whether a payment moved. Include every
failure. In a separate trial on a load question, count the ready
answer at $i$ whether or not $j$ agrees. Withhold this second detector
until after the prediction. Questions elsewhere have no assigned
duration. Each end identifies its own first question and the matching
identifier.

Each directed reserve setting has weight 2 out of the 250 slots
touching either end. This follows by enumerating the [offer
lottery](../face_signal/rates.py). One can use separate repetitions
for each setting and average the three directions equally. The
numbers below are conditional probabilities, obtained by enumerating
all four pairs of replies on each trial.

### Five funded preparations

Use the [same writers and two paths](../energy_clock/PREPARE.md)
with **seven** halves at every home initially. All hands start on
level 4. The strict contact at A or B has the same load and selected
replies as before. Ask a quiet load question with both ready on the
opposite edge. Every site is now single. Leave the released halves
at their writer or transport both to the opposite edge.

On each path edge ask two outward reserve questions in succession.
To move, take two ready answers on the first and two waits on the
second. To stay, take one ready and one wait, then interchange the
answers. This gives each participant one tick on that edge in both
arms. The ten participants each record two ticks in all. The four
endpoints have three questions each and the six intermediates four
each. Others have none. The local marks match counts, not earlier
outcomes. Every donor remains above the floor at the end.

Call these preparations AA, AB, BA and BB by writer and final location.
Repeat AA with one more half at **every** home. These are positive
native branches. The probability of any one exact specified word
including all offers and answers is below $3\,10^{-67}$. No sampled
frequency of these preparations is claimed.

## Why it works

Let $v_{ij}$ be the difference of the two calibrated unit bearings.
Use zero displacement on a failed payment. The Hessian of
$1-E\cos(k\cdot v)$ at zero is the uncentred second moment $D_i$.
Let $B_i$ be the same sum with unit success probabilities. For the
three-column matrix $C_i$ of steps and the three observed payment
probabilities $q_{ij}$,

$$
D_i=C_i\,\mathrm{diag}(q_{ij})\,C_i^T/3,\qquad
B_i=C_iC_i^T/3,\qquad
R_i=\det D_i/\det B_i=\prod_{j\sim i} q_{ij}.
$$

All twenty step matrices are nonsingular in the [pulse
chart](VISITS.md). The last equality shows why any common nonsingular
change in the step vectors in trial and calibration cancels. The
probabilities themselves suffice without vectors.

Each trial starts with funded donors and independent endpoint
answers. Thus $q_{ij}=p_i p_j$, where $p_i$ is also the one-end rate
on the withheld load detector. For adjacency $A$,

$$
\log R=(3I+A)\log p .
$$

The rates are unique. If two solutions differ by $x$ in logs,
the sum of $(x_i+x_j)^2$ over unordered contacts vanishes. Thus
$x$ alternates sign along every path. A pentagon forces zero at
its start and connectivity carries zero everywhere. The
[Lean proof](Volume.lean) starts at the products. It also checks
the direct pentagon formula $p_a^2=q_{ab}q_{cd}q_{ea}/(q_{bc}q_{de})$.
The determinant identity and experimental hypotheses are separate.

The inverse row at contact distances 0 to 5 has entries
$(27,-11,3,-1,1,-1)/48$. The program checks the integer matrix
product. Its absolute row sum is $11/6$. Hence log determinant errors
bounded by $\epsilon$ give log rate errors at most $11\epsilon/6$.
This is a deterministic sensitivity bound. There is no measurement
noise model in the branch calculation.

## 2b · Test a volume interpretation

On all five cuts the predictions agree with all 100 withheld local
probabilities to within $2\,10^{-12}$. If the curvature of the
directional response is divided by the square of the ready rate,
the reciprocal ellipsoid volume relative to the unit calibration is

$$
V_i=p_i^3/\sqrt{R_i},\qquad 2\log V=(3I-A)\log p .
$$

| Home in AA | Predicted ready rate | Relative volume | Chance to move |
| --- | ---: | ---: | ---: |
| 0, funded endpoint | .917252 | .969233 | .859156 |
| 5, outside neighbour | .946369 | 1.015748 | .886429 |
| 13, far away | .946369 | 1 | .895614 |

At 5 versus 13, the clock rates agree, volume increases and motion
decreases. Adding a half everywhere multiplies all clock rates by
$\exp(-1/32)$ and preserves every volume. Moving the written edge
at fixed prices preserves even the individual rates. The [earlier
work comparison](../energy_clock/WEIGH.md) uses a different funding
level. Here the strict replies and local reserve gains identify the
written unit. These detectors do not turn that unit into a change
of clock rate.

**Controls.** Drop failed questions and every inferred rate becomes
one. Also multiply successive probabilities around the eight-edge
loop 0–4–3–2–1–5–15–6–0 in both directions by alternating factors
$\exp(\pm1/64)$. This alternative symmetric table preserves all
determinants and changes 16 directed probabilities by up to .01410.
It fails the check of individual directions against $p_i p_j$.
This is a detector control outside Duet. The factorization is a
testable premise even when the twenty numbers fit.

OW-21 and OW-27 still need independent physical time and range.
The rate forecast uses a single specified question. A [second
payment](PHASE.md) can distinguish preparations with identical
first rates.
