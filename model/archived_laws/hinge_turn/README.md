# Hinge Turn

**Archived on 24 December 2026.** No excitation that moves after release was shown on this law. See [the archive](../README.md#hinge).

[Scorecard](SCORECARD.md) · [Predictions](PLAN.md) · [Rule](kernel.py) · [Why the turn needs memory](SYMBOL.md) · [Reader](dispersion.py) · [Tests](test_turn.py)

**On a prepared regular patch, two groups of homes predict 52 later readings of two other groups.** A signal through zero frequency coexists with four smooth nonzero frequency minima at the same carrier. None of those minima has the curvature predicted by the measured low-frequency speed under a common dispersion law. The final law remains open.

Hinge Turn is a packet experiment. It keeps the [Hinge signs and repair](../hinge/README.md) and uses the orientation of a triangle in its memory. It supplies no signed quantum check, probability rule or third spatial direction. Unison Spindle and Loom remain the reference and control.

## 1 · What is changed?

The [Hinge Return comparison](../hinge_return/BANDS.md) excludes a smooth rest branch through the tested zero in a class of uniform linear rules where every permutation of lanes is a symmetry. A [fixed cyclic rotation](SYMBOL.md) loses the dispersing zero itself unless it is the old reflection. Keep the steady reflection and let changing signals distinguish the cyclic order. This takes at least two real memory coordinates in the class specified in the calculation.

Use Hinge's supplied rooted tree, corner votes and initial signs. Each home has $r$ incident reversals, at most two, and launches the equal triple $3+r$. The retained triple $w$ starts at zero and sums to zero. At each send let $x$ be the incoming triple, $\bar x$ its mean, and $C$ the permutation taking entry $i+1$ to $i$ in cyclic order. Form

$$
d=(I-C^r)(x-w)/2,\qquad
w'=w+d,\qquad y=2\bar x-x+d.
$$

Send $y$ with each side's sign. Each further send uses one new receipt on every ordered lane. Put $v=x-\bar x$. Before the final reflection, $v+w$ is unchanged and $v-w$ turns by $C^r$. Thus the local operation preserves the sum of squares and is invertible. A steady memory requires $d=0$ and gives the Hinge reflection. With no reversals the retained difference stays zero. Integer execution multiplies the output and memory by six each time. This factor clears denominators. Each home can undo it by its own receipt count. The comparison of phase rates assumes that normalization.

The [Hinge release guards](../hinge/LOCAL_PROTOCOL.md) still apply. The experiment settles before sending. With an earlier local release the same ordered packets follow by induction on the send number. The first count and signs are final once all incident corners commit. At the next send the three input words and the preceding local memory are fixed, regardless of which available lane delivered first. The operation changes no guard or queue length. This argument assumes reliable ordered delivery, fair service and the same tree. No duration per delivery follows.

## 2a · Can a neighbour detect the difference?

On Level 0, root 0 and seed 14130238, all twenty homes use their own incoming histories and the first replies reported by their neighbours. The first reply has magnitude $6(3+r)$ and its sign identifies the outgoing sign. The [local reader](local.json) predicts all 280 later reply triples. The same test with the turn removed predicts 154. Reversing the sense of the turn predicts 154. Clearing the memory before each operation predicts 163. These are alternative forecasts on the observed inputs. The test also checks the local balance of squares at each step. This is a shared reading on an oriented mesh. Agreement under refinement is open.

## 2a and 2b · Predict other observers on one sphere

Use Level 6 with 81,920 homes. The [controller](disks.py) takes the first signs of a pilot and prepares five disjoint regular disks of radius 62. The tree has one incident side per home there. Reversing those tree sides before repair makes repair reverse them back, giving $r=1$ throughout the first four disks. The last disk has $r=0$. Negating the frames at the specified periodic subset keeps every vote unchanged. It creates a spatially varying launch in the aligned frame. The first replies verify the reversal counts against the preparation independently of the spectral analysis.

| Spatial symbol $s$ | Centre on [14130239](disk_14130239.json) | Centre on [14130240](disk_14130240.json) | Initial readings used | Later readings predicted per release |
|---:|---:|---:|---:|---:|
| $-2$ | 3328 | 15360 | 40 | 6 of 6 |
| $0$ | 7424 | 11520 | 40 | 6 of 6 |
| $-3$ | 11520 | 7424 | 20 | 26 of 26 |
| $6$ | 15360 | 3328 | 20 | 26 of 26 |
| $-3$, no reversal | 32000 | 32000 | 20 | 0 of 26 using the turned prediction |

The detector supplies a regular chart, a choice of spatial weight and grouping by local arrival number. Each group uses its own incoming signs to orient frames within sixteen contacts. On doubled coordinates $(i,j)$ it takes one representative of each pair modulo six, multiplies the local sum by the frame sign and $2(-1)^{i+j}\cos(k_1i+k_2j)$, and adds. For the first four rows the wave vectors are $(\pi,0),(2\pi/3,0),(2\pi/3,-2\pi/3),(0,0)$. The spatially constant launch cancels. The negative frame at every twelfth site of both coordinates on the first half gives a nonzero contrast. The coefficients are integers. The periodic extension is used only in the proof. Sixteen contacts plus 46 arrivals fit in the prepared region.

**What is supplied and what is solved.** The [regular transfer](SYMBOL.md) predicts an order-twenty recurrence affine in $s$. The reader gets the measured sums and the four detector settings. Without inputting the polynomial coefficients, it solves for them by row reduction on the first two histories. Both twenty-column systems have full rank. For each of the other two settings use the corresponding linear combination of the two monic polynomials. Predict the rest of each record recursively from its first twenty entries, without further input. Swapping the two predictions gives zero correct in both books. The second release swaps detector locations and changes the exterior. These are checks on repeated prepared interiors.

At $s=-3$ the measured Hankel matrix has rank nineteen. The transfer has a double root at one and nine distinct conjugate pairs. Orthogonal evolution forbids a growing solution at the double root. Nineteen is therefore the maximum dimension of these scalar histories, and the rank shows that every pair is visible. The slope inferred from the two measured recurrences has square $4/81$ in the [specified spatial units](SYMBOL.md). Four isolated minima have positive curvature. Two squared-frequency coefficients lie above that slope squared and two below. The discrepancy survives any common linear conversion of the units. It also [survives errors in both training histories](SYMBOL.md#could-a-different-transfer-within-the-measurement-errors-remove-the-discrepancy) within the stated class of recurrences.

This identifies waves on a prepared surface. The finite readings do not establish the continuation on larger regions, stability of an object after release, proper time or mass. The count of retained directions and the phase calculations do not supply A1's complete response, A2 across refinements or A3's entropy minimum. The signs, source preparation, tree and readout choices are supplied. There is no measured stress or common physical metric here.

## Resolution of the predicted readings

Consider absolute perturbations of at most $\epsilon=10^{-12}$ on each weighted sum **after** division by $6^t$. Assume correct frame signs, settings, gain and ordering. The [rational check](precision.py) uses the infinity norm. On each training history the inverse of the twenty-column matrix has row sums of absolute values below 720. The monic recurrence has sum of absolute coefficients below 40. The matrix perturbation is at most $20\epsilon$. Thus the training systems remain invertible and each fitted coefficient changes by less than

$$
720\cdot40\epsilon/(1-720\cdot20\epsilon)<\delta=3\cdot10^{-8}.
$$

The rank-nineteen minor on the carrier also stays invertible, with inverse norm below 105. The exact upper bound of nineteen uses the model. A generic small perturbation need not preserve an exact rank defect.

Interpolation at the reserved settings multiplies coefficient errors by at most seven. On the two longer predictions, the nominal coefficients sum in absolute value to less than 41. The causal inverse of the monic recurrence through 26 entries has sum of absolute values below 42. For a nominal continuation bounded by $M$, let $e$ bound the change in the extrapolated entries. The initial errors drive the recurrence by at most $41\epsilon$ and the coefficient changes by $20\cdot7\delta(M+e)$. Applying the finite inverse and solving gives the following bound including the error of the comparison reading

$$
\epsilon+\frac{42(41\epsilon+140\delta M)}{1-42\cdot140\delta}.
$$

The two correct continuations have $M<37$ and this bound is below 0.01. The two exchanged forecasts and the forecast on the control have $M<400$ and the bound is below 0.1. Every wrong comparison differs by more than 0.8 before perturbation. These are sufficient tolerances on detector sums. They do not address unknown placements, clock drift or quantization by a different law.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge_turn.kernel
python -B -m model.candidate_laws.hinge_turn.disks 14130239
python -B -m model.candidate_laws.hinge_turn.disks 14130240
python -B -m model.candidate_laws.hinge_turn.dispersion
python -B -m pytest -q model/archived_laws/hinge_turn
~~~

The pilot and the measured release have separate SHA-256 digests of the concatenated compact JSON arrays, one per local ordinal, flattened in home and lane order with the raw integer gain. The execution settles one corner and updates one home at a time. An independent array implementation settles the same opening on the same tree and checks every arrival by reconstructing the two parts from their sum and turned difference. The disk receipts also store the five weighted histories in table order. These local runs check exact integers.
