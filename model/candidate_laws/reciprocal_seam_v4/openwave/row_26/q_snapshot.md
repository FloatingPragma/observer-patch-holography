# Can two outside teams agree on the same four outcomes?

**Yes, on the sharp Q follow-up.** Each team's optimal linear score
uses 29 electric links at the eleventh field write. Both
identify all four outcomes even when the first three writes carry
unknown magnetic pulses. The [best error bound below](#why-these-weights)
is for one linear score on each given set of 36 links. It establishes
no absolute length or duration.

[Complete weights](q_snapshot.json) · [Construction](q_snapshot.py) ·
[Free evolution check](test_q_snapshot.py) · [Wiring](q_exterior.md) ·
[Earlier dates and a fourth disturbed write](q_onset.md) ·
[Noise and mixtures](q_noise.md)

## 2a · What the observers can infer

Use the [four Q closures](q_release.md) with the DE background, Level 202
r3000, seed 2026120202, shot 0, release `20261203-electric-seams-v1`,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Hold charges after the sharp outcome. These are simulated tests on
the [registered contacts](q_exterior.md). The two groups use the
36-link layouts proposed by the carrier-motion team. Their members
have no endpoint in common across groups. Each counts its own
continuing field reports from closure. Match launch IDs and compare
the reports at count eleven. No report at a different count enters
the score.

Before each of the first three writes allow arbitrary signed phase
displacements on the nine listed inputs. These 27 numbers may depend
on the sharp outcome. Subtract electric answers on a known AD release
with the same exterior. Its pulse settings may differ. Use electric
thirds. Each group evaluates the sum of these differences times its
[listed coefficients](q_snapshot.json), then adds +1 in group 0
or −1 in group 1.

| Closure | AD | AC | BD | BC |
|---|---:|---:|---:|---:|
| Original Q letter X | 0 | 1 | −1 | 0 |
| Original BK letter Y | 1 | 0 | 0 | −1 |
| Group 0, F = 3X+Y | 1 | 3 | −3 | −1 |
| Group 1, G = 3X−Y | −1 | 3 | −3 | 1 |

These letters give the [first reports of the clean experiment](q_joint.md)
for that closure. A pulse can change the actual first report. This
procedure recovers the launch distinction through that interference.
It does not undo an earlier measurement.

At absolute errors ≤10⁻⁵ per electric answer on both copies the score
errors are below .001694 and .013919 respectively. A unit error would
be needed to reach the nearest decision boundary. This is a conditional
precision target. Errors on means support separate sharp trials. A
single fluctuating field record requires its own error model.

If the sharp reports are paired on each attempt, FG = 10 X²−1.
Hence p = Pr(AC or BD) follows from one cross moment. On the balanced
family both mean scores vanish for every p. The [conditional noise
test](q_noise.md) explains how even independent errors in the pooled
sample can erase the signal. The pulse cancellation handles the
specified 27 directions exactly.

## Why these weights

Relative to AD the only initial electric differences are +4 on AB for
a lower at B, and −4 on CD for a lower at C. Let u and v be those
indicators. Thus X = v−u and Y = 1−u−v. For each panel form the
36 by 29 matrix D mapping the 27 phase differences and (u,v) to
the 36 exterior electric differences.

For each directed phase use [the strip convention](q_strip.md).
Increments of face potential at the first write are −6/area on
the sending face and +6/area on the other. Thereafter a unit pulse
obeys

    P(t+1) = 2P(t) − P(t−1) − (9A)⁻¹ L P(t),    P(0) = 0,

where L is the face Laplacian with link multiplicity and A the
diagonal chart weights. Read the potential difference across a tap.
An initial electric difference d gives the same exterior signal as
repeated phases d/54 because the original link offset enters each
magnetic update. No tap is an offset link. The [independent replay](test_q_snapshot.py)
uses the two first-order updates directly on all four outcomes with
different pulse sequences.

Seek a linear combination w of the 36 differences, allowing a
constant offset. Perfect insensitivity to every pulse forces its
first 27 response coefficients to be zero. Up to a constant the
remaining answer is aX+bY. Thus

    Dᵀ w = t(a,b) = (0,…,0,−a−b,a−b).

The four values after adding b are ±a, ±b. Normalize their minimum
spacing to two. After a possible reversal, put the larger magnitude
on +X or −Y. Its size must be at least two more than the smaller,
which must be at least one. This leaves four orderings. For a unit
error budget on each link difference the largest error is Σ|wᵢ|.

| Coefficients (a,b) | Best gain on group 0 | Best gain on group 1 |
|---|---:|---:|
| (3,−1) | 144.020 | **695.914** |
| (3,1) | **84.667** | 1487.874 |
| (1,−3) | 229.403 | 1719.299 |
| (−1,−3) | 189.912 | 1054.939 |

Each gain is rounded to three decimals. A numerical search nominated
29 rows I per ordering. The check solves Dᵀ_I w_I = t in rational
arithmetic and sets all other entries to zero. Solve D_I z = sign(w_I).
Every omitted row has |(Dz)ᵢ| strictly below one. Hence for any
feasible w′ the bound Σ|w′ᵢ| ≥ t·z holds, with equality for the
displayed choice. It also applies with a new t in the same ordering.
The [exact check](q_snapshot.py) verifies positive slopes of t·z
both when increasing the larger magnitude alone and when increasing
both magnitudes together. These two changes span every allowed move
from the tabulated corner. This proves optimality over the four
orderings. Strict inequalities off I, invertibility on I and nonzero
weights there give uniqueness up to sign and offset. A different
error criterion, more than one score or another set of links can
give a different optimum.

## 2b · What can be shared?

The two panels can submit independent sharp labels and check agreement
before revealing the source. Agreement supports a comparison of the
[conditional area predictions](q_scale.md) on the same outcome. The
inversion alone supplies no proper distance. An invertible change of
the two reconstructed coordinates with inverse change of response
matrix leaves all exterior predictions fixed. Even fixing electric
units leaves the [physical length comparison](q_separation.md) open.

From RER run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_snapshot`.
