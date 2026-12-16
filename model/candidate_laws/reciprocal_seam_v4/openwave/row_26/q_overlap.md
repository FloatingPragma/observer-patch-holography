# Two receivers gain opposite amounts of conditional information

**2a · On one release, the same two face responses accompany opposite
entropy slopes.** A signed link comparison predicts both. The two
observers together already know at write two everything that either
will learn at write three.

[Exact codebooks](q_overlap.json) · [Replay](q_overlap.py) ·
[Independent checks](test_q_overlap.py) · [Launch at Q](q_release.md)

Use the same simulated r3000 follow-up, Level 202 release
`20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
After BC then AB and CD, close the four stocks sharply. Keep every
outcome. The real launch cos θ AD + sin θ BC gives probabilities
(1−p,p,p,1−p)/2 on AD, AC, BD, BC, with p=(1+sin 2θ)/2. Changing
the relative phase to i holds p at ½. The table follows by propagating
each terminal electric record with zero initial magnetic flux.
Observers count continuing field writes after the closure. No neutral
clock operation is included during these writes.

| Directed link, prefix 159717 | First informative write | AD | AC | BD | BC |
|---|---:|---:|---:|---:|---:|
| Q, 7412→7456 | 1 | 0 | 18 | −18 | 0 |
| S, 7766→7767 | 2 | −20 | −18 | −22 | −20 |
| R, 7741→7743 | 2 | −15 | −17 | −17 | −19 |

Entries are 81 times the electric reading. S and R each start at zero
and first read −1/9. Subtract the centre of each three-letter alphabet
and divide by its spacing. Q and S give the same letter x, R gives y.
Exactly one of x,y vanishes. These two letters predict the next answers
on the same branch, without any further question to the launch team.

    81 Q₂   =     1 +  37x +     y
    4374 S₃ = −1319 + 402x +  18y
    2916 R₃ =  −511 +  16x + 248y

Each next answer resolves all four words. With fixed codebooks,
absolute error below 1/243 per electric reading suffices to decode
these six reports. The two extra rings of incident faces needed for
the last comparison are present on the registered chart.

## A shared rule and its limit

Let U be the first informative answer and V the next one on the same
link. Only the middle letter has two extensions, equally probable.
For spacing δ in electric units this gives, in nats,

    H(V|U) = ln 2 · [1 − Var(U)/δ²].

The conditional entropies at Q and S equal (1−p) ln 2, at R they
equal p ln 2. A stable affine calibration cancels if the spacing
is calibrated with the readings. The raw variance slope at Q is
81 times S's. Starting Q one record later also defeats an extension
of this rule to arbitrary stops. Q₂ already decides Q₃, while the
variance of Q₂ has slope 1368/6561 in p. Only the stated balanced
two-extension alphabet gives the identity. The conditional entropies
describe separate readers. Once S and R compare their letters the
joint conditional entropy of their later readings is zero.

## Which label can both observers recover?

At an interior preparation the joint support of S₂ and R₂ after
centring and scaling is exactly (+1,0), (−1,0), (0,+1), (0,−1).
Any deterministic answer common to both observers must agree on
the first two words since R sees zero there, and on the last two
since S sees zero there. Hence α=|x|=1−|y| is the complete shared
label up to relabelling. The summed trit x+y gives the other sign.
Only the active observer knows that sign without a comparison.

At θ=π/4, α=1 with certainty. S reads a fair sign and R reads zero.
At θ=−π/4 their roles reverse. This tests the local multiplicities
(2,1) and (1,2) directly. Q₁ can replace S₂ word for word. Pairing
Q₁ with S₂ instead copies the entire trit, so the shared label changes
with the chosen pair.

The [finite code identity](sector_area.md) needs a fixed auxiliary
pair per sector. Even a hypothetical pure embedding in just the two
visible trit registers with this support would have Schmidt rank one
in each α sector, since one side has only one allowed letter. The
fair digit therefore cannot supply a shared entangled edge of entropy
ln 2 there. The actual sharp handoff measures a classical record.
Copying a sign cannot verify coherence or complementary quantum
recovery. Extra registers or a different split need separate tests.

## Can Q see coherence before the closure?

Yes. On fresh copies count **four** continuing material writes by repeating
the period BC then (AB, CD) twice. Compare an unobserved release to a
sharp stock and flux mark at write two with the outcome ignored. Close
at four in both cases, then read Q after one free field write. Include
all six words. At θ=π/4 the unmarked intermediate orders are AC and BD
with equal amplitudes. Their third-write BC stay amplitudes u,v have
the same phase convention. Up to a common phase they are

    exp(−id)[cos w + i d sin(w)/w],   w²=(π/4)²+d²,

with d=4χ,12χ respectively, χ=1/108. BC changes from 1 to −3 or 5
on a hop. These two branches end as AB and CD and give +4/9 and −4/9
at Q. Their probabilities (1−|u|²)/2 and (1−|v|²)/2 survive the mark.
The final outer exchanges mix the two stay amplitudes. Thus Q reads
zero with probability |u+v|²/4 = .501140 unmarked and
(|u|²+|v|²)/4 = .250596 marked. At θ=−π/4 the intermediate pair
is AD minus BC, giving 1 and ½ instead. Errors below 1/9 resolve all
five Q values. This tests interference **before** the sharp handoff.
It supplies no operation on an already recorded sector.

## Which local area response would be needed?

Use the [explicit variation of the field action](face_derivative.md)
in units of χ. On each oriented link take the two faces in forward
and reverse order. For each face f the response to log face weight
at fixed history is D_f = Σ bᵢ²/A_f up to the chosen stop, with b
integrated magnetic flux. Each of the four faces at S and R has
weight one. Their first magnetic pairs are (−⅓,0). At write two,
27 times the two readings give

| Link | Forward, terminal order as above | Reverse |
|---|---|---|
| S | −16, −14, −14, −12 | −5, −5, −1, −1 |
| R | −7, −9, −9, −11 | −1, −1, −1, −1 |

For both links the p-derivative of the two mean D values through
write two is **(−4/729, 0)**. No common linear combination, even
signed, gives opposite entropy slopes. Through write three all four
slopes remain nonpositive, still excluding a common positive weighting.
The missing cross term is directly observable. At write two the
derivative of the mean product of forward and reverse fluxes is
−4/729 at S and zero at R. The forward minus reverse flux, divided by
three, gives the electric increment on each trial. Squaring that difference retains the cross
term and recovers the two opposite variance slopes.

**2b · Scope.** This tests a conversion from explicit face responses
to the local conditional information. The two apertures have equal
incident weights but different surroundings. A nonlinear calibration,
a different time window or a common joint observer algebra requires
its own comparison. The field weights and link variance have no
independent proper area or fixed-volume calibration here.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_overlap`
from the repository root.
