# One return record for two different routes

[Two complementary visits](pair/README.md) let the field itself return a coherent pair. [A running meter](returns/flight/README.md) distinguishes an alarm from source identification. [A repeated phase test](order/clock/README.md) and [four stations](area/ruler/README.md) check the proposed clock and area standards.

[Actual relay orders](returns/README.md) agree at counts 194 and 388. [A test with two settings](turn/README.md#the-clock-test-and-the-missing-scale) excludes interpreting the full interval as a prompt echo. [The comparison order](order/README.md) and [two returned directions](turn/TWICE.md) give a conditional path to the clock without assuming stationarity. [The angular survey](area/bearings/README.md) gives an alternative via an interior area.

**Any nonzero interior mark works.** Observer 0 keeps one trial
list. Four flags let the observer compare a journey out and back
with two shorter journeys. The returns have exactly the same trial
IDs, even in a finite sample. The free pulse sets the size of the
first mark, about one millionth in the nearer test.

There is a geometric consequence. If these records mark prompt
legs in one regular static vacuum reconstruction, and the listed
straight tracks identify its light paths, then its curvature is
positive and both outer signs lie at its horizon. This uses no
clock rate, elapsed seconds, hand amplitude or prescribed curvature
sign. Establishing those path and event identifications physically
and fixing a dimensional scale remain open.

[Replay](read.py) · [Trial probabilities](record.json) ·
[Exact checks](test_pulse.py) · [Scalar proof](Pulse.lean) ·
[Earlier single mark](../INCIDENCE.md)

## How the pulse selects the marks

Use the [two terminal assays](../../../record_ball/recovery/vacuum/ray/transfer/ground/scale/README.md)
of the free release on contact 71. On each assay use the
[direct command](../../../record_ball/recovery/vacuum/ray/transfer/ground/step/read.py)
h = |arg(z_live / z_blank)|. The receiver commits one setting for
the whole subsequent batch. No gain is applied. Use each receiver
separately. Their clock counts play no part in the inference.

| Contact | Committing owner | h in radians | First mark x | Second mark |
|---|---:|---:|---:|---:|
| Near 51 | 1597173411 | 0.002743484225 | 9.4083851 × 10⁻⁷ | 1.8816770 × 10⁻⁶ |
| Far 1 | 1597173328 | 0.0003048315805 | 1.1615287 × 10⁻⁸ | 2.3230573 × 10⁻⁸ |

The source receipt allows absolute phase error 9.001 × 10⁻⁹.
Both intervals lie strictly between zero and π. Repeating the exact
same command within the batch is essential. The proof works for
every h in these intervals. An ideal matched blank gives h = 0
and collapses the four marks. The archive supplies the geometry,
charges and initial transfers. The terminal frequencies, controlled
visits and subsequent comparisons are simulated follow-ups. The
[receipt](record.json) pins the input and both Level 202 manifests
for release `20261203-electric-seams-v1`, including the free-pulse run
`level202-r3000` with SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.

## A single comparison at observer 0

Use [the same balanced opening](../../../record_ball/recovery/README.md)
between observer 0 at 1597151118 and partner 1597151106. Align the
partner's colours 1 and 2 with the home signs +X and −X. At probe
1597150785 use colours 1,1,2,2 in sequence. Both have charge +1 in
thirds. On each visit exchange through h, record whether the probe
changed colour and continue in either case. On a change, first
copy the flag and then use a full swap to restore the two colours.
The fresh preparations, alignment, parking, flag copies, corrective
operations and eventual disclosure to the home reader are supplied.
Read the home sign at the end, using matched copies for Y and Z.

Call unchanged a pass. In the partner basis the pass operators are
diag(1,z) on visits 1 and 2 and diag(z,1) on 3 and 4, with
z = (1+exp(−ih))/2. A change followed by a full swap has coefficient
(1−exp(−ih))/2 on the affected input and zero on the other one.
Thus **all** branch operators commute. For each of the 16 flag
patterns the full ordered operation is independent of the visit
order. The four visits run once. Observer 0 can disclose their
flags in different orders on the same trial list.

Write r = |z|² = cos²(h/2). Require passes on any m of the first two
and n of the last two, summing over all undisclosed outcomes. The
two +X,−X counts per original attempt are

    (rⁿ/2, rᵐ/2).

The transverse means vanish. Disclosing one more pass removes
a single home direction. Therefore each edge attains the extremal
fraction in the [continuation theorem](../../../record_ball/recovery/README.md#which-continuations-exist).
This is true for the home table. Summing over undisclosed outcomes
can dephase a retained joint pair. Further pure-pair tests use
fresh copies stopped at the required prefix.

Let O be balance and let B, M be the two opposite first marks
±x, with x = (1−r)/(1+r). The second positive mark C is
(1−r²)/(1+r²) = 2x/(1+x²). Compare the following disclosures.

| Passes disclosed in order | Path of normalized home signs | Final required passes | Retained fraction |
|---|---|---|---:|
| 13 | O B O | 1,3 | r |
| 31 | O M O | 1,3 | r |
| 1324 | O B O B O | 1,2,3,4 | r² |
| 1234 | O B C B O | 1,2,3,4 | r² |

The two short returns are the **same sublist**. The two long
returns are the **same sublist**. The equalities hold without
estimating r. The intermediate O after 13 is the start of the
second short journey in 1324. The repeated signs B also occur
at different retained fractions. Their interpretation as one fixed
station across times is a premise.

A control omits the corrective swap. In the physical order 1234,
requiring only flag 3 now keeps (1−r²)(1−r)/2 less than if 3
were first. A prior rejection has changed the partner. The
difference is 3/16 at h = π/2. The control catches an invalid
reordering even though the final all-pass branch is unchanged.

## A finite construction for every 0 < x < 1

On the X axis add the pure directions A = −1 and D = 1.
Choose auxiliary marks in the measured X,Y plane as follows.

    I = (0, 1/2)
    K₀ = (−3x/(1+4x), (1+x)/(2(1+4x)))
    W(t) = (3t/(4−t), (1−t)/(2(4−t)))
    F = W(−x),    G = W(0),    H = W(x)

Use K for K₀ in the following strings only. Every line is ordered.

    C B O M A      M O B C D      I K A      F G H D
    I F M          I G O          I H B
    K F O          K G B          K H C

The [exact tests](test_pulse.py) check distinctness, interior
membership apart from A,D, collinearity and order throughout the
open interval. Substitute x = t/(1+t) for t > 0 and count the
positive roots of every sign polynomial. Along each ordered
line the pure rejection direction stays fixed. Indeed extend
backward from the first mark to the unit circle and call that
point J. Each earlier mark U between J and later V is uniquely
U = (1−p)J + pV. This saturates |U−pV| = 1−p.
The [one-visit construction](../INCIDENCE.md#what-observer-0-can-establish)
realizes each step on matched pure copies with a selectable frame
and exposure. The auxiliary lines are exact consequences of that
construction. No tiny off-axis separation was sampled.

## What the same central event would prove

Take the [regular centred static vacuum family](../../../normal_transport/README.md)
with squared lapse 1−K|y|² in signed areal coordinates y,
K = Λ/3 in vacuum. Allow any real K. Use two hypotheses.

1. Distinct marks have distinct stationary positions throughout
   these comparisons, O is the centre and I is off the axis. The
   ordered lines above follow prompt light tracks in this family.
   A,D may be limiting endpoints of such tracks in the closed
   chart. No finite arrival at a horizon is required.
2. The four paths in the table are prompt legs without dwell.
   From the common departure at O, return 31 is no earlier than
   13 and return 1234 is no earlier than 1324 on O's clock.
   Identifying each common return sublist with one central event
   suffices. These inequalities concern the reconstruction of the
   disclosed histories. Scheduling the four bookings in equal
   slots cannot establish them.

The optical line element is

    dℓ² = |dy|²/(1−K|y|²) + K (y·dy)²/(1−K|y|²)².

Its geodesics are straight chords as unparametrized curves. For
K > 0 this follows by central projection of the hyperboloid as in
[the earlier argument](../INCIDENCE.md#what-physical-premise-would-suffice).
For K < 0 centrally project the hemisphere at
(1,√(−K)y)/√(1−K|y|²) of the sphere of unit radius. Its round metric
divided by −K gives the expression above, and great circles project
to straight lines. At K = 0 the metric is Euclidean.

In physical axis coordinates write A,M,O,B,C,D as −a,−u,0,b,v,d.
Project the axis from I onto line FGHD, then from K₀ back to the axis.
The plane is fixed by I and the axis. Each projection is an invertible
projectivity since the centres are off both lines. Their composition
fixes D at the intersection of the lines and A on the line through
the centres. It sends M to O, O to B and B to C. Its form is
(s y + b)/(1 + t y). Substitution gives

    u[ad + b(d−a)] = b ad
    v(ad + b²) = 2b ad + b²(d−a).

The one-way optical length is L(y) = ∫₀ʸ ds/(1−Ks²) on a positive
radius. The two comparisons at O give

    L(u) ≥ L(b),         L(v) ≥ 2 L(b).

Consequently u ≥ b and v(1+Kb²) ≥ 2b. For positive K use the
double-angle identity of tanh, for zero K use L(y) = y and for
negative K use the double angle of tan. In the last case the
second inequality of lengths puts 2√(−K)L(b) strictly below π/2,
so the denominator stays positive.

The first projective equality now gives a ≥ d. The second gives
v(ad+b²) ≤ 2b ad. Combining with the long echo yields Kad ≥ 1.
Hence K > 0. Since Ka² ≤ 1 and a ≥ d > 0, necessarily a = d and
Ka² = Kd² = 1. The [Lean file](Pulse.lean) verifies both algebraic
steps. This fixes both endpoints even when the scale and the
correspondence between x and b are unknown.

## A reconstruction that realizes all the comparisons

There is an exact solution at the level of these records. Use the
[balanced return convention](../../../record_ball/recovery/README.md#a-finite-interval-and-two-ways-of-reading-it)
to assign a dimensionless static coordinate time T. For a word
with retained fraction w and normalized sign vector X set

    T = −log(w √(1−|X|²)),       y = X,       K = 1.

On the common trial list this gives T = −(m+n) log(r)/2 and
atanh(X₁) = (m−n) log(1/r)/2. Every single disclosure advances T by
the absolute change in atanh(X₁). The two returns agree exactly.
For a maximal leg X to Y with retention p, put N(X) = √(1−|X|²).
The boundary equation |X−pY| = 1−p gives

    cosh(ΔT) = (1−X·Y)/(N(X) N(Y)),      ΔT = log(N(X)/(p N(Y))).

The smaller root of the boundary equation gives ΔT > 0 for distinct
interior marks. This is precisely the unit hyperboloid distance,
so the auxiliary legs also realize prompt paths in the record
description. Take the endpoint limit along their respective lines.
Thus the conditional inference has a solution and constrains every
regular static realization meeting its hypotheses. Physical
identification of that description remains a separate question.

## Limits and a discriminating comparison

All incidences survive the assignment y = x/2 in units of a
positive curvature radius. The short journeys still agree. The
long journey is too short. In radial tanh coordinates its shortfall is

    2b/(1+b²) − v = 3x³ / [(1+x²)(4+x²)].

The two tests would require resolving about 6.25 × 10⁻¹⁹ and
1.18 × 10⁻²⁴ respectively by that direct method. An asymmetric
assignment can instead satisfy the long inequality alone.
The exact common sublists avoid estimating tiny differences in
retention. A physical timing experiment would still need enough
resolution unless a theorem identifies the events.

One common terminal list establishes which records coincide.
A retrospective filter need not be an earlier physical light
signal, and a maximal fraction need not be an earliest physical
arrival. Identifying those prompt paths and stations is the open
physical step. Even when it holds, using Λ = 12π/area requires
an independently calibrated proper area of the same round horizon.
Two extreme directions alone give no area in square metres.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_response/normalization/pulse
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Pulse.lean")
~~~
