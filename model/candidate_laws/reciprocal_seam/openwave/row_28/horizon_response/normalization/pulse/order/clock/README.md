# Which phase records advance a balanced clock?

**Two strict pairs give an exact geometric sequence on one selected
outcome. Four others, including the catalogue sender, already depart
from it on their second commit.** A comparison at observer 0
distinguishes that sequence from a change relative to the home
reference. It sees zero relative change.

The test uses no chosen oscillator frequency. The phase comes from
the registered electric interaction. The repeated phase measurement
is a supplied experiment. Treating its selected branch as the
physical central clock would predict a curvature about 116 orders
of magnitude too large for the Level 202 area proposal.

[Replay](read.py) · [Probabilities and hashes](record.json) ·
[Checks](test_clock.py) · [Four-shift proof](Tick.lean) ·
[Two turns](../../turn/TWICE.md)

## One read per local commit

Use all six strict pairs of the [closed 27-face aperture](../../../../../record_ball/recovery/vacuum/ray/README.md)
in release `20261203-electric-seams-v1`, run `level202-r3000`,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The receipt checks the aperture, primary terms, enrolments and
the first two neighbourhoods of every endpoint. Both neighbourhoods
add new addresses, so each owner can commit twice after its home
record by the [catalogue theorem](../../../../../../../../../../Lean/EventAlgebra/ObserverProtocol.lean#L82).
For example the two owners on 7 are 1597173330 and 1597173665.
They receive 3 then 3 and 1 then 2 new addresses respectively.
At the sender 1597173417 on 71 the two numbers are 3 and 6, also
checked on its [replayed journal](../../../../../record_ball/recovery/vacuum/ray/recurrence/commits/README.md).

Use the [declared construction](../../../../../../../SPEC.md#declared-construction).
On matched copies examine one pair coherently, holding the other five
strict orders sharp. Start on the c5 ground with zero initial offsets
before the births. Keep the two charged alternatives **and the link**
in the phase measurement. This preparation differs from the archived
sharp shot. No sharp record of the tested order may remain. No new
current is driven during the waits.

At both ends apply c3, one free step per productive comparison.
Append the c1 joint phase sign to each of the first two records,
using the Lüders update and keeping the pair. Count that combined
commit once by c6. This local duty, the joint reader, the closure
of the chart and the communication of the results are supplied.
The probabilities are simulated. There is no claim of archived phase
outcomes or identification of the two owners' proper seconds.

Compare each sign with the previous one, beginning with the strict
birth's known phase. Write S for equal, C for changed. Keep all four
ordered outcomes. If a stationary central interval has one constant
duration per commit, the [two-turn result](../../turn/TWICE.md)
requires the balanced cut to shrink by a common factor r per commit.
The simplest candidate is the sequence of uninterrupted S counts per
original attempt. It must pass Pr(SS) = Pr(S)².

| Seam | Faces in chart | Pr(S) | Pr(SS) − Pr(S)² |
|---|---:|---:|---:|
| 7 | 0 | 0.9982648934 | 0 |
| 31 | 0 | 0.9982648934 | 0 |
| 71 | 2 | 0.9923630732 | 0.000675528 |
| 114 | 2 | 0.9923855579 | 0.000675105 |
| 130 | 2 | 0.9924457841 | 0.000673985 |
| 163 | 1 | 0.9950749534 | 0.000371878 |

These face counts concern this closed chart. Enlarging the aperture
can give a formerly bare contact a face.

## One real phase and two clock orientations

Let w₀ leave the link untouched and w₁ shift it by d = ±3 charge
thirds. Their difference divided by √2 represents the birth, up to
overall sign. On 7 and 31 the seam is outside every face, with
fixed zero field before the birth. The electric factor c4 gives
diag(1,exp(−iθ)), θ = h d²/(2κ) = 1/12 for h = 1/3 and κ = 18.
The value uses the declared seam-local phase convention. For
the [strict reference](../../../../../../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L134)
with weights 3/4,1/4, the Heisenberg action is modular parameter
−θ/log 3 with the above choice of word. The reference alone supplies
no phase per commit.

Each phase read returns the pair to one of the two phase lines.
From either line the next sign stays with probability

    r = cos²(θ/2) = 0.998264893350…

It changes with probability 1−r. Thus for every finite repeated
program on this bridge, the S word of length n has probability rⁿ.
Reversing θ as an orientation control leaves these probabilities
unchanged. The quadrature hit instead changes from 0.54161846 to
0.45838154. Omitting the intermediate measurement changes the two-step
phase hit from 0.99653280 on SS to 0.99307162 on the uninterrupted
hand. The projections are essential.

There are two separate limitations.

* A single time assignment to **both** binary branches by their
  own weights would require r = 1−r. Assigning all outcomes together
  retains one at every step. Even the most probable proper subset
  of this first binary read loses about 0.001735.
* If the S word selected an actual central balance at each commit,
  and one such commit lasted one Planck time, the inferred
  ΛℓP² would be 3 log²(r) ≈ 9.04748 × 10⁻⁶. The
  [Level 202 area proposal](../../../../../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex)
  gives about 2.80 × 10⁻¹²², requiring −log r about
  9.66 × 10⁻⁶². This excludes this identification with that scale.
  The [clock convention](../../../../../../../CLOCKS.md)
  is declared. The sources are distinct from observer 0.

## Can the undisturbed modular phase do it?

Allow a fixed joint probe of the strict pair and arbitrary spectators,
even initially correlated. Vary only the number of signed phase
shifts on the pair before that probe. For any one unnormalized
event count the two diagonal blocks contribute a constant and the
two off-diagonal blocks rotate. Thus

    f(n) = a + b cos(nθ) + d sin(nθ).

With c = cos θ, the four shifts −1,0,1,2 satisfy

    f(2) − (1+2c) f(1) + (1+2c) f(0) − f(−1) = 0.

The negative shift can be replaced by using four successive
forward readings with the origin at the second. Substitution of
f(n+1) = r f(n) gives

    f(−1) (r−1) [(r−1)² + 2r(1−c)] = 0.

For f(−1)>0 and r>0 this forces r = 1, including any winding.
[Lean](Tick.lean) checks the recurrence and exclusion. A fixed
unsharp probe can match the first three values at the bridge r.
The [control](test_clock.py) verifies positivity and a discrepancy
above 0.000005 on the fourth. The proof concerns original-trial
counts with one moving pair, fixed probe and unchanged spectators.
A sequence of consequential measurements is a different process.

## Why the second sign is different on 71

For the nonempty face rows keep the field memory through both
measurements. Work in the frame undoing the conditional link shift
at each joint read. The shift translates the electric field at
fixed magnetic flux. It commutes with the magnetic factor. Comparing
the two electric squares gives the one-step relative operator

    Dⱼ = exp[−i(θ + Xⱼ)],    Xⱼ = (2d/108) Eⱼ,

where Eⱼ is the tested seam on the **quiet** evolution before
step j+1. Both means vanish. Indeed no other strict row shares
a chart face with this one, so the other five opening currents give
zero there at zero and one. This is checked with the incidence
matrix. For outcome sign s = +1 on S and −1 on C the Kraus
operator on the field is (I+sDⱼ)/2 after removing the common
advance. This follows by sandwiching the controlled phase between
the two phase lines.

Write v for the common variance of X₀,X₁, z for their symmetric
covariance and [X₀,X₁] = iδ. With G the signed seam by face
matrix, g its row at the hand and M = GᵀG, the
[c5 calculation](../../../../../record_ball/recovery/vacuum/ray/transfer/ground/README.md)
and the registered step give

    Ω = √(M(I−M/36))
    v = 9 g Ω⁻¹ gᵀ / 324
    z = 9 g (I−M/18) Ω⁻¹ gᵀ / 324
    δ = |g|² / 54.

The two-step response keeps operator order. Expanding the squared
norm of (I+tD₁)(I+sD₀)/4, use the vacuum characteristic function
and the commutator phase. The four probabilities are

    Pr(s,t) = [1 + sA + tB + stC]/4
    A = exp(−v/2) cos θ
    B = exp(−v/2) [cos θ + cos(θ−δ)]/2
    C = [exp(−v−z) cos(2θ−δ/2) + exp(−v+z) cos(δ/2)]/2.

For example conjugating D₁ by D₀ gives D₀†D₁D₀ = exp(iδ) D₁.
An independent oscillator calculation in the tests propagates
each outcome with ten and thirteen levels per mode.

The positive gap is exact. On this chart 0 < M ≤ 12I, so z ≥ v/3.
Also v ≤ 9√3/324 < 16/324 by Cauchy–Schwarz on the spectral
measure of GGᵀ at this seam. For nonempty rows δ is 1/54 or 1/27.
Then B>A. Also C strictly exceeds A². To see this, C is increasing
for z ≥ 0 because cos(δ/2) exceeds cos(2θ−δ/2). At z = 0 it equals
exp(−v) cos θ cos(θ−δ/2). Hence

    Pr(SS) − Pr(S)² = (B−A + C−A²)/4 > 1/8000.

For the last bound use exp(−v/2)>0.97 and
cos(θ−δ)−cos θ = 2 sin(θ−δ/2) sin(δ/2), with sin x ≥ 0.99x
on this range. Absolute errors below 1/24000 per probability
suffice for the positive test if estimates lie in [0,1].

## What arrives at the balanced reader?

On joint copies park the [three-colour reference](../../../../../record_ball/recovery/reference/README.md)
at observer 0 with its original tags at 1597151106 and 1597150785.
Use independent preparations of clock and colour. All three stocks
A,B,R carry +1. No free electric factor distinguishes the active
labels from R. Compare the source history with the home readings
after disclosure. For any clock word of probability p the entire
home table is multiplied by p. In particular the active block does
scale as p times its original value, for every active preparation.
The reference scales as well.

| Two bridge commits | A to R per original attempt | R to A | Negative log ratio |
|---|---:|---:|---:|
| Common SS flag | 0.21259366 | 0.21259366 | 0 |
| Two supplied visits per commit affecting A,B only | 0.21259366 | 0.21333333 | 0.00347323 |

For the second line run the existing b and j filters each at θ/2,
with the reference bypassed. This deliberately matched control
checks that the same home reader can resolve the different
assignments. It supplies a coupling. A passive electric clock does
not perform that selection. A physical clock calibration still
needs an independently identified link between its own comparison
events and the same retained balances as the optical paths.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_response/normalization/pulse/order/clock
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse.order.clock
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Tick.lean")
~~~
