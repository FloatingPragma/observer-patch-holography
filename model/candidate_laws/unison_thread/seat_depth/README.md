# Can one angular response reveal depth?

**2a · Home 0.** Each tested angular mode needs only one frequency to
predict the paired loop reports over eight active writes. Combining two
angular modes makes that prediction fail. A return with several
frequencies can therefore arise on the surface alone. This control
matters before assigning a return to a radial coordinate.

**Scope.** Each difference compares two complete, controlled Thread
histories with identical detector errors. No observer has both alternatives
in a single history. At the weakest drive the largest first projected
signal would be just 0.000305 standard deviations with independent errors.
This tests a response of the law numerically. Detecting it on an ordinary
individual history remains open.

## What ran

**1 · 2b.** The [plan](PLAN.md) fixed two openings, the probes,
tolerances and controls before simulation. L1-1901001 and L2-1902001
start with a double at 0, a vacancy at 1 and singles elsewhere.
Write 1 uses imposed offer contrasts on every edge. The six offers
incident to the two defects are ordered to keep them stationary through
write 8. The measured gains are zero throughout those writes. All
restrictions end before 9. Every one of the 36 executions then settled
on 9. We retained every case. This is a prepared experiment.

[Generation](settle.py) runs every pass with the pinned Collider and
repeats the entire settlement in a second legal service order. Homes
0 and 79 on L1 and homes 0 and 319 on L2 agree on the active reports.
Home 0's last receipt and seal are 20 and 21 on L1, 32 and 33 on L2.
The [manifest](view/manifest.json) gives both receipts, full run digests
and hashes of the [compact extracts](view/recordings.zip). The extracts
come from the verified deliveries. They do not separately seal the prefix.

We compare labels 1–8 at each origin, one active interval π/(6 log 3)
in the [modular convention](../../unison/versions.py). The projections
combine equal origin labels after delivery. Label agreement supplies
neither physical synchrony nor light travel time.

## Why a second frequency would be visible

Let C be signed ring by edge incidence, W the diagonal of 6 over ring
length and B = √W C. The [Thread step](../../unison_shuttle/law.py)
reads loops before the [electric kick and drift](../../unison_loom/connection.py).
At the identity, write x and e for the triplet imaginary traces of
the link and electric variations. The two block traces have opposite
derivatives. Each oriented product differentiates to a signed sum.
Conjugating a first variation by the unperturbed identity leaves it
unchanged. The traceless projection has no further effect. At zero
gain the linear step is

    e' = e − Bᵀ B x / 3
    x' = x + e' / 3
    y = B x
    yₜ₊₁ = (2I − B Bᵀ / 9) yₜ − yₜ₋₁.

The electric opening is zero, so y₀ = y₁. These are predictions only.
[The reader](read.py) uses the delivered noisy reports
I = (2 Im tr₃ − 3 Im tr₂)/5. The two opposite openings drive a
difference along a unit vector v in the y coordinates. Read the same
component vᵀ √W ΔI and divide by its measured first value to obtain R.
Each angular eigenvalue λ of B Bᵀ gives s = λ/9, R₂ = 1 − s and
R₃ = (2 − s) R₂ − 1.

[Moment.lean](Moment.lean) checks the following finite implication.
In *any* stationary symmetric recurrence of this form with step matrix
A in place of B Bᵀ / 9, drive and read the same unit coordinate c and
open with equal first two displacements at labels 0 and 1. Then

    D = R₃ − R₂² − R₂ + 1 = ∑_{j ≠ c} A[c,j]².

Exact zero cuts all couplings out of c, so stationarity keeps that
coordinate independent. Two frequencies with weights w and 1−w give
w(1−w)(Δs)². For example, a certified D ≤ 10⁻⁶ would bound the total
coupling norm by 0.001 and an equal-weight separation in s by 0.002.
The proof includes propagation of errors in the two readings. The
numerical tolerances below provide no such certified derivative bound.

## Recorded comparisons

All six tests passed the registered numerical tolerances. The table
uses the planned extrapolation (64 Rweak − Rmiddle)/63. Errors are
maximum absolute errors in units of the first response. The surface
prediction uses the supplied preparation geometry. The one-frequency
prediction uses only R₂ after normalization.

| Level | Drive | Predicted D | Measured D | Surface error 1–8 | One-frequency error 3–8 |
|---|---|---:|---:|---:|---:|
| L1 | low | 0 | 6.01e−8 | 2.75e−8 | 2.12e−7 |
| L1 | high | 0 | 1.52e−8 | 1.26e−7 | 3.43e−8 |
| L1 | mixed | 0.179325718 | 0.179325755 | 5.90e−8 | 1.170 |
| L2 | low | 0 | 6.29e−8 | 2.60e−8 | 5.32e−7 |
| L2 | high | 0 | 1.37e−8 | 1.43e−7 | 2.97e−8 |
| L2 | mixed | 0.230939694 | 0.230939739 | 6.98e−8 | 1.468 |

[All amplitudes and both traces](results.json) show the limits of
linearization. At the weakest drive each pure |D| was below 10⁻⁹ and
the normalized trace sum was below 2.2e−10 across all arms. Extrapolation
increased the errors. The strongest pure drive gave D as low as −0.01655,
incompatible with a positive frequency variance at that finite amplitude.

**One corner.** In a [retrospective check](LOCAL_PLAN.md), cover all
other reports. At the weakest drive use just corner 0 in home 0's own
packet. The first two differences predict 3–8 on the four pure probes
to within 2.45e−9 of the first amplitude. The mixed controls fail already
on 3, with errors 3.61 and 0.228. The L1 mixed fit even places the
recurrence outside its stable band. The corner drive and read directions
differ, so the squared-coupling implication does not apply to this
[local prediction](local.json).

## What remains open

A second angular mode suffices for the observed extra frequency.
Degeneracies, unobserved modes, a different radial opening, time
dependence and composite detectors remain possible. The
[spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
uses two filtered composite readings with reciprocal spectral weights
and a normal derivative relation in `thm:normal-translation`. A decisive
next comparison would recover both readings on the same history and
predict a separately measured response under a change of depth. The
elementary trace comparison supplies neither that relation nor evidence
for gravity, particle transport or a third measured distance.

## Reproduce from the repository root

The replay runs Unison Thread. The final law remains open.
Use NumPy 2.3.5 and matching field arithmetic for bitwise replay.
The numerical eigensolver can change the last bits of the imposed
opening. Replay checks each first offer against the seeded design
to $10^{-13}$ in absolute units. It recovers the draws that give those
exact offers after multiplication by $\sqrt{6}$. The tests also check
the drive against an independent spectral projection. The replay
regenerates every later offer, detector reading and seal and compares
the full history digest and both receipts exactly.

```sh
d=model/candidate_laws/unison_thread/seat_depth
m=model.candidate_laws.unison_thread.seat_depth
python -m pytest -q "$d"
python -m "$m.read" | cmp - "$d/results.json"
python -m "$m.local" | cmp - "$d/local.json"
(cd Lean && lake env lean ../"$d/Moment.lean")
```

To regenerate both schedules with the pinned sibling Collider checkout,
use a new directory.

```sh
w=$(mktemp -d)
python -m "$m.settle" ../large-defect-collider "$w/jobs" "$w/view"
diff -qr "$w/view" "$d/view"
```
