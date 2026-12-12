# A free wave has a changing crest lag

On the two Level 202 cuts, observer 0 can read a sequence of crests on
its own private electric line, then recover crests read by the opposite
station. After **one** winding and release the lags change from seven
records to four, back to seven and down to four again. No further
winding, stock service, clock pulse, challenge or acknowledgment occurs.
A second initial winding at the opposite station makes all 19 lags equal
to two. The changes in the first preparation rule out interpreting these
crests as prompt fixed-angle echoes for **any** Λ on the
[round timelike tube](../README.md), under the clock conditions below.

[Simulated follow-up](read.py) · [Instrument readings](record.json) ·
[Scalar identities](Crests.lean)

## From local readings to a returned contribution

A fixed field step F gives the same impulse response Fⁿp for an added
pulse p at every launch epoch on matched copies. Repeating a timed probe
cannot evade this fact. Instead compare successive crests produced freely
by one launch. This tests whether the field supplies its own sequence of
marks with a changing lag, and whether those marks can track light paths.

Use the [balanced three-hexagon preparation](../../central_capacity/README.md)
on the archived port survey of release 20261203-electric-seams-v1.
The receipt includes both manifest hashes and the pinned material extract.
Launch one winding at 1597151114. Restore every stock before the release.
The [registered free step](../../../../SPEC.md#electric-seams) then runs
on this aperture for 128 comparisons. Use the declared record clock,
one field comparison per local record. These are new simulated readings.
The choice of continuing clock and the three-face instrument are supplied.

A is observer 0 (1597151118) reading towards 1597151119. B is 1597151106
reading towards 1597151107 with the sign reversed to align the two rims.
Write z and y for their successive electric increments respectively.
Both are zero on the parked copy. The opposite winding reverses both.
On the three-face circuit, with x the consistently oriented middle
increment and Dv at n equal to v[n−1]+v[n+1]−4v[n]/3, the field step gives

    9Dz = x,    9Dx = y+z,    9Dy = x.

Eliminate x. The opposite contribution y[n−2]/81 enters z[n] through
two successive nearest-neighbour updates. A can recover its numerator
entirely on the home clock through record n:

    81(z[n]+z[n−4]) − 216(z[n−1]+z[n−3]) + 305 z[n−2] = y[n−2].

Use z[0]=0 and z[−1]=−z[1] from the opening zero face field. All 127
reconstructed values from n=2 through 128 agree with B's private record.
The lag of this reconstruction is fixed. Changing crest spacing arises
from the evolving relation of the two local waveforms.

## What changes

Take every strict positive local maximum above 0.01 in electric thirds,
date it at the middle sample, and pair in order starting at release.
Each decision needs one later reading on both series. The retrospective
test keeps all 17 pairs in the one-winding trial. In order their lags are

    6 6 7 7 7 5 5 4 4 6 7 7 7 6 4 4 4

The home detector sees the following four disjoint pairs.

| Crest number | Local crest | Reconstructed crest | Lag |
|---:|---:|---:|---:|
| 3 | 16 | 23 | 7 |
| 8 | 54 | 58 | 4 |
| 11 | 76 | 83 | 7 |
| 15 | 107 | 111 | 4 |

The reader uses exact fractions, then repeats crest detection from
increments rounded to 10⁻⁹. The inverse filter amplifies bounded errors
by at most 899. The checked peak and threshold margins preserve the list.
With a second winding at 1597150784 in the same orientation, symmetry
gives y=z at all times. The constant lag of two follows exactly.
This supplies a control with the same clock and propagation.

## Why the reversals matter

On the stated Einstein vacuum tube a fixed angle requires
∫ₛᵇ dt/r(t) to stay constant, with s the launch stamp and b the
return stamp on one proper clock. Thus b′(s)=r(b)/r(s)>0 and the
duration derivative has the sign of r(b)−r(s). The
[scalar constraint](../README.md#five-returns-remove-the-initial-survey)
forces r constant or monotone on either side of at most one turn.
Intervals entirely on one side have the corresponding fixed sign.
For intervals straddling a minimum, r(b) increases and r(s) decreases
as s increases. For a maximum the inequalities reverse. Hence the
duration can turn at most once. Even three equal durations at distinct
launches would force constant r and Λr²=1 on this particular tube.

The four measured intervals force two turns. Allow half a record of
error per timestamp. If elapsed proper time per fractional record is
bounded between m and M with 5M < 6m, each long interval still exceeds
each short one. A constant gain suffices. [Lean](Crests.lean) checks
the elimination and scalar inequalities. The geometry and calculus
are given above.

The measured phase variation comes from superposed free modes on a
stationary circuit. There is no separate identification of the nth
crest as a specific outgoing photon with prompt reflection and return.
The experiment tests precisely that proposed pairing together with
its clock and geometry. The symmetric control illustrates why constant
lags alone cannot establish a product vacuum either. The physical
echo premise remains open.

From the repository root, with SymPy available, run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.normal_plane.wave.read
cd Lean
lake env lean -j 1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/normal_plane/wave/Crests.lean
~~~
