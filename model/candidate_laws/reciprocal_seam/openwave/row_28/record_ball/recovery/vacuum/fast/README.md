# Can a short balanced comparison put a clock on the scale?

**No single affine clock counting whole records can time both exact
balanced changes.** This holds even if their duties differ. A second
test makes a very small balanced change at observer 0. On the proposed
physical scale, 96 contacts in a line give an interval of 6,599.22
Planck times. Adding two contacts shortens it to 412.45. The exposures
that a running hand must cover increase instead.

[Question](DESIGN.md) · [Integer obstruction](IntegerClock.lean) · [Readings](record.json) · [Replay](read.py) · [Direct controls](test_fast.py)

## An exact limit on the record clock

Observer 0 reads 1/2 and 7/8 on the two [central comparisons](../README.md).
Suppose every such balanced change is a proper interval at this same
stationary centre. Let a be the common change in −log u per clock tick.
If the two endpoints in each case are exact [record commits](../../../../../../CLOCKS.md),
then log 2 = ma and log(8/7) = na for positive integers m and n.
Eliminating a gives

    2ⁿ 7ᵐ = 8ᵐ.

Only the left side is divisible by seven. [Lean](IntegerClock.lean)
checks the contradiction for every scale. It applies also to counting
paid π/6 exposures in whole units. It leaves open rounded timestamps,
a continuous hand between records or a physical rule selecting only
some of the available word changes. Arbitrarily accurate rational
approximations exist, so a finite resolution alone cannot establish
this contradiction experimentally.

## A central comparison with finite settings

Keep the [third-colour reference](../../reference/README.md). Observer 0
at a = 1597151118 checks its two active colours against R. The tags
at b = 1597151106 and j = 1597150785 distinguish the two active
outcomes. The first probe w = 1597150787 starts in A. Each colour
carries one charge third. In the three equal-weight preparations
the ordered tags b,j are B,R for active A, R,A for active B, and
B,A for the reference. Use the coherent preparation from that test.

For a j visit arrange k fresh probes in A along the recorded line.
Apply a π/3 [exchange](../../../../../../electric.py) on each link
in order, from j to the end. Apply V at the last probe. Undo each
exchange in reverse order through 5π/3. Read all probe colours and
keep the single word with all A. Repeat for b by interchanging b,j
before and after that visit. Run the second visit on the returned
probes. Keep the other outcomes in the normalization.

If no R is present the last drive gives only a common phase on A and
B, and every probe returns. For an R at the start there is a single
way to reach the end. The transfer probability per link is
sin²(π/6) = 1/4. Write p = 4⁻ᵏ. If the phase on A and B relative
to R is β, the amplitude for the all-A word is

    (1−p) exp(iβ) + p.

Indeed the inverse projects the two components of the driven vector
back on its forward preparation. After the two visits each active
outcome has weight u = 1 − 4p(1−p) sin²(β/2) relative to the
untouched reference. The combined rejected fraction of all original
trials is 2(1−u)/3. The home transitions to and from R have weights
16u/75 and 16/75. The total home reports without disclosure are
unchanged.

Use six π/6 pulses on each antipode of the pair 1,2. The registered
port calculation gives β = π with all positive signs and β = π/3
with the final two signs reversed on both ports. Recording whether
R reached the end before the drive removes the interference and gives
loss 2p(1−p) for either sign choice. The copy concerns R versus its
complement and leaves the other colours coherent.

The [direct small circuits](test_fast.py) evolve every probe outcome
for k = 1,2,3. With all signs positive the first two weights are 1/4
and 49/64. They reproduce the two **second** readings of the earlier
experiment. On retained active copies the [independent hand](../../../README.md)
at 1597151113 reads the balanced ratio one, even when the weights
differ. For the longer circuits propagate the far R projector back
through the one-R sector. Its squared components are p at the tag
and (3/4)4ᴶ⁻ᵏ at probe J = 1 to k. Each rejection probability on
the tagged input is the corresponding probe component times
4p sin²(β/2). Summing avoids cancellation of nearly equal amplitudes.

## Charge and clock accounts

The [receipt](record.json) includes the enrolled path, parked references,
both Level 202 survey manifest hashes and the port digest of release
`20261203-electric-seams-v1`. The first available continuing path in
address order supplies 100 probes, one held from the earlier experiment.
Each three extra positive stocks take one spare lower weak stock of
charge −3. The replay verifies the balanced tree at 140 owners on
both surveys. The extra 99 positives and 33 negatives leave every
original link reading unchanged. Each edge cuts the tree into parts
whose charges equal its two outward fluxes. The largest magnitude
is three. The parked sum of E²/36 rises from 17/18 to 221/18. Its
difference between the alternative histories is zero throughout,
since equal-charge exchanges and the antipodal drives write no current.

The archived [material hand](../../../beat/archive.json) at b was
read on a different contact with 1597151107. Its cosine and sine
clicks at 97 and 181 sixths of π are (0,0) and (1,0).
The corresponding probability pairs are (0.23549,0.29354) and
(0.24754,0.04711). The new runs below are simulated. The booked
schedule, fresh probes, parking, full coherence, settings, readouts
and comparison of records are supplied. Exclude the common preparation
and readout. Charge serially for both visits, two routing swaps and
all signed pulses. Each visit costs 12k + 12 sixths of π. A hand
tracking all this exposure sees 24k + 36 sixths. There is no
requirement that each exposure generate a clock commit.

| k and drive | Paid sixths | Local cosine and sine probabilities | Predicted interval in Planck times |
|---|---:|---|---:|
| 96 positive | 2340 | 0.02312, 0.18172 | 6599.22242 |
| 96 two reversed | 2340 | 0.02312, 0.18172 | 1649.80560 |
| 98 positive | 2388 | 0.31064, 0.17685 | 412.45140 |
| 100 positive | 2436 | 0.02666, 0.13156 | 25.77821 |

The [hand rule](../../../../../../SPEC.md) uses the gap (5−√5)/2
per unit exposure. One fixed positive conversion from its unwrapped
exposure cannot give the final column.

## Scale and resolution

On the [central stationary interpretation](../README.md) the proposed
duration in Planck units is 2²⁰² √(5P/π) (−log u). The number
P = 1.6309682414 comes from the [level calibration](../../../../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex).
At k = 96 with positive signs, −log u ≈ 6.37237 × 10⁻⁵⁸.
Substituting 1.633991 for P, the [spectral comparison](../../screen/ruler/README.md)
under one Planck time per light tick, gives 6605.33493. The difference
is 6.11251. A combined absolute uncertainty below 3.05 Planck times
would separate these two forecasts. This is a comparison of proposed
normalizations. The chain lengths were selected with these scales known.

The price is precision. For example, with exact inverse gates and
phase, identical independent transfer factors each within 0.000004
relative of 1/4 give a product within 0.000385 relative at k = 96.
That alone can use about 2.55 Planck times of the budget. Unmatched
return errors require a separate bound on leakage at the scale of
the loss. At this length the ideal rejected fraction is 4.24825 × 10⁻⁵⁸.
Direct sampling needs about 2.35 × 10⁵⁷ attempts per rejection on
average. The tiny result is a finite implication of the exact pulse
model. The survey does not measure it to that accuracy.

A positive physical calibration would need an independently selected
balanced process with identified proper endpoints and a physical
duration T. On the stated stationary vacuum branch it would give
Λ = 3 [−log u/(cT)]². Designing a shorter change exposes the size
of that test. The contact schedule fails the comparison, and the
archive contains no proper timestamps for these selected words.

From the research repository root append `--mounted` and the release
observations path to the reader for the two-survey replay.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/vacuum/fast
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.fast.read
python3 -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/IntegerClock.lean")
~~~
