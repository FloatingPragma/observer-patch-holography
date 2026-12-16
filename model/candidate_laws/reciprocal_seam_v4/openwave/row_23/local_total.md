# One holder can recover the moving total in six writes

**Holder 1370899716 can read the conserved exchange Q on all three-upper
launches, including coherent ones.** Use separate copies for different
schedules. The last necessary appointment is count six, with at most
four labels read on any copy. Reading every count on every copy fails
even with unlimited time.

[Score table](local_total.json) · [Exact construction](local_total.py) ·
[Independent replay](test_local_total.py)

## 2a · Protocol and held comparison

Use [the neutral line](neutral_balance.md) at Level 202 r13952, entry 1235,
release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups with supplied matched copies and sharp
label readings. Three 4s occupy six slots with vacancies, exterior
fixed. Count 0 is just before B. Count continuing local records under
B,A,B,A,B,A. Use [the retained-label rule](../row_26/local_price.md)
at slot 3 or, by reflection, slot 4. No charged visitor, end readings
or lottery over neutral ages are needed.

1. Use **49 schedules** on fresh copies. From counts 0…6 take the
   pairs 16 and 36, every triple ending in 6 except 056 and 156, and
   every four-count subset except 0123. Leave skipped counts unmeasured.
   Keep every string.
2. Code 4 as 1. If the first bit is 1, flip all bits. The remaining
   bits index the schedule's score list in binary, starting at zero.
   For example 01 at counts 1 and 6 is worth 6.10834075.
3. Sum the 49 mean scores. The result predicts Q in the units of
   [the ordered exchange](neutral_stress.md). Check on independent copies
   by summing the two end scores and four triple scores from odd
   probabilities, including the supplied isolated turn on each triple.

For (004044 ± 040044)/√2 the predicted and held totals are **3.5 and
5.5**. The first sharp label at count 0 erases the relative phase.
Taking that reading on every copy gives identical complete histories
for these two arms, even if the first answer is subsequently ignored.

If each empirical string distribution is within ε in total variation,
the total error is below 1606ε plus table rounding. This follows by
summing the score ranges. Allow another 10⁻⁹ for the tabulated scores or
use the rational construction. At ε=1/2000 the two totals remain
separated. This is a resolution requirement, with no sample count assumed.

## 2a · Predict the next N sweeps on independent copies

Use the same launch and fixed exterior. For each active contact in
each of N consecutive sweeps starting before B, read its terminal odd
rate on fresh copies with no earlier interrogation. Let G sum the five
rates per sweep and ℓ sum just the two end rates 12 and 56 at A.
The [exchange identity](neutral_balance.md) gives
2G+3ℓ=Q+Wₙ−Wₙ₊₁ at sweep n. The two end terms of W each have spectral
width √7, so the correction telescopes. With Q̂ from the local table
and absolute error at most δ per held rate, test

    |measured mean over N of (G + 3ℓ/2) − Q̂/2|
        ≤ √7/N + 803ε + 5×10⁻¹⁰ + 8δ.

The end rates thus carry weight 5/2 each. Multiply both sides by π/4
for radians per continuing count. The raw mean exchange price uses G
alone and requires subtracting the measured end correction from the
forecast. At N=8 and ε=δ=10⁻⁴ the allowance is below .412 against a
unit separation of the two ideal forecasts.

## 1 · Why change schedules and why six writes?

If all trials at a holder share their first interrogation time, every
subsequent history effect is block diagonal in that first label at that
cut. At B or A the corresponding conserved total fails to commute with
the label at **each** holder. Pulling back through the common unmeasured
prefix preserves the obstruction. This excludes any single fixed first
appointment for unrestricted launches.

For multiple schedules write each string probability as the expectation
of its effect E. Q respects global label interchange. Therefore in a
span test for Q we may pair each E with the effect for its complementary
string and take their sum. This loses no possible linear solution by
symmetrization. The one-read sum is already the identity. Each even
Hermitian effect has two 10×10 blocks, 200 real coordinates. All effects
through six writes are exact dyadics. There are at most fifteen turns,
each a common phase times (I+i Swap)/√2, with sharp projections between
layers. The program clears denominators before integer rank calculations.

| Schedules, including all outcomes | Site 1 | Site 2 | Site 3 |
|---|---:|---:|---:|
| All through 5 | 6→7 | 79→80 | 96→97 |
| Up to three readings through 6 | 15→16 | 67→68 | 92→93 |
| Up to four through 6 | | | 197→197 |

Arrows give ranks before and after adding Q. Reflection covers the other
three sites. A rank increase gives an even trace-zero perturbation
annihilating all reports but changing Q. Small opposite displacements of
the uniform mixture are valid launches and also agree on the unpaired
strings. Even nonlinear decoding and adaptive subsets cannot remove
that ambiguity. Each adaptive branch is already a fixed-schedule string.

At site 3 the full four-read search uses 91 schedules. Dropping 42
of them also reduces the sum of score ranges from 1723.01 to 1605.04
for the minimum Euclidean norm solution on each set. Stack the
retained paired effects as rows of X. The reader solves
Xᵀs=Q in those coordinates and verifies every entry over the rationals.
The [test](test_local_total.py) replays the table against exponentiated
native generators on all twenty columns. This proves the minimum
horizon, and at that horizon the minimum maximum number of readings,
for sharp label histories of a single fixed holder. The number of
different schedules and statistical gain are upper bounds.

**2b.** This reconstructs a conserved action comparison in local counts.
It supplies no proper-time conversion, energy zero or gravitational
coupling.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.local_total` from RER.
