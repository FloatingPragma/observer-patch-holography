# Can a common log energy repair the face score?

**2a · No fixed weighting passes the five equal-energy controls**, even
with a free multiplier on the total principal log energy. For a
nonnegative multiplier, at least one tested entropy slope misses by
**3 ln 2 / 23 nats** or more per unit probability transfer.

[Calculation](q_mixed.py) · [Exact bounds](q_mixed.json) ·
[Independent curl check](test_q_mixed.py)

Use settings I–V of the [Level 202 Q comparison](q_weights.md) on
release `20261203-electric-seams-v1` (manifest digest in the receipt).
A through D close the material readings sharply. With charges held,
the face teams record the signed electric profiles from handoff through
three free writes on matched copies. Q's first answer distinguishes
AC and BD and groups AD with BC. Starting at equal word probabilities,
the entropy derivatives on the three probability directions

    A = AD − BC,   B = AC − BD,   T = (AC + BD − AD − BC)/2

are 0, 0 and ln 2 nats. The test uses the supplied four-word
preparations allowing A and B separately. The original balanced
family by itself samples only T.

Test the slope of the expected score

    Σ_f k_f U_f + β Hlog/χ + constant per setting.

U contains the measured centred-generator face energies after one
write, in units χ/81. All k_f and β are fixed across settings. Each
word has total centred energy 24χ, so replacing Hlog by its excess
above that total gives the same slopes. Use the [principal oscillator
generator](q_generator.md) with unchanged static price. Its value
divided by χ is E₀ᵀ f(D) E₀. The four electric profiles give the
moments through order six via the free recurrence. Since 0 ≤ D ≤ 4I/3,
the tail of the positive integral series is at most half its sixth
term. This bounds the prediction without a choice of distant modes.

In order AⅠ, BⅠ, …, AⅤ, BⅤ, TⅠ the two combinations

    P = (2,−1,−4,−1,−2,1,−3,0,6,0,3)
    N = (1,−1,−2,0,0,−2,1,3,0,0,0)

annihilate every measured face column exactly. Their entropy targets
are 3 ln 2 and zero. Applied to Hlog/χ the respective intervals lie
strictly inside (−.020169,−.014351) and (−.006763,−.004158).
For β ≥ 0 the P prediction is nonpositive and the sum of absolute
coefficients is 23, proving the stated gap. For β < 0 use P−5N.
Its log contrast exceeds .000621, its target stays 3 ln 2 and its
absolute coefficients sum to 59. A miss of at least **3 ln 2 / 59**
therefore survives even arbitrary signed rescaling.

**2b · Limit.** These are bounds for exact simulated readings. Errors
in local data require propagation through the proposed weights.
The records constrain this fixed score, leaving other stress profiles
and background field subtractions open. An independent choice of
physical generator, region and proper clock remains necessary.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_mixed`
from the repository root.
