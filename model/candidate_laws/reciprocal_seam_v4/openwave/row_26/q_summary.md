# Can one fixed summary retain all three entropy slopes?

**The best worst error is ln(2/√3), about .143841 nats per unit
agreement probability.** Of 4,140 deterministic reports, eleven attain
this error. Only the ordinary total among those eleven preserves the
total charge reading. Resolving that total by orthogonal projectors
on the same eight-dimensional register cannot improve the bound.

[Apparatus](q_union.md) · [Exact products and winners](q_summary.json) ·
[Enumeration](q_summary.py) · [Native controls](test_q_summary.py)

## 2a · One common question

On the [same three contacts](q_union.py) AJ, DL, BC compare the three
held lower indicators at A,D,B after the first matched visit. Use
fresh copies, the same exterior and all eight sharp results. A word
of weight n has charge 3−4n in thirds on this side. These are simulated
follow-ups. Freeze one function of the three bits before revealing
which pair of bits was varied. No other records enter its entropy.

Vary AD, AB or DB agreement p separately, keeping signs fair and the
third bit independent. Each agreeing word has probability p/4 and
each other word (1−p)/4. The exchange on every pair is balanced.
Starting with lowers A,D,B, add the component reversing the selected
two pairs with amplitudes cos θ and −sin θ respectively. Then
p = (1+sin 2θ)/2. The tests replay θ = ±π/12 on all three choices.
A relative factor i instead gives p = ½ throughout. This is a phase
control for the sharp probabilities.

The target +ln 2 on each axis is the slope of the corresponding
two-bit count entropy at p = ½. Keeping that count and the third bit
works for the selected axis, but gives zero on the other two.

## All deterministic bins

Let σ be +1 on agreement and −1 otherwise for the chosen pair.
At the uniform reference a bin B has probability |B|/8 and
derivative Σ_B σ/4. Thus

    R = exp(4 H′) = ∏_B |B|^(−Σ_B σ).

The constant log 8 cancels. Enumerate partitions up to relabeling,
each time choosing the bin containing the least remaining word. For
the three products minimize max(R/16,16/R) across all axes. Exact
rational arithmetic gives **16/9**. All minimizers have three products
equal to 9. One separates the two extreme words as a single bin from
the six middle words. The other ten give 000 and 111 their own bins
and divide the middle words into two unordered triples. Of the 25
charge-preserving partitions, only the four counts attain the optimum.

## Projective refinement and a failure control

Consider any fixed projective readout on the three-bit register
recording total n. Every projector lies within one count. On sharp
inputs the sum of the three probability derivatives is the diagonal
operator with entries 3/4 on the extremes and −1/4 on all middle
words. The extremes have rank one. A middle projector of rank r has
blank probability r/8 and summed derivative −r/4, regardless of basis.
Consequently

    Σ_axes H′ = (1/4) Σ_middle projectors r ln r ≤ (6/4) ln 3.

At least one slope is at most (ln 3)/2. Count alone saturates all
three. This also holds for the reduced side when the opposing records
distinguish all eight complements orthogonally. A joint coherent
measurement accessing both orders or erasing the opposing record
needs its own phase calculation.

**The restriction to the given register matters.** Record the count
and add a fresh uniform label with four choices on an extreme count
or three otherwise. The probability of an extreme changes at rate ½
on every axis. The added slope is ln(4/3)/2, so all three targets are
met exactly. The extra randomness is supplied. These results constrain
one proposed entropy of the records. They establish no physical
volume, area or gravitational response.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_summary`
from RER.
