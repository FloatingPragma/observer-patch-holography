# How many colours can carry the private signal across two gaps?

**Any four of the six positives suffice at the measured opening. No three
suffice.** The task is exact recovery of an arbitrary superposition of the
two supplied low lines, with a declared success bit. This concerns the
information left after separation. A force keeping the groups together
would be a different reading.

[Frequencies](colour_memory.json) · [Calculation](colour_memory.py) ·
[Tests](test_colour_memory.py)

## 2a · One terminal record

Use the [packed colour trial](packed_colour.md) on Level 202 radius 7,904,
release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Keep the same parked companion, faces, exterior and seven visits. Release
before A, with no preceding tag check or intermediate detector. At E26
including waits the nine [listed holders](colour_memory.json) on 443–445,
448–450 and 453–455 report the two-gap layout B. Resolve the stock word x
including uppers and lowers, keeping positive names private. Require two
positives per triple, the outermost places positive and charges in thirds
(−1,2,−1) on N or (2,2,−1) on P. The receiver learns x and which ranks
are lost. Loss is a trace over those colours, chosen using x alone. No
other register carries the names away. These are simulated follow-ups.

| Optimal successes per billion original attempts | N | P |
|---|---:|---:|
| Four retained, worst choice for each x | 31.499 | 38.284 |
| Also require the minimum idle price (16 N or 7 P) | 13.712 | 9.173 |
| Three retained, even the best choice for each x | 0 | 0 |

All 12 accepted words on each side individually permit recovery from
every four. The apparatus is allowed a calibrated **joint coherent filter**
on those colours. No earlier choice of partners is required. All rates
include failures. A separate three-even tag projection would leave only
[one colour vector](rank_meeting.md) per x and destroy the qubit.

## What the remaining holders can measure

For each x let Bₓ map the two input lines to the five-dimensional colour
singlet, including the amplitude for x. The evolution preserves this
space because it treats all positive names alike. For lost ranks i,j let
P₋ and P₊ project their pair onto odd and even exchange. Set
Hₛ = Bₓ† Pₛ Bₓ. The optimal rate is

    Σₓ min_{i<j} [λmin(H₋) + λmin(H₊)].

The four survivors can check both matrices on fresh copies. For each
[four-input probe](release_gap.md) measure their names in one common
basis. Let p be the rate of x and eₐᵦ the joint rate of x and equal names
at surviving ranks a,b. The odd rate is **3p − 2 Σ eₐᵦ**, summed over the
six surviving pairs. The even rate is the remainder. Indeed, on a singlet
each rank's five swaps sum to −I, so the six surviving swaps sum to
Sᵢⱼ − I. Each swap has joint mean 4eₐᵦ − p by common rotation invariance.
The [integer test](test_colour_memory.py) verifies the formula and both
loss channels on a spanning set of determinant products.

The pair's two rotation sectors have dimensions 3 and 6 with no repeated
copy. In a singlet each is maximally entangled with its conjugate among
the four survivors. After tracing the lost ranks, the survivors have
orthogonal sector flags and, within each, a maximally mixed factor times
a single map Mₛ on the private input, with Mₛ†Mₛ = Hₛ. The factor can be
discarded. The [heralded inverse](move_memory.md) √λmin(Hₛ) Mₛ⁺ on
the multiplicity register attains the formula. Any successful Kraus map
must act as a scalar on every qubit, so the weakest input bounds each
flag separately. A zero eigenvalue gives no success in that flag.

**Why three fail.** Each triple decomposes as 1 ⊕ 8 ⊕ 8 ⊕ 10.
Only 1 and 8 have conjugates on the other triple. The determinant branch
has rank one. In the octet branch the two multiplicities on the retained
side have dimension two in total after discarding the mixed rotation
factor. Tracing the lost multiplicity gives two 2-by-2 Kraus maps. A
nonzero successful decoder must be invertible on this qubit, so both
maps must be proportional. Thus the lost multiplicity must be fixed.

Project Bₓ to the octet by I plus one third of the three retained swaps
summed together. Concatenate its six permutations on the **retained**
triple, dividing by √6. A fixed lost multiplicity would give rank at
most two. The smallest third singular value over 20 triples and all x
is .00002011755 N and .00002537193 P. Fixing the lost triple to the
octet with its first pair even instead makes the test blind and permits
that triple's complement to carry a qubit. Approximate decoding or
recovery with information from the lost names is outside this test.

## What can be inferred

The local equality rates determine recoverability **in the singlet
evolution with no hidden record**. They do not certify a physical decoder.
To test one directly, choose privately among the six Pauli eigenstates
as in [the moving trial](move_memory.md), then disclose the basis after
success and check the decoded sign. The ideal success is always right.
Even allowing aborts, measuring the input and preparing a replacement
cannot beat 2/3 correct among successes. For each measurement outcome
the posterior mean Bloch vector is the normalized effect's Bloch vector
divided by three, by the six-axis average.

At **any** separately chosen free stop, if the entire layout and field
registers remain coherent, erasing just one ordered positive colour
always allows exact recovery. The lost rotation factor is I/3 for every
input and the other five hold its conjugate with the full logical
multiplicity. This statement permits undoing a known flight on the
decoded data. It supplies neither a localized receiver nor the motion
and spatial contrast of [OW-04](../row_04/SCOPE.md). The E26 test instead
discards the layout coherence. It gives no permanent individual tags,
binding work, confinement or ordering of masses for OW-13–15.

## Resolution

The receipt lists layout and odd rates in units of 10⁻¹⁵, with words
1 positive, 4 upper, 5 lower. Allow 10⁻¹¹ per reconstructed branch
probability, hence 4×10⁻¹¹ per minimum and 8×10⁻¹¹ per word. Absolute
error ε on the raw p and each e costs at most 15ε per branch. After
subtracting those numerical allowances, subtract √2 × 10⁻⁵ from the
square root of the rate before squaring. For any assignment of lost
pairs the vector of smallest singular values changes in norm by at most
the Frobenius error of both columns, since the projected branches are
orthogonal. Minimizing over assignments preserves this bound. For the
three-colour test the normalized permutation stack is a contraction, so
the [launch operator error](free_pair_gap.md#numerical-scope) 10⁻⁵ and
a further 10⁻⁹ for numerical propagation suffice. These are within-sector
sensitivity requirements. The first two rows remain above 25 and 10 N,
32 and 6 P per billion. No sampling precision or laboratory recovery at
those rates is claimed.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.colour_memory"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_colour_memory"
~~~
