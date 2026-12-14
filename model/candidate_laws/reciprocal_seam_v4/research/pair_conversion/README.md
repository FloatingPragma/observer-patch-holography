# Can reversible pair conversion give a travelling charge a rest reading?

**An occupied station suppresses a local energy lowering of 0.7749202 to
0.7749203 radians per matched count.** The same gap occurs with a neutral
occupant. Halving the conversion rate changes it to 0.3827698 to 0.3827703
while leaving the charge arrival law invariant. These comparisons separate
the price of blocking the station from the cost of moving through it.
They supply no electron mass.

[Contact](contact.py) · [Reader](meter.py) · [Explicit paths](path.py) ·
[Work comparison](work.py) · [Scalar identities](Reading.lean) ·
[Detector tests](test_conversion.py) · [One cell](test_cell.py)

This finite alternative changes the [v4 design](../../SPEC.md).
It uses no archive, catalogue, target mass or laboratory unit. The inputs
are declared preparations on small paths. The original candidate and its
scorecard have their own domain.

## Which changes could a detector see?

A and B each have a root and a leaf. C, when used, has the same equipment.
Each counts its own continuing records from a matched release, including
waits. On fresh copies they compare terminal occupations and opposite
readings of the same electric link. A reports a success when all participating
holders report vacancies. Every other outcome counts as a failure.

Extend the five single labels by their conjugates. A signed index j has
charge qⱼ in thirds, with q = (1,1,1,0,−3) on the original labels and
q₋ⱼ = −qⱼ. The two neutral labels are distinct. Zero is vacant. For each
pair of endpoints use the coherent comparison

    b = |0,0,F⟩
    p = Σ_{j ≠ 0} |j,−j,F+qⱼ⟩ / √10
    X = |b⟩⟨p| + |p⟩⟨b| .

F is the initial signed reading from left to right. Each term preserves
charge minus the outward reading at both endpoints. On a path the field
on each forward link is its background plus the sum of charges to its
left. A leaf link points away from the root and reads minus the leaf
charge. Conjugating every label and reversing every field preserves
the generator. This checks an electric symmetry on this alphabet.
The extension requires an implementation of the conjugate representation
on the full OPH carrier.

A supplied pulse exp(i g X), g = π/4, between the roots of A and B prepares
equal weights of blank and pair. During t counts the roots hold their
positions. Zero, one or both side contacts between root and leaf use

    h = diag(qⱼ²/108) − g X

in the neutral basis b and the ten pair words with zero background.
All links pay their electric price f²/108. A lone occupied root with
empty leaf blocks X and pays zero side price. The conversion and
exposure schedule are choices. The two coefficients come from
[v4](../../dynamics.py). There is no price proportional to the number
of singles. Source and analyser pulses are booked separately from the
exposure. Their full apparatus costs are unspecified.

### Interfere the alternatives

Just before the inverse pulse apply a phase 1, i, −1 or −i to the
central blank and a sign + or − to one selected central pair j.
These are coherent settings on the two roots. A prematurely copied
which-arm record removes the interference. Let P(s,r) be the all-empty
probability on a fresh trial at sign s and phase r. For each sign take

    D(s) = P(s,1) − P(s,−1) + i[P(s,i) − P(s,−i)] .
    zₙ(t) = 5 [D(+) − D(−)] .

Let a(t) = ⟨b|exp(−ith)|b⟩ and n be the number of enabled side contacts.
The returning blank contributes r a(t)ⁿ/2. Each oriented pair
contributes a phase divided by 20. The sign difference selects one
of them, so

    zₙ(t) = conjugate(a(t))ⁿ exp(−it [d(F+qⱼ) − d(F)]) ,

where d prices the central link. With the sides off, repeat with
background F+qⱼ and label −j. The two readings multiply to one for any
common d. This cancellation uses two exterior preparations. The tests
include a fourth-power price. An extra controller cost δ per occupied
count changes the product to exp(−2itδ). A phase proportional to net
charge cancels identically on this neutral source. It cannot resolve
two independent individual prices.

Multiplying z₁ by the conjugate of z₀ removes the central price including
any common controller phase. The result measures the change due to the
side contact. An extra work term conditional on enabling the side could
imitate a shift in that comparison.

## Recover the lowest line

The blank couples to three uniform groups of side words with field prices
0, 1/108 and 9/108 and multiplicities 2, 6 and 2. Orthogonal combinations
in these groups have nonnegative prices and zero blank amplitude. The
four-dimensional restriction has norm at most g + 9/108 < π/2. The
negative line is unique. Eliminating the three occupied amplitudes gives
its magnitude x as the positive solution of

    x = g² [ 1/(5x) + 3/(5(x+1/108)) + 1/(5(x+9/108)) ] .

The right side decreases from infinity to zero. This supplies an
independent check on a detector that takes no generator coefficients.

Write m(t) = z₁(t) conjugate(z₀(t)), with m(−t) = conjugate(m(t)).
Use delays 0, 27, 54 and 81. The spacing was selected for numerical
conditioning. Compare all delay differences d = delayⱼ − delayᵢ
and one additional count in either direction. On those eleven
nonnegative stops form

    Gᵢⱼ = m(d)
    Sᵢⱼ = [m(d+1) − m(d−1)] / (2i) .

For m(t) = Σ wₗ exp(i Eₗ t), the columns with entries
√wₗ exp(i Eₗ delayⱼ) have Gram matrix G. Inserting diag(sin Eₗ)
gives S. Positive definite G proves these columns span all four
directions. The eigenvalues of S relative to G therefore give all four
sines. The known branch permits inversion. For a G-normalized
eigenvector v the line weight is |(v† G)₀|².

Allow 10⁻¹⁰ absolute error per calculated binary probability. A sign
difference gives at most 20√2 times that error in z. The product error
is bounded by 60 times the input error plus 10⁻¹² for arithmetic.
Call this bound ε. Each matrix changes in norm by at most 4ε. For
|y| ≤ 1 a positive minimum eigenvalue of S−yG above 8ε puts y below the
lowest sine. A negative one below −8ε puts y above it. The reader
rejects an unresolved Gram matrix, including the same test with a
10⁻⁶ allowance. These numerical bounds concern calculated probabilities.
They supply no laboratory sampling or clock errors.

## Does the line predict other records?

At counts 2, 8, 19, 51 and 102 the measured lines and weights predict
z₂ from a separate idle trial. The direct calculation on the combined
words agrees to 10⁻¹⁰ for the computed inputs. At count 8 the real and
imaginary parts are .883491 and −.467727. Halving only the side gain
changes them to .860291 and −.460748. Keeping a permanent arm record
makes the reader reject the trial.

For a motion test park the partner at A and enable the link B–C with
initial field −1. A–B starts at zero. Give all three roots a side
contact. Add g(I−S) on B–C, where S exchanges whole stations including
leaves with the associated electric changes. This four-holder
operation is an extra primitive. The identical local side terms commute
in sum with S. They also commute with the trunk price since the
conversion has zero net charge at each station. Thus the neutral side
amplitude follows the vacancy while the occupied station travels.

In the selected term j = −5 the negative charge starts at B with
unconditional probability 1/20. At count two C receives it with
probability .0499843659. For the complete interference record multiply
the two-side prediction by |a(t)|² for the spectator station and the
[v4](../../dynamics.py) return amplitude at B relative to the idle
B–C field phase. The [explicit calculation](test_conversion.py)
checks both readings on 1,551 words including the missed arrivals.
The arrival law is independent of the side gain, including zero.
The frequency of blocking can vary without changing this motion.

### What survives from the five-input comparison?

In the [one-cell test](../../CELL.md) encode a single as (j,0) and a
vacancy as a blank station evolved for the same count. Exchanging these
two stations commutes with their summed internal generator. Thus each
registered arrival and stay amplitude multiplies the same neutral
wave carried by the vacancy. The [column test](test_cell.py) checks
all five inputs with the original four held stocks and their link
phases after one and two counts. Linearity includes external references.

This agreement requires a station reader. At two counts an observer
who asks whether just the root of a neutral station is vacant obtains
probability .00019991. Exchanging the roots alone instead of the
stations reduces the two-count probability of complete transfer
from above .997 to below .323 on every input. An untouched bare
receiver therefore cannot be assumed to read the same code. A full
carrier, port and record comparison is absent.

## What work does the preparation cost?

Use three supplied coherent comparisons on the blank side contact.
For each of the three higher measured frequencies E compare evolution
for 27 counts with a held reference having phase exp(−27iE). The two
sign operators are (exp(−27ih) ± exp(−27iE) I)/2. They commute with h,
and summing over both outcomes preserves its mean. The three minus
answers select the lowest line by cancelling the other three. All
eight records enter the [work check](test_work.py).

On retained copies read the squared electric field and the signs of X
in separate banks. The means in radians per count are .00988962 in
the field and −.78480987 in conversion. They independently reproduce
the inferred gap with opposite sign. Two independently prepared
stations pass both filters with probability .02586282. Before selection
the mean side price is zero.

On the selected copies ask each station whether it is blank. The
projection removes the coherence between the blank and occupied
words, raising the summed mean by 1.56961973. When both report blank,
probability .25642178 given selection, apply a full central conversion
exp(2igX) with zero initial field. The ten outcomes give a mean field
price of 1/45 on that branch. Including refusals raises the mean by
another .00569826. The total 1.57531799 differs from twice the gap.
The calculation prices changes of the specified generator. It supplies
no independent energy reservoir, spatial spin, fermionic exchange,
absolute mass scale or electron identification.

## Replay

From the repository root with the [model dependencies](../../../../requirements.txt)
installed, the first command prints the binary reports and decoded
values. The second runs the word calculation and the controls.

    m=model.candidate_laws.reciprocal_seam_v4.research.pair_conversion
    python -B -W error -m "$m"
    python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
    lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/pair_conversion/Reading.lean
