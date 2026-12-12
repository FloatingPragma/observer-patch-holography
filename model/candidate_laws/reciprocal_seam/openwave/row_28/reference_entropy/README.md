# How much can observers certify about a stock before it moves?

The [quiet field on two faces](../passive_field/README.md) carries ordinary quantum entropy. Its largest eigenvalue excludes a nontrivial exactly mixed factor on that conditional sector.

For [undriven births across a camera cut](undriven/README.md) either side can read all 412 bits on the calibrated register. The [colour cancellation test](crossing/fusion/README.md) concerns a different preparation where a stock has crossed by appointment.

[A booked transfer across the receiving owner’s boundary](crossing/README.md) leaves a colour pair entangled even with the link unread. The edge interpretation is a separate physical premise.

**The corrected returns certify a five-dimensional opening with a
held reference.** On the conditional detector model below, the
mean opening has overlap greater than **0.9628** with the calibrated
maximally entangled pair. The stock alone has quantum entropy above
**1.4967 nats**. The two registers together have entropy below
**0.2772 nats**. Even after recording whether it belongs to the
colour or weak block and excluding the uncertainty in that label,
more than **0.8036 nats** remain. These are one-sided 99% bounds from
one contrast on the Level 202 simulated counts.

This is a comparison of the stock with its held partner **before**
the booked movement. No heat distribution, pixel area or unknown
horizon size enters. The placement of the physical cut still matters.
At the exact calibrated opening the stock alone has entropy log 5
and the pair together has entropy zero.

[Recorded bounds](record.json) · [Reconstruction](measure.py) ·
[Independent checks](test_reference.py) · [Earlier sector comparison](../edge_sectors/README.md)

## The opening and the counts

Use the [booked detector](../../../coupled/ELECTRIC_READERS.md#joint-signed-detector-response)
of original held singles on release `20261203-electric-seams-v1`.
The source holds a five-level partner, sends its stock across its
booked gateway and compares the return with that partner. The
receiver corrects for its chart after the signed pulse. The analysis
uses only the corrected bits. Sources pool 1,838,235 comparisons on
chart 30 and 574,180 on chart 31 of the
[radius-7904 reporting core](../../../runs/level202-r7904/signed-detector-summary.json).
The replay checks the manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`,
the source row digest recorded in the manifest and the deposited count
file. The [counter](../../../coupled/electric_counts.py) defines the
selection.

Assume within each chart a common opening ensemble independent of
pulse, sign and detector choice. The following calculation allows an
arbitrary joint density on the two five-level registers. Trust the
calibrated pulses, pointer effects and separation of unequal electric
writes on the exchange link. Other records must leave this measurement
channel unchanged. In particular an initial coherent flux reference
erasing the charge tags needs its own test. These assumptions describe
how to read the archived comparison. The [production kernel](../../../coupled/coupled_run.cpp#L246-L254)
draws its bits from a table already calibrated with the maximally
entangled preparation. The bound shows that the detector distinguishes
alternatives in that channel. It does not establish an autonomous
preparation mechanism.

## A single contrast

Write C and W for the vectorized identity matrices on colour and weak
levels, embedded in the joint 5 by 5 space. Their squared lengths are
3 and 2. Write I=C+W and Φ=I/√5. A corrected positive turn on port k
uses rank-one projectors P,Q and phase z=exp(iπ/6),

    U = [1+(z−1)P] ⊕ [1+(conj z−1)Q].

The opposite sign takes the adjoint. For each electric shift f retain
only entries Uᵢⱼ with charge difference f, giving U_f. The measured
stock channel sums the outputs of U_f ⊗ 1 over the unread f. For a
Hermitian detector blade B, the plus effect minus half the identity is

    T(B) = i (|B⟩⟨I| − |I⟩⟨B|) / 10.

Use the linear combination of measured blades giving
B=(P+a 1₃) ⊕ 0, with a=(7−√3)/(3+√3). An identity shift drops
out of T, so the traceless blades suffice. This combination uses no
weak off-diagonal effects. Average the positive-minus-negative
probability differences over the twelve ports, calling the result D.

**Why this particular combination?** Pull each effect back to the
opening by the channel. Nonzero shifts have only weak entries and
give zero between the colour and weak blocks of T. For shift zero
put p=vec(P), q=vec(diag Q). The two vectors in the positive-turn
effect pull back to

    I' = C + W + (conj z−1)p + (z−1)q,
    B' = p + a C + (1+a)(conj z−1)p.

The [exact projector calculation](../../../coupled/joint_structure.py)
gives the same port permutation on both charts. The replay checks
in the cyclotomic field that the port means of p, q and |p⟩⟨q|
are C/3, W/2 and |C⟩⟨W|/6. Expanding the signed difference gives
the operator for D,

    10 M = (2/3)|C⟩⟨C| − 2 mean |p⟩⟨p|
           + b (|C⟩⟨W| + |W⟩⟨C|),
    b = [1 + (1+a)√3 + 3a]/6.

Requiring I to be an eigenvector gives b=4/3, fixing a before any
statistical optimization. Indeed 10 M sends C to (4/3)C + 4W and
W to (8/3)C. Its two eigenvalues there are 4 and −8/3. On the
orthogonal complement only the nonpositive term remains. Thus for
any admitted opening ρ,

    D = tr(Mρ) ≤ (2/5) F,       F = ⟨Φ|ρ|Φ⟩ ≤ 1.

At D=2/5 the opening is fixed exactly. A mixture removing only the
coherence between C and W preserves every sharp joint level reading
but gives D=0.08. Reversing the relative sign gives D=−0.24. The
tests independently reconstruct the full 25-dimensional operator
through all electric shifts and check these controls.

## What follows from the finite counts?

Within each chart take the measured fraction at each setting. Give
the two chart scores their respective shares of all trials. Thus ρ
is the same weighted average of the two opening ensembles. Conditional
on enrollments and independent Born draws with the stated means, a
weighted Hoeffding bound uses V=Σ w²/n where w is each signed
coefficient and n its setting count. The reconstructed score is
0.40816074, V < 0.000230550. Its excess over the exact ceiling is
within sampling error. Subtract √(V log(100)/2) < 0.023041 for
a one-sided 99% lower limit. This retrospective calculation gives
F > 0.9628 for that fixed comparison. There is no claim about other
openings or systematic apparatus errors.

A pure pair of Schmidt rank r has F ≤ r/5 by the trace inequality
for its r singular values. The same bound survives mixtures. Even
a mixture of rank-four pairs is therefore excluded.

Let λᵢ be the eigenvalues of the stock alone, σ. Measure both registers
in the stock eigenbasis and its conjugate. The squared overlap F is
at most (Σ √λᵢ)²/5 by positivity of the coincident-outcome submatrix.
For 0 ≤ x ≤ 5,

    x log x − x + 1 ≤ 3(√x−1)².

With u=√x the derivative of the difference right minus left is
6(u−1)−4u log u. It increases to √e then decreases, vanishes at 1
and is positive at √5. Hence the minimum is zero at 1. Sum this
inequality at x=5λᵢ and divide by five. It gives

    log 5 − S(σ) ≤ 6(1−√F).

For the two registers together, dephase in a basis containing Φ.
The first probability is F. Spreading the remainder evenly over the
other 24 states gives an upper bound
−F log F − (1−F) log((1−F)/24), decreasing above F=1/25.
Thus the stock entropy exceeds the joint entropy by **over 1.2196
nats**. This bound rules out a separable opening, since conditional
entropy is nonnegative on mixtures of products. By the entropy triangle
inequality the held partner alone also carries at least this much entropy.

Let p be the probability of colour. Deleting cross-block coherence
is an equal mixture of two unitary conjugations and cannot lower the
entropy. Its entropy is the binary label entropy plus the average
entropy inside the two normalized blocks. Subtracting at most log 2
gives the within-block lower limit. Separately, projection onto the
colour and weak levels gives
√F ≤ √(3p/5) + √(2(1−p)/5). At p ≤ 2/5 its square is at most
0.96. Thus p > 2/5 and **p log 3 + (1−p) log 2 > 0.85533 nats**.

## Which entropy prices a shared cut?

The [quantum-region calculation](../../row_26/vacuum_release/retarded/cold/region/QUANTUM.md)
shows why uncertainty in one set of reports cannot replace the
regional quantum entropy. Here the signed contrasts detect coherence
that sharp levels miss. The [finite edge theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L25-L103)
assigns Σ p log d to maximally mixed edge factors in central sectors,
with the label entropy assigned to the bulk. At the ideal opening
the two stock blocks are exactly maximally mixed and that candidate
term is (3 log 3 + 2 log 2)/5. At finite resolution the log-dimension
and within-block bounds are distinct.

Counting this term as physical area requires a region with the stock
on one side and its held partner on the other, those blocks as the
edge factors and a rule for all other cells and shared boundaries.
The release holds the two registers at one home before the exchange.
Moving the partner across an abstract partition changes the entropy
without changing the detector counts. The booked sample also selects
original singles. No multiplication by the sphere size is warranted.
The [area-to-entropy calibration](https://github.com/FloatingPragma/observer-patch-holography/blob/887758b1f6446f92f2299e6b586d7b4c17691cf9/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4921-L4936)
and the identity of the physical surface remain open.

Run from the RER root with the research environment.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/reference_entropy
m=model.candidate_laws.reciprocal_seam.openwave.row_28.reference_entropy
python3 -B -m "$m.measure" | diff - "$d/record.json"
python3 -B -m pytest -p no:cacheprovider -q "$d"
~~~
