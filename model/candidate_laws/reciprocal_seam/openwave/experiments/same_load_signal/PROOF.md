# Which phase can leave the sender?

## Two sharp alternatives

Use the [native strict instrument](../../row_23/pair_response/measure.py)
on links 1–3, 10–11 and 25–66 with the double at the first owner and
the vacancy at the second. Absorb the relative minus into the word basis.
With both private coins a fresh repair gives equal amplitudes for
unchanged (0) and moved (1). In these words the two end loads are 1 and
1. The negative charge stays or crosses, respectively. The first owner's
outward flux change at launch is 0 or 3 in thirds, the second owner's its
negative. The sign of a contrast means which of these two arms is taken
relative to their mean. No negative launch of three thirds at the first
owner is assumed.

The [address identity](../../row_23/released_onset/PROOF.md) and
[224 quiet and eight swap checks](../../row_23/released_onset/controls.py)
keep each word fixed without a booked exchange. Write A for sender, B
for receiver, T for the third pair, R for a private retained pointer.
For B measure the relative fringe z from return probabilities
`2p(blank|1)−1 − i[p(blank|+i)−p(blank|−i)]`. Here the setting
multiplies the moved word. The real component is the X mean and the
imaginary component the Y mean. The Z reading gives +1 on unchanged,
−1 on moved. The [released counts](../../row_23/released_onset/records.json)
carry these three blank probabilities for every setting of the other
two words on fresh identical copies. In particular the ratio of the
two fringes at B agrees with

    z₁/z₀ = exp(−i Σₘ Eᵐ / 18).

Eᵐ is B's signed seam reading in response to A's sharp charge increment,
from release through the reading just before B's comparison. This uses
the chosen local electric phase. The [test](test_pointer.py) compares
the signed pulse and phase, including a false orientation. The earliest
nonzero responses on the three links of the table occur at counts 1,
2 and 2. The merged face step can span several enrolled links. No light
speed or physical distance is inferred from the hop column.

At B the two equal-prior conditional qubits have the same Z populations.
The difference of the two density matrices has eigenvalues
±|z₀−z₁|/2. Thus the best single-copy probability of guessing the label
with any test on this dressed qubit is (1+|z₀−z₁|/2)/2. The two calibrated
axes achieve (1+max(|Re c|,|Im c|))/2 with c=(z₀−z₁)/2.
Averaging over T precedes taking absolute values unless the result of T
can be used for decoding. Distinguishing those labels alone would also
work with a classical sender.

## Why the terminal bit matters

Let the sender write A's location coherently into an initially blank
private pointer R. This correlates two orthogonal location words with
the pointer. It does not duplicate arbitrary superpositions. No remote
preparation depends on that pointer. In the basis that includes the
charge displacement on each seam, let g(x,y) be the overlap of the
unread field for two word triples x and y, including their relative
phase. The free evolution preserves each charge word. Tracing A
therefore kills every term with distinct values of its bit. Whatever
phase can be put between the two sender labels, no instrument on B,
T or the exterior field alone can recover it. For opposite input phases
the best guessing probability there is 1/2. An unreported complete
terminal operation on A leaves these statistics unchanged.

The registered [c1 analyzer](../../../SPEC.md#declared-construction)
has two input columns on the encoded words. In the blank, unchanged
and moved output order they are

    (1/√2,  1/2, −1/2),     (1/√2, −1/2,  1/2).

For either diagonal term, the three weights are 1/2, 1/4, 1/4. For
the cross terms they are 1/2, −1/4, −1/4. After the terminal return,
multiply any X or Y reading of R by +1 on blank and −1 on either
nonblank. Do nothing to a Z reading. This accounts for all three
outputs with one reported bit. It restores the cross terms exactly.
Thus at fixed T=t the corrected joint pointer and receiver comparison
is that of the four words (a,b), with matrix entries

    ρ[(a,b),(a′,b′)] = g((a,b,t),(a′,b′,t))/4.

The labels in g are permuted into their physical contact order.
An unread T gives the mean over its two orthogonal words. Copying the
sender label to an uncontrolled record kills the same cross terms as
dropping the terminal bit. These operations give the same joint
probabilities when that bit is hidden, even including the pointer.

## Two calibrations and one further comparison

Choose signed equatorial axes P at A and Q at B to make the two
contrasts positive. Use the larger absolute X or Y component, breaking
ties in favour of X. For the retained pointer and B compare

    S = P ⊗ Z,     T′ = Z ⊗ Q.

Measuring S gives the contrast c in the direction B to A, on axis P.
Measuring T′ gives the A to B contrast on axis Q. This follows by
putting b=b′ or a=a′ in the preceding matrix. Their signs commute
because the local axes anticommute at each end. Their joint positive
projector (I+S)(I+T′)/4 has trace one and each local reduction I/2,
so the target is maximally entangled. The overlap F is therefore

    F = (1 + ⟨S⟩ + ⟨T′⟩ + ⟨ST′⟩)/4 ≥ (⟨S⟩ + ⟨T′⟩)/2.

The omitted weight is precisely the joint negative probability.
The third reading compares the complementary equatorial axes, with
an extra minus for unlike axes. The sender's correction can equally
be made on B by the Q operation, which flips S and ST′ while preserving
T′. Only a comparison of recorded signs is needed. An announced third
bit permits a different Bell basis in each group. Each group counts
equally, with no cut on its success.

For a product preparation the three correlations are products of
components of two local Bloch vectors in orthogonal signed frames.
Their sum cannot exceed one by Cauchy–Schwarz. Mixtures and any
classically controlled read-and-prepare channel acting on the input
obey F ≤ 1/2. [Lean](Pointer.lean) checks the scalar erasure,
two-sign bound and product inequality. The physical instrument and
field evolution enter separately. This witness assumes the two
calibrated quantum readers and a private R. It is no device-independent
Bell test. It cannot distinguish direct coherent mediation from assisted
transfer that uses resources in the shared field. Its object is the
encoded location qubit with a terminal classical report. It supplies no
identification of a transported stock.

## Independent calculation and precision

[The pointer simulation](pointer.py) forms the field histories with
Collider and resolves all three c1 ports. Its records list the survey
index, count, sender index, receiver index and one or two banks. Each
bank has coherent and dephased trials in that order, with settings S,
T′, ST′, then axes for the three sender outcomes, two pointer outcomes
and two or three receiver outcomes. A setting of ±1 in the [summary](comparison.json)
denotes signed X and ±2 denotes signed Y. Sharp-success columns give
the reader on the first and second contact respectively.

[An independent calculation](test_pointer.py) uses the two-wait
[visibility calibration](../visibility_calibration/README.md).
With Xₙ the loss matrix and Fₙ the phase matrix there, insert

    g(x,y) = exp[−(x−y)ᵀXₙ(x−y) − i(xᵀFₙx − yᵀFₙy)]

directly in the projector. All 35 comparisons agree within 8 × 10⁻⁹.
This shares the c4 and c5 hypotheses. The integer probabilities are
rounded to 10⁻¹². Each contrast from a signed sum over at most 18
outcomes has rounding error at most 9 × 10⁻¹². The three combined
contrasts contribute less than 7 × 10⁻¹² to F, before rounding the
displayed result. This bound concerns digitization. Floating-point
replay and the independent prediction are consistency checks.
No finite-shot or laboratory uncertainty is assigned.
