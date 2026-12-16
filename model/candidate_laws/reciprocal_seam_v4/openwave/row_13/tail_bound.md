# Can both sweep delays recognize a compact release?

**Both complex returns and all neutral sector probabilities can agree
exactly while the two gaps exceed 23 vacancies with certainty.**
The [two-delay test](phase_bands.md) excludes its stated control space.
A larger separated family passes it. Recording the **joint** neutral
answer with just the first delay distinguishes this new family at any
age on the same law.

[Receipt](tail_bound.json) · [Construction](tail_bound.py) ·
[Independent replay](test_tail_bound.py)

## 2a · The two releases

Use the [same holders and clock](phase_bands.md) on Level 202 r7904,
release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Park 1557807087 with an upper on N or lower on P. Use 456 mobile
seats from 1557807085 through 1557806862, incoming cut k=0 or −3 in
thirds respectively, fixed exterior, parked faces and every electric
write. Count aligned continuing records A…G including waits. These
are calculated follow-ups. F denotes one sweep with the earlier
common phase compensation for 446 cuts of square k².

On the original low pair X start all nine at 446…455. For each input
use its image under the isometry Y below as a separate controlled
preparation. On fresh copies through count 21 the latter gives three
ordered triples, two positives per triple with all three pair signs
even, at least 24 vacancies in each gap and 22 at either wall.
The original gives zero on this question by finite propagation.
Even one electric reading suffices for these two preparations.
Observers 1557806288 and 1557806240 at 140–141 compare the signed
cut from left to right, k on X and k−1 on Y. Require absolute
error below half a third. No earlier readout is made.

## 1 · A preparation matching two full matrices

Let W have six columns with supports in the receipt. C,L,U are
positive, lower and upper. Use the [joint even colour ray](tagged_open.md)
and the six separate last-rank placements. Put each U uniformly
on its listed sites. Expanding each rank through four sweeps in
**each** time direction leaves all nine intervals disjoint, with
the stated gaps. In this range motion factors into nine independent
turn sequences. For a rank at x with jump b in squared field, its
electric term is −bx/108 by summation by parts.

Assign the other charged ranks in order to lags j=1…7 N or 1…6 P.
On that rank's three listed sites take positive amplitudes with
squares proportional to Im(conj(zᵢ₋₂) zᵢ₋₁) cyclically, for isolated
return amplitudes zᵢ after j sweeps. The [interval check](tail_bound.py)
finds each normalized weight above .06 and no transfers between those
sites at that delay. Their weighted return is exactly zero. For each
lag compare two shifts of W within −4…4 differing by that lag. This
justifies factorization even for lag seven. Hence these translates
are orthogonal whenever the lag is covered.

Write c=(4,7,9,9,7,4) on N or (4,7,8,7,4) on P and
rⱼ=Σ cᵢ cᵢ₊ⱼ / Σ cᵢ² using zero extension. Let Tⱼ=X†FʲX.
Form the three-by-three block Gram matrix with upper diagonals
I,T₁/r₁,T₂/r₂. Integer leading minors on the [rounded input](phase_bands.json)
certify a margin above .01. Even .001 absolute complex error per
entry of T₁,T₂ costs less than .007 by row sums. Factor the exact
Gram into three column pairs. A unitary V on six dimensions sends
the first two pairs onto the next two since the overlapping Grams
agree. Write E for the first pair. Supply

    Y = Σᵢ cᵢ F^(i−4) W V^(−i) E / ‖c‖,    i starting at zero.

Negative powers only specify the launch. Each summand stays within
the verified cones through three further sweeps. Orthogonality
leaves Y†FʲY = rⱼ E†VʲE = Tⱼ for j=0,1,2. Thus both complex return
comparisons agree on every input including superpositions. Exact
agreement uses exact calibrated matrices. Using the rounded targets
instead transfers their errors directly.

## 2a · Keep the neutral answer with the fringe

Use the [neutral comparison](free_sector.md) K=B†B, B the mathematical
sum over removal of one U. K commutes with each visit. On D, the
span of the translates in Y, its compression is 2m times identity,
m=1 or 2 respectively. On N the upper occupies two sites. On P
the two supports have sizes one and three, so the squared norms
after one and two removals are 4 and 12. These numbers persist on
the span since the same charged factor cancels all cross terms
between distinct shifts, even after removal. At equal shifts the
sixth-dimensional label stays orthogonal on the last charge.
These are also the [original removal norms](neutral_decoder.md).
They fix all K probabilities. In particular

    ⟨(K−2m)²⟩ = s² = 892 N or 1784 P.

At any sweep boundary use a coherent bypass at quadrature giving
sign mean −Im⟨F⟩. On the output resolve the neutral sector and
multiply that sign by K−2m. This requires coherent routing, a
calibrated phase and the supplied collective analyzer. Take the
mean over **all** trials. The resulting score
J = −Im⟨(K−2m)F⟩ is invariant under free sweeps. On all of D it
vanishes since one extra shift still has the same cancellation.
On X it exceeds **.020 N or .045 P**. Shuffling the two answers
independently gives zero on both.

To calculate the signal, K−2m acting on X cancels inside the ten by
equal vacancy order. For each outward replacement of U by vacancy
it gives twice the original coefficient, as either of the two
remaining internal vacancies could be its source. Only the term
putting U at 445 can overlap the first sweep. C3 is the sole outward
turn and 444–445 has already acted. The fresh vacancy exchanges with
U with amplitude (1+i)/2. All other turns commute with the internal
erasure sum on the corresponding side of C3. Equivalently, propagate
the bra and ket to C3 on the closed ten. Both retain equal vacancy
order. Contracting the outward part of K−2m with the transfer gives
(1+i) times the closed-ten overlap restricted to U at 446 there.
The check also applies K explicitly on eleven places. Polarize the
four means on the two lines and their equal sums with phases 1 and i.
The smallest eigenvalues exceed .02055 and .04589. Allow .0001
total error per mean, amplified by less than four. These are
sensitivity requirements. The large score variance matters for
sampling.

For any pure free input x at a sweep boundary and unit y in D,
choose its phase for positive overlap. The score operator acting
on either vector has norm at most s by commutation. Thus
J(x) ≤ 2s‖x−y‖. For projection onto D the miss rate exceeds
1.1·10⁻⁷ N or 2.8·10⁻⁷ P by squaring the resulting overlap bound.
This weak ceiling covers mixtures too. It concerns only these
36 or 30 dimensions. A general spatial tail, preparation work,
irreversible escape, a binding threshold and rest masses remain
undetermined. No phase or sector score alone certifies localization.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.tail_bound`
from the repository root.
