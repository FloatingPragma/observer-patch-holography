# Three local turns generate twelve response directions

**1 · Reversible controls and 2a · Conditional sign probabilities.** In [Unison Weave](law.py) follow one retained hand through contacts ordered by its home. Given the comparator differences, an observer can predict the probability of the next triggered sign. Which changes of these differences can a sign detect? This calculation on the law establishes the available directions on coherent intervals. It uses no observed frequency estimates. See [the measurement plan](PLAN.md) for the comparisons on settled spheres. The final OPH law remains open.

* Any three distinct generators from this menu suffice. Four coherent writes can already give an open set of reversible endpoints. One write has three scalar settings.
* The generated group implements all 60 proper cell turns. The actual contact schedule uses one face. A generic turn changes that schedule.
* The two ends of a seam receive opposite angles. Even with this constraint every single home has the full local response in the supported family. There is a collective determinant constraint.
* A faithful finite-dimensional unitary realization of this current needs at least five levels. Cross-block coherence exposes the central direction. [The probability-kernel test](HANKEL.md) asks separately what memory the sign probabilities require.

## The exact local calculation

Use the [port matrices](../chime/ports.py) in [the gauge paper](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L504). For unit axes \(n_p,m_p\) in the ordinary and twisted frames set
\[
 P_p=(I-n_p n_p^T-i[n_p\times])/2,\quad
 Q_p=(I+m_p\cdot\sigma)/2,\quad H_p=P_p\oplus(-Q_p).
\]
Each summand before its sign is a rank-one projector. Write \(X_p=iH_p\) and \(U_p(t)=\exp(t X_p)\). All these generators are traceless and block preserving, so they lie in
\[
 \mathfrak g=\mathfrak s(\mathfrak u(3)\oplus\mathfrak u(2)),
 \qquad \dim_{\mathbb R}\mathfrak g=9+4-1=12.
\]
The three slots use the face \(0,1,5\) in the local appointment order. Their pairwise ordinary dots are \(1/\sqrt5\). The [XOR colouring](law.py) gives all three labels at every home. The base triangles have three different colours by inspection. Subdivision of a triangle of distinct colours gives three distinct nonzero midpoint colours and puts zero on the old corners, preserving the property. The XORs across its three sides are precisely \(1,2,3\).

| Generator subset | Number | Real Lie dimension |
|---|---:|---:|
| One port | 12 | 1 |
| Antipodal pair | 6 | 2 |
| Other pair | 60 | 7 |
| Any triple | 220 | 12 |

For one port all brackets vanish. Opposites have orthogonal rays in each block, so commute. For any pair the two triplet rays span at most two dimensions and the orthogonal complement is killed. The trace condition gives the upper bound \(4+4-1=7\). The [exact calculation](algebra.py) gives matching lower bounds including all triples. Three is minimal among subsets of the twelve \(H_p\). This comparison does not cover arbitrary combinations as primitive generators or a separately adjustable clock. The clock commutes with every slot and could add at most one dimension.

**Certificate.** Reduce the algebraic entries modulo 101 with
\[
 \sqrt5\mapsto45,\quad Z=\sqrt{(5+\sqrt5)/2}\mapsto5,\quad
 Z_*=\sqrt5/Z\mapsto9,\quad i\mapsto10.
\]
These substitutions respect the defining relations. Indeed \((5+\sqrt5)/2\) has norm 5 and cannot be a square in \(\mathbb Q(\sqrt5)\). Adjoining its positive square root gives a real extension, then adjoining \(i\) doubles the degree again. The only divisions needed for the original matrices are by 2 and the two nonzero normalizers. Thus the reductions define a ring map on their coefficients. Complex conjugation is applied **before** reduction.

Start with the \(H_p\) and repeatedly bracket each new pivot with every generator. By Jacobi this spans all Lie words. Factors of \(i\) are units and can be suppressed. Row operations within the finite field find the rank of the reduced words. A nonzero minor ensures a nonzero complex minor upstairs. The corresponding original words in \(iH_p\) are then real-linearly independent. Only lower bounds are transferred this way.

## A finite word and exact controllability

Let \(F_j=U_{p_j}(t_j)\cdots U_{p_1}(t_1)\) with \(F_0=I\). The columns of \(F_k^{-1}dF_k/i\) are \(F_{j-1}^{-1}H_{p_j}F_{j-1}\). Keep the nine triplet entries and the first three doublet entries in row order. At the following four writes, with angles in units of \(\pi/2\),

    (1,1,2)  (1,1,2)  (2,1,2)  (2,2,2)

the determinant modulo 101 is 36 in orders 015, 150, 501 and 52 in orders 051, 105, 510. At these points use \(U=I+(i^k-1)P+(i^{-k}-1)Q\) with zero padding. This proves full differential rank in every order. Fewer than four writes have fewer than twelve parameters and a smooth image of zero group volume. At all zero angles the rank is only three. The nonzero determinant is real analytic in the angles, so the singular set has measure zero, including on every open orthant. These statements concern independent continuous variations. Tying all occurrences to three constants changes the question.

With arbitrary real angles and arbitrarily many complete writes on a preserved hand, put all unwanted angles at zero to execute any sequence of individual pulses and their inverses. The subgroup contains an open set by the inverse function theorem, hence is open. The target
\[
 G=S(U(3)\times U(2))
 =\{\operatorname{diag}(z^2A,z^{-3}B):A\in SU(3), B\in SU(2), |z|=1\}
\]
is connected, since one can take \(z^6\) equal to the triplet determinant. Thus reachability is exact. Four writes establish interior only. The known doublet phase commutes with all pulses. It can be stripped in comparing endpoints or cancelled by padding to a multiple of twelve writes at the declared \(\pi/6\).

## Cell turns and the OPH hypothesis

The [twelve-answer theorem](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L249) requires an injective linear response, reversible answers closed under brackets, and every cell turn implemented by answers. On **generated endpoints** choose
\(D(a)=i\sum_p a_p H_p\). The trace Gram entries are 2 on the diagonal, 0 at opposites and \(4/5\) otherwise. This follows from overlaps \((1+n_p\cdot n_q)^2/4\) and \((1+m_p\cdot m_q)/2\). The eigenvalues are 10, 2 and \(2/5\) on the constant, odd and mean-zero even spaces. Hence these twelve directions form a basis of \(\mathfrak g\), and every \(e^{tD(a)}\) belongs to the reachable group.

For opposite ports \(p,\bar p\) take \(U_{\bar p}(-2\pi/5)U_p(2\pi/5)\). The triplet is the ordinary fifth turn about \(n_p\). The Pauli vectors turn by \(4\pi/5\) about \(m_p\). The two rotate the labels identically. In the unnormalized frame Rodrigues' formula has coefficients in \(\mathbb Q(\sqrt5)\), since \(\sin(2\pi/5)=Z/2\). Conjugating \(\sqrt5\) to \(-\sqrt5\) gives \(\cos(4\pi/5)\) and the sine factor \(Z_*/2\) in the normalized twisted frame. Thus both projectors follow the same permutation. The fifth turns permute each five-neighbour ring cyclically. They act transitively, since adjacent vertices share a neighbour whose turn can carry one to the other. Stabilizing one vertex allows exactly five rotations, giving 60. The [tests](test_algebra.py) reconstruct every permutation and check its word on all twelve physical matrices. The chosen face has only three setwise stabilizers and an ordered face only the identity.

This implements turns by conjugation. Lifts may differ by a central element. The exact group on the code has the [six-element presentation kernel](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L646). Neither a particular lift of every loop between homes nor invariance of the ordered one-write probability law follows. The twelve linear coordinates are a basis for the generated response. Supplying them as twelve independently programmable instantaneous handles would be an additional premise.

## The reciprocal restriction and actual contacts

Consider a connected simple three-regular comparison graph during a stretch without exchanges or resets, and strip the clock phase. Each oriented edge contributes \(+X_p\) at one end and \(-X_p\) at the other. On \(n\) homes the exact joint endpoint group for arbitrary pulse words is
\[
 K=\{(g_i)\in G^n:\ \prod_i\det(g_i|_3)=1\},
 \qquad \dim K=12n-1 .
\]
Necessity follows because the two triplet determinants are inverse. For sufficiency, the Lie projection to each home is full. Bracket two different incident edges. Their only shared end is that home, and the bracket there has nonzero projections on both simple factors, since the two rank-one rays in each block are neither equal nor orthogonal. The elements supported there form an ideal under the full local projection. They therefore include \(\mathfrak{su}(3)\oplus\mathfrak{su}(2)\). Modulo these local ideals the oriented edges span all zero-sum vectors by connectedness. This gives the stated Lie dimension.

For clarity, the real span of conjugates of the edge generators by their pulse words contains the generators and is invariant under bracketing with them by differentiation. Hence it contains their Lie algebra. Choose a basis of conjugates and multiply their one-parameter subgroups. The differential at zero is onto, giving an open subgroup of \(K\). The group \(K\) is connected, as the triplet determinants range over a connected zero-product-phase torus with connected special-unitary fibres and section \(\operatorname{diag}(z,1,1,z^{-1},1)\) at each home. This proves equality. In particular all special-unitary turns are available locally with identity elsewhere. A nontrivial triplet determinant requires compensation at another home.

This calculation has a support interpretation under [Weave](law.py). Take one vacancy and one double at nonadjacent homes and singles elsewhere. For any finite number of writes there is positive probability that every odd contact keeps its placement. Both defects remain, so the active sequence continues, the hands stay at their homes and the read mask stays empty. The Gaussian seam differences \(z=\sqrt s(\mathrm{lo}-\mathrm{hi})/2\) cancel the common signal. Their signs can be constrained to keep this path while magnitudes vary independently. Each open half-line covers the entire phase circle by periodicity. Thus the all-zero settings used to isolate a pulse can equally be realized modulo \(2\pi\) within the allowed sign region. A prescribed exact continuous angle list has probability zero. Every open neighbourhood of the constructed endpoints has positive probability on a sufficiently long allowed interval. This is a statement about support, without any lower bound on its practical frequency or ability for a home to choose the angles. The group proof does not treat a reset as invertible or extend an interrupted word through a transfer.

## Why a faithful reversible carrier needs a triplet and a doublet

Assume a complex finite-dimensional carrier implements the current by reversible unitary transformations, with all simple directions distinguishable in its responses. The [current theorem](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L373) fixes the algebra under its hypotheses. Its semisimple part acts as a direct sum of tensor products of irreducibles of the two factors. Indeed one may decompose for the first compact factor and let the commuting second act on multiplicity spaces. A nontrivial representation of a simple Lie algebra is injective. Dimension alone requires at least three levels for \(\mathfrak{su}(3)\) and two for \(\mathfrak{su}(2)\). A joint summand costs at least six. Separate summands cost at least five. Equality forces one triplet and one doublet, up to equivalence and automorphisms. Their traceless images exhaust the respective special-unitary algebras by dimension.

By Schur's lemma the centre acts by two block scalars. With no external phase reference, visibility requires different scalars and a cross-block comparison. Removing a common scalar leaves their ratio \(2:-3\). For example \(e^{it\operatorname{diag}(2,2,2,-3,-3)}\) on the Weave preparation gives the X and Y plus probabilities \((1+\cos 5t)/2\) and \((1-\sin 5t)/2\). A block-incoherent preparation or detector loses this dependence. These are conditional response formulas, not archived sign frequencies.

More generally the preparation and analyser orbits consist of rays with equal norm in each block. Suppose an infinitesimal direction \(X\) is invisible in all their probabilities, so \(\operatorname{tr}(Q[X,P])=0\) for all such projectors \(P,Q\). The tangent \([X,P]\) lies in the real span of those projectors by differentiation. It must vanish. Fixing all equal-norm rays forces a common scalar on both blocks, hence \(X=0\) by trace zero. Open sets of both orbits suffice by analyticity. At finite angles the five common scalar roots of unity in \(G\) remain invisible on the hand alone. This establishes separation for the supported preparation and read families. The lower bound assumes a faithful reversible implementation of that algebra. A model with a classical transcript available across a cut requires separate analysis.

Run from the repository root.

~~~sh
python -m model.candidate_laws.unison_weave.algebra
python -m pytest -q model/candidate_laws/unison_weave/test_algebra.py
~~~
