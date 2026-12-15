# How much of the three-mark launch is bound in relative position?

**More than 58.08% of the packet weight is on modes with square-summable internal shapes** on the infinite alternating guide. With absolute errors of .0001 on each of two complete means, the lower bound is still above 57.57%. The centre can move. No claim of a particular velocity or a single shape is needed.

## 2a · A comparison observers can make

Use the [same three neutral uppers, preparation, sign sum Q and real shift C](three_overlap.md). On fresh copies stop after n full sweeps, each two continuing records. Order the three reported positions and let Pᵣ(n) be the probability that both neighbouring separations are at most R links. No intermediate marks are taken. The 68-holder calculation covers the initial comparisons. Here the rule repeats indefinitely on the integer line, with the same alternating contacts, exterior and zero flux. For a finite list of stops one can add enough blank holders to avoid boundary influence.

At **fixed R**, average Pᵣ(n) over n=0,…,M−1 and take M to infinity. **Then** let R grow without bound. In the opposite order every normalized packet would give one, including a dispersing packet.

## 1 · Why this selects relative eigenmodes

Label a configuration by the two-site cell of its leftmost mark, the parity within that cell and the two positive separations. Fourier transform only the cell index. The sweep commutes with cell translations, so at each cell pitch K it acts by a unitary U(K) on the last three labels. Write ψ(K) for the launch and Jᵣ for the projection onto the 2R² labels passing the separation test. Then

    Pᵣ(n) = ∫ ‖Jᵣ U(K)ⁿ ψ(K)‖² dK/(2π).

At fixed K and for one such label e, the amplitude is ∫ zⁿ dμ(z), where μ is the complex spectral measure between e and ψ(K). In its squared modulus the mean of (z w̄)ⁿ tends to zero off the diagonal z=w and one on it. The kernel is bounded by one, so integration against the finite measures leaves exactly the sum of squared atomic weights. This is [Wiener's lemma, Theorem 1.1](https://arxiv.org/pdf/1701.00101#page=1).

Sum over the finite list of labels. The time average at that K equals

    Σ_z ‖Jᵣ Π_z(K) ψ(K)‖²,

where Π_z(K) projects onto the eigenspace of U(K) with eigenvalue z. This counts degeneracies coherently. The bound ‖ψ(K)‖² permits the time limit under the K integral. Now Jᵣ increases to the identity. Monotone convergence gives the integrated weight on the relative eigenmodes. The argument extends to mixtures by averaging. A packet with only continuous relative spectrum gives zero in this comparison, even if it passes the test at every early stop.

## Apply the measured bound

The [gap proof](three_overlap.md#1--a-bound-on-both-gaps-at-once) works for every integer R≥2 with the same tangents. At every n,

    Pᵣ(n) ≥ [B − b(1+C)/2 − Q − 3√2 π²/(R−1)²] / (B−A),
    A = 4028/3087,    B = 331/224,    b = 343/22.

The time average preserves this inequality. In the subsequent R limit only the last error term vanishes. The [rounded launch](three_overlap.json) gives .5808639516… from the exact input fractions. Raising C and Q by .0001 each gives .5757755172…. Reproduce from RER with

~~~sh
.venv/bin/python -B - <<'PY'
from model.candidate_laws.reciprocal_seam_v4.openwave.row_13 import three_overlap as t
q, c, _ = t.finite.readings(t.finite.tables(3, t.SIZE), 3)
for err in (0, t.ERROR):
    print(float((t.SPLIT-t.SLOPE*(1+c+err)/2-q-err)/(t.SPLIT-t.INTACT)))
PY
~~~

The 58% is a spectral weight, distinct from the 35.84% guarantee at 34 links. A relative eigenvalue could lie at a threshold or in a continuous band. The relative eigenvalues can vary with K. The result supplies no eigenvalue of the full moving packet, no lower bound on a mechanical dissociation energy and no charged identification. A finite reflecting guide can make every mode discrete. The infinite-line inference requires the specified extension of the rule.

## Why the charged comparison differs

In the [A15 comparison after J](colour_split.md#2a--two-local-signs-at-the-next-meeting), take a positive at 449 facing the vacancy at 448. The outward cut from 1557804672 to 1557804864 carries the parked charge plus two positives and the first weak member. In thirds E is −1 or 2 on N, −4 or −1 on P. Moving left adds one. Thus the square change is −1 or 5 on N, −7 or −1 on P. Every case gives transfer strictly below 1/2 by the [registered contact formula](../../SPEC.md#the-local-comparison), so the neutral half-exchange proof does not transfer. Two equal-charge colours restore the half exchange but carry zero **relative** electric charge. [Contact checks](test_three_overlap.py#L123)
