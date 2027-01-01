# How much noise can hide the delayed payment?

**2a and 2b · one reported sign, no raw bits.** At F 663005 or 1727667 the [live detector](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/README.md#choose-now-compare-later) takes eight dates per preparation. P and D confirm F's payments between their own triples of issues. F compares its original sign with a chosen test sign. Keep just that binary answer. For the three immediate questions Z,L,R and [one delayed question](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/WITNESS.md#a-single-delayed-question-about-the-three-preparations) the least possible **maximum error in any single frequency** for a positive matrix calibration with equal antipodal averages is

$$
 0.0025189723358565 < \delta_* < 0.00251897233585655.
$$

The additive-error fit allows each question its own effect. It can break equalities among mixtures of questions. For a different test, replace each answer by a fair coin with probability $1-v$. A matrix calibration exists exactly for $0\le v\le\sqrt{68/69}=0.9927271762\ldots$. Both boundaries are attained by a qubit. These are systematic error bounds, not sampling confidence levels. No raw payment or date accompanies a sign. [Releasing additional bits](PENDING.md) changes which mixtures are indistinguishable.

## Four questions and a test for arbitrary data

On the eight admitted indices $j$ for row $i=Z,L,R$ retain the preparation sign $c_i$ or its negative on the complementary preparation. In the first three questions report agreement with the corresponding immediate sign. In the fourth, report agreement with **U getting paid at $j+4$**, a later reading than acceptance. The fourth question gives 6,1,4 agreements out of eight on the three positive preparations, versus 2,7,4 on their complements. The same numbers hold on all 256 completed books. The 32 free copies do not finish.

Write each measured column $M_j$ as the three differences of positive-answer probabilities on the two opposite preparations, $p_{ij}^+-p_{ij}^-$. The target columns are

$$
 m_1=(1,-1/2,-1/2)^\top,\quad m_2,m_3\text{ its cyclic shifts},\quad
 m_4=(1/2,-3/4,0)^\top.
$$

Take $h_1,h_2,h_3=4m_1,4m_2,4m_3$, $h_4=(-9,-14,-11)^\top$ and $w=(296,461,380,36)$. Any such matrix model must satisfy

$$
 \sum_{j=1}^4 w_j(h_j^\top M_j)^2 \le 41616.
$$

The recorded value is **42228**. This inequality assumes neither sharp questions nor ideal angles. It requires ordinary mixtures, binary effects with trace probabilities, and the **same density** $\Omega$ for the three equal antipodal mixtures. Those mixtures give a fair answer to every allowed question on the books. The bound also works on a proposed calibration with biased answers if the common density is retained.

**Proof.** For each pair of density matrices write their half difference $D_i=\sqrt\Omega A_i\sqrt\Omega$ on the support of $\Omega$. Such a Hermitian contraction $A_i$ exists because $-\Omega\le D_i\le\Omega$ (equivalently use the bounded form on the range of $\sqrt\Omega$). Let $S_j=2E_j-I$ be the signed observable of the binary effect. In the real Hilbert space of matrices with inner product $\operatorname{Re}\mathrm{tr}(x^\dagger y)$ take $x_i=A_i\sqrt\Omega$, $y_j=\sqrt\Omega S_j$. They have norms at most one and $M_{ij}=x_i\cdot y_j$.

For any columns $h_j$ and nonnegative $w_j$ making $H=\sum_j w_jh_jh_j^\top$ diagonal,

$$
 \sum_j w_j(h_j^\top M_j)^2
 \le\sum_j w_j\|\sum_i h_{ij} x_i\|^2
 =\sum_i H_{ii}\|x_i\|^2\le\mathrm{tr}H.
$$

Here $H$ has diagonal $(11016,17136,13464)$ and $h_j^\top m_j=6$ for all four. This proves the test in any dimension and the upper bound on $v$.

## Attaining the visibility limit

Put $\mathbf1=(1,1,1)^\top$, $Q=\mathbf1\mathbf1^\top/3$, $P=I-Q$. Use the real Gram matrix $G=\lambda P+\eta Q$, $\lambda=(3-\eta)/2$, so all diagonal entries are one. Any columns $b_j$ satisfying $b_j^\top G^{-1}b_j\le1$ have a qubit realization. Prepare the two Bloch vectors $\pm G^{1/2}e_i$ with $e_i$ the coordinate vectors. Use signed Pauli observables with vectors $G^{-1/2}b_j$. This gives the contrasts $b_j$ and fair centers.

Take $\eta=1/23$, $\lambda=34/23$. Then $m_j^\top G^{-1}m_j=69/68$ for all four columns. Taking $b_j=vm_j$ proves sufficiency. At the optimum the four columns span three dimensions, so equal public mixtures are assigned identical densities as well. At $v=0$ one can give all preparations the same density.

## Optimal error when every frequency can change separately

Let $a$ be the root in $(0.0050379446717130,0.0050379446717131)$ of

$$
 n=1-24a+128a^2,\quad m=68-384a+256a^2,\qquad
 ((3-4a)^2 n + a^2 m)(m+n)=9mn .
$$

There is a root by the opposite endpoint signs. The proof below gives the same unique optimum $a/2$ for any root there, proving uniqueness. Use the same Gram construction with $\eta=3n/(m+n)$ and

$$
 b_i=(3/2-2a)Pe_i+aQe_i\quad(i=1,2,3),\qquad
 b_4=m_4+a\mathbf1 .
$$

The squared detector norms are

$$
 \frac{(3-4a)^2}{3(3-\eta)}+\frac{a^2}{3\eta},
 \qquad \frac{19}{12(3-\eta)}+\frac{(1-12a)^2}{48\eta}.
$$

The chosen $\eta$ makes them equal and the root equation makes both one. For the immediate columns we have lowered the matching entry by $a$ and raised the others by $a$. Thus each preparation probability has changed by exactly $a/2$. The first three columns are linearly independent, ensuring identical densities for mixtures with identical reports.

**Matching lower bound.** Reuse the general inequality with new $h_j=G^{-1}b_j$. Write $h_i=u e_i+t\mathbf1$ for $i=1,2,3$ and $h_4=k$. Directly,

$$
 u=(3/2-2a)/\lambda,\qquad t=(a/\eta-u)/3,\qquad
 k=(m_4+\mathbf1/12)/\lambda+(a-1/12)\mathbf1/\eta .
$$

The first three $h_i$ have positive matching and negative other entries. All entries of $k$ are negative. Define $p_i$ as the product of the two components of $k$ other than $i$, and set

$$
 W=-\frac{\sum_i p_i}{2ut+3t^2},\qquad
 w_4=1,\qquad w_i=\frac{(ut+t^2)W+p_i}{ut}.
$$

Then $\sum_{i=1}^3 w_i=W$. The off-diagonal entry of $H$ indexed by the two positions other than $i$ is $(ut+t^2)W-utw_i+p_i=0$. The [rational interval check](robustness.py) gives $8<w_1<9$, $14<w_2<15$, $11<w_3<12$ and verifies the signs. Now $\mathrm{tr}H=\mathrm{tr}(GH)=\sum_j w_j$ by the unit diagonal and $h_j^\top G h_j=1$. The realized columns have $h_j^\top b_j=1$. Any smaller maximum probability error forces each contrast error strictly below $a$, hence $h_j^\top M_j>1$ by the signs. This contradicts the general inequality. No complement symmetry of the errors was assumed.

## Additional code questions

Any signed test depending only on the trajectory of five codes is a function of the first code on these dates. In code order $1,2,5,6,7$ the three rows of signed counts are $(1,1,1,1,4)$, $(-2,1,-2,1,-2)$ and $(1,-2,1,-2,-2)$. Multiply by the column of five test signs and divide by eight. All 32 results lie in the plane $P$. Six are the immediate columns up to sign. The rest have squared length at most $9/8$. Thus the same constructions work for all these additional questions, scaling them with $v$ in the visibility test, or retaining the nonsharp columns exactly and using the adjusted immediate columns with either sign for the uniform error test. The optimizations allow an individual effect for each requested question. Imposing further linear relations on the adjusted effects would require another test.

Run `python3 -IBS robustness.py` beside [the earlier replay](reciprocity.py). Only archived receipts and exact arithmetic enter. The result concerns the three specified pairs of preparations. It assumes neither an underlying quantum source for F nor random selection of its dates.
