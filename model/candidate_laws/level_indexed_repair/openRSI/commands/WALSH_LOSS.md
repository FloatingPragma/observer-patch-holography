# How many answers can a three-level memory safely give?

**2a · A mathematical result for [Physics Commons PC-005650][pc].** Alice sends one of twelve calibrated mixtures. Bob gets one of four labels or no answer. If he never reports a label outside Alice's pair, a three-level quantum memory can report on at most **two thirds of attempts**, even with unlimited classical messages from the encoder. The bound is attained. We give sharp inequalities allowing mistakes, and the exact visibility threshold for a range of efficiencies. All attempts count.

The [two questions at U](PAIR_ERRORS.md) motivated the pair test. Those questions merely relabel four openings. An encoder allowed to send the opening as a classical message can answer both. Here the two programs use incompatible bases. The device, quantum probabilities and trusted calibration are supplied. There is no photonic run or claim that U implements this device.

**Extension.** The [support calculation](WALSH_SIX.md) extends the sharp inequalities from $\kappa\ge7$ to $\kappa\ge6$, with a probability table separated only by the stronger family. A [second extension](WALSH_FURTHER.md) reaches $\kappa\ge23/4$. The argument below for the earlier range remains independent.

## What Alice and Bob compare

Index the four modes by two-bit strings. Use the standard basis and the real Walsh basis with entries $(-1)^{i\cdot j}/2$. Write $P_i,Q_j$ for the projectors. For each fresh trial Alice draws a uniform program and a uniform unordered pair of different labels independently. She prepares the equal **incoherent** mixture of the two projectors in that basis. Only this one system enters the encoder. Neither the pair, its preparation flags nor a separate program signal reaches it. The decoder gets the program, at most three quantum levels, and any classical record the encoder extracts, including its random choices. No entanglement or additional input path bridges the cut.

Bob reads the output through the specified detector. He records a label or a missing report by a preset deadline on his own clock. Match Alice's attempts to Bob's entries by trial identifier, retaining timeouts and applying a fixed rule to ambiguous clicks. No common clock rate enters. A calibrated measurement of a more general instrument can be included in the decoder. Failure to simulate these outcome probabilities excludes simulation of the whole instrument.

Let $\eta$ count reports and $L$ reports outside the pair, **both divided by attempts**. Equivalently sample a uniform individual label, then add a uniform different partner unknown to the device. Write $w$ for the probability of reporting a wrong individual label, also per attempt. Conditional on a wrong report, two of the three possible partners leave it outside. Linearity gives $L=2w/3$. A setting leak would invalidate this argument or the common encoder assumption.

For every $\kappa\ge7$ a three-level simulation obeys

$$
 \boxed{\eta-\tfrac32\kappa L=\eta-\kappa w\le
 s=\frac{6-3\kappa+\sqrt{9\kappa^2-4\kappa+4}}{8}.}
$$

This holds for arbitrary input-dependent erasures. At $L=0$, take $\kappa$ to infinity. In particular an ideal four-mode device reporting correctly on 70% of attempts rules out three levels in the exact probability test. A device reporting on 65% can have the same perfect conditional accuracy with three levels.

The [measurement simulation framework][theory] and [the lossless four-label result][prior] provide context. The latter gives a lossless success ceiling of $11/12$. For comparison, [Ioannou et al., Claim 4](https://arxiv.org/pdf/2202.12980#page=4) exclude lower-dimensional simulation at any positive efficiency when **all projective measurements** must be available with the specified loss. Here only two programs are tested. The question is how selective silence changes their comparison. The [Commons page][pc] also credits general tests by Qian. An experimental demonstration for the broader problem remains open here.

## Bound for each classical message

Refine the encoder record to a single Kraus operator per branch. Apply it to half of a normalized maximally entangled pair of dimension four as a proof device. The average input is $I/4$ in either program, so branch probabilities agree. For a branch of positive probability the normalized reference marginal T has rank at most three and trace one. Bob's outcomes decompose T in two ways

$$
 T=A_\emptyset+\sum_i A_i=B_\emptyset+\sum_j B_j .
$$

All blocks are positive semidefinite. Averaged over branches they are the transposed effects divided by four. This follows by expanding the entangled vector $\sum_i |i,i\rangle/2$ in the input basis. The two test bases are real. The contribution to the score conditional on this branch is

$$
 \tfrac12\left(\sum_i {\rm tr}(A_i R_i)+\sum_j {\rm tr}(B_j S_j)\right),
 \qquad R_i=\kappa P_i-(\kappa-1)I,\quad S_j=\kappa Q_j-(\kappa-1)I .
$$

Choose any unit vector z in the kernel of T. It suffices to find positive operators X and Y with $X+Y=dI$, $d=2s$, which dominate every $R_i$ and $S_j$ respectively as forms on $z^\perp$. Then the score is at most $\mathrm{tr}(T(X+Y))/2=s$, including both erasures at zero reward. Put $t=d-1$. The positive root satisfies

$$
 \kappa(3t-1)=2t(1-t),\qquad 1/3<t<1/2 .
$$

For each basis vector u put $q=\kappa|\langle z,u\rangle|^2$. Call it active if $q<1$. On the orthogonal complement of z the maximal reward for that label is $1-q$, so all inactive rewards are already covered. Each basis has at most three active labels since its q values sum to $\kappa$.

### One basis with small total positive reward

Suppose $\sum_j(1-q_j)_+\le5/4$ on one side. Call that side Q. Put $y_j=(1-q_j)/(1-q_j/\kappa)$ for active labels and zero otherwise. Use

$$
 Y=\sum_j y_j Q_j,\qquad X=dI-Y .
$$

Both are positive since $0\le y_j\le1$. For a unit vector orthogonal to z the probability of label j is at most $1-q_j/\kappa$. Thus $y_j Q_j$ covers $S_j$ there. On the P side write $D=\kappa+t$. The full-space test $DI-Y\ge\kappa P_i$ is equivalent, by conjugating with the inverse square root of $DI-Y$, to

$$
 \frac{\kappa}{4}\sum_j\frac{1}{D-y_j}\le1,
 \qquad\text{or}\qquad \sum_j\frac{y_j}{D-y_j}\le\frac{4t}{\kappa}.
$$

For active j the summand is $(1-q_j)/(D-1-q_j t/\kappa)$, at most $(1-q_j)/[D(1-1/\kappa)]$. The desired estimate follows since, for $x=1/\kappa$,

$$
 \frac{4tD(\kappa-1)}{\kappa^2}
 \ge \tfrac43(1+4x/9)(1+x/3)(1-x)>5/4 .
$$

Indeed $2t(1-t)\ge4/9$ gives the first inequality. The polynomial decreases on $[0,1/7]$ and exceeds $5/4$ at the right endpoint.

### Large totals in both bases

Each basis has two or three active labels. If both have three, the two omitted projectors sum to an operator of norm $3/2$ since the overlap magnitude is $1/2$. Hence the active q values together sum to at least $\kappa/2$, yet each triple sums to less than $7/4$.

If one side has three, use it as coordinates and denote the omitted coordinate by m. The two active Walsh vectors on the other side span two normalized signed sums on disjoint coordinate pairs, obtained by adding and subtracting the columns. One pair contains m and an active coordinate. The sum of the two active Walsh q values is below $3/4$. Thus $\sqrt\kappa |z_m|<1+\sqrt{3/2}$ by the triangle inequality, even for complex z. This requires $\kappa<7/4+(1+\sqrt{3/2})^2<7$.

Only two active labels on each side remain. Write P and Q for their rank-two span projectors. The two rows of the restricted Walsh matrix are parallel or orthogonal.

**Parallel.** The overlap matrix has singular values 1 and 0. Its leading singular vectors have entries of equal magnitude. Up to signs the two pairs are $(c\pm a)/\sqrt2$ and $(c\pm b)/\sqrt2$ for orthonormal c, a, b. Take

$$
 X=s(I+P-Q),\qquad Y=s(I+Q-P).
$$

On c and a the diagonal of X is $(s,2s)$. Subtracting a P reward gives diagonal $(s-1+\kappa/2,2s-1+\kappa/2)$ and off-diagonal magnitude $\kappa/2$. Both diagonals are positive and the determinant is $2s^2+(3\kappa/2-3)s+1-\kappa=0$. On the remaining space the reward is negative. Interchange a and b for Y.

**Orthogonal.** This branch is already excluded by the active totals. Indeed $PQP=P/2$ and $QPQ=Q/2$ give $(P+Q-I)^2=I/2$ on the two ranges, which span the space. Thus the four active $q$ values sum to at least $\kappa(1-1/\sqrt2)$, yet each pair sums to less than $3/4$. This would require $\kappa<3/(2-\sqrt2)<5.13$.

An independent operator check also works. Here $PQP=P/2$ and $QPQ=Q/2$. Thus $(P-Q)^2$ acts by $1/2$ on both ranges, which span the space because they have zero intersection. Take

$$
 X=s[I+\sqrt2(P-Q)],\qquad Y=dI-X .
$$

Both have eigenvalues 0 and d. For each P label the weight on X's zero space is $p_-=(1-1/\sqrt2)/2$, by taking the expectation of $P-Q$. The rank-one test becomes

$$
 \kappa\left(\frac{1-p_-}{\kappa-1+d}+\frac{p_-}{\kappa-1}\right)\le1 .
$$

It holds since $(\kappa-1)(d-1)/(\kappa d)\ge3/14>p_-$. The Q labels give the same test for Y. This completes the upper bound.

## A memory attaining the bound

Use standard labels 0 and 1 and Walsh labels 0 and 2 in binary order. Take

$$
 c=(1,1,0,0)/\sqrt2,\quad a=(1,-1,0,0)/\sqrt2,\quad b=(0,0,1,1)/\sqrt2 .
$$

Choose $\tan\theta=1-2(1-s)/\kappa$ and $\eta_\kappa=1/(1+\sin^2\theta)$. For the standard pair place weight $\eta_\kappa/2$ on each projector of $\cos\theta\,c\pm\sin\theta\,a$. Erase the remaining weight $\eta_\kappa\sin^2\theta$ on b. Interchange a and b for the Walsh pair. The other labels have zero weight. Both sums give the same rank-three T, diagonal in c, a, b with entries $\eta_\kappa(\cos^2\theta,\sin^2\theta,\sin^2\theta)$. Every reported vector is in the kernel of the corresponding difference in the parallel case, and the erased vector pays zero. Thus equality holds with

$$
 w_\kappa=\eta_\kappa(1-\sin 2\theta)/2 .
$$

Average over the 96 real unitaries $|i\rangle\mapsto(-1)^{l\cdot i}|A i+u\rangle$, using all six invertible binary two-by-two matrices and all shifts u and phases l. Transform the labels with their projectors. The average of T is $I/4$. These branches therefore implement a single encoder. Indeed, for a branch of weight h, take a purification of T in the reference and three levels. Reshape its coefficients into a Kraus operator from the input to the three levels, multiplied by $2\sqrt h$. The resulting $K^\dagger K=4hT^\top$ sum to I. On its support the decoder measures the transpose of $T^{-1/2} A_i T^{-1/2}$ in the Schmidt basis, or the corresponding B operators, including erasures. This recovers every branch block.

The phase signs kill off-diagonal terms for the standard basis and the shifts do the same in the Walsh basis. The induced affine permutations act transitively on ordered unequal pairs in each basis. Hence the three wrong labels are equally likely and the full measurement effects in either basis are

$$
 E_i=\eta[v P_i+(1-v)I/4],\qquad E_\emptyset=(1-\eta)I,\qquad
 \eta=\eta_\kappa,\quad v=v_\kappa=(1+2\sin 2\theta)/3
$$

with Q replacing P for the other program. The same conclusion holds for an instrument that returns these labels and prepares a fixed output given the label and program.

**Exact part of the visibility curve.** Take $0\le v\le1$. For $0\le\eta\le2/3$ any visibility is possible by thinning the limiting construction and randomly replacing some reports by uniform labels. For $2/3<\eta\le\eta_7\simeq0.688787$, the family is simulable exactly when $v\le v_\kappa$ at the matching efficiency. The score excludes larger v since $w=3\eta(1-v)/4$. To see coverage put $r=\tan(\pi/4-\theta)$. Then

$$
 \kappa=\frac{1-r^2}{3r-r^2},\qquad
 \eta=\frac{2(1+r^2)}{3(1+r^2)-2r},\qquad
 w=\frac{2r^2}{3(1+r^2)-2r}.
$$

For $0<r<1$ the first decreases and the second increases. Above $\eta_7$ the inequalities still apply. The [first extension](WALSH_SIX.md) and the [shifted test](WALSH_FURTHER.md) give the sharp threshold up to $\eta_{23/4}\simeq0.693829285$. Beyond that efficiency this argument gives bounds only.

## Finite trial design

Preselect $\kappa=7$ and one million independent trials. Score a missing report 0, a report in the pair 1 and an outside report $-9.5$. Suppose the calibrated average total variation error in the trial distribution is at most 0.001. Bound it, for example, by adding input trace distance, the detector's worst outcome error in total variation and a bound on the fraction of arbitrary bad trials. Include undetected paths and timing errors in the budget. This number needs an independent certificate. Any risk of calibration failure is additional.

The range is 10.5, so the systematic shift is at most 0.0105. Hoeffding's one-sided radius 0.02 has risk below 0.001 since $2\cdot10^6(0.02/10.5)^2>7$. As $s=(\sqrt{417}-15)/8<0.678$, a mean above **0.7085** suffices. A synthetic example with 780,000 reports including 3,900 outside and 220,000 missing scores 0.73905. These counts illustrate sensitivity only.

Run `python3 -IBS walsh_loss.py` here. The [exact replay](walsh_loss.py) checks the overlap cases, numerical margins, all 96 transformations and the full effects and pair probabilities at six rational values of r, including zero. It also checks the trial arithmetic. The inequalities for the continuum follow from the argument above.

[pc]: https://openrsi.foundation/openrsi-physics/commons/p/PC-005650/
[theory]: https://doi.org/10.1103/PhysRevLett.129.190401
[prior]: https://www.everythingequation.com/research/sounding-the-source/section-8
