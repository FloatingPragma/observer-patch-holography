# Can another chamber pay the measured energy?

**A neutral source can supply exactly two of the charged chamber's angular lines in this experiment.** Without selecting a price at the charged receiver, the lower one reads **3.4171 to 3.4206 neutral exchange units** on both the charge and the neutral reference. A fresh joint bank gives 162,365 paired lower readings and no lower receiver readings without a matching reference. Independently preparing the two neutral chambers instead gives 9,698 matches among 161,809 lower receiver readings.

[Experiment](weak_supply.py) · [Integer certificates and direct evolution](test_weak_supply.py) · [Charge and donor preparations](WEAK_SETTLEMENT.md) · [Finite work supply for controlled motion](../../row_13/bounded_drive/SUPPLY.md)

## Which work is measured?

Use the [three zero readings](WEAK_SETTLEMENT.md#three-zero-readings) on replicas of booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Run the three services at A 1553752664 and H 1553752688. Keep B 1553752667 on its original blank. Do not open the flight contacts. The initial and final electric prices agree on every link. A gains one load and one negative charge. H loses one of each. On the successful service H holds U,L,U on nine doubles. Take the uniform sum over the 660 placements at H, which has internal exchange price zero and probability $1/660$. This is a supplied quartet selection. At A retain the odd four-dimensional angular type with weak doublet, including **every** price. Use the same signed service flags and keep both collar coins. Before the A test the common factor is $1/(1152\cdot660)$ per prepared opening.

X 1553752998 and Y 1553752999 each hold two identical neutral uppers U among ten vacancies. They have zero electric divergence. Their [aperture](open_recoil.py) includes the X–Y link. Supply the equal coherent sum of the 66 matching unordered position pairs at X and Y. It gives each chamber the uniform mixture. Their internal exchange operators are identical real matrices. In a real orthonormal energy basis the joint sum therefore still has matching indices. Only X interacts with the service apparatus. Y keeps the comparison record. Its free duration is fixed, independent of the timing choice below.

Resolve X's occupied pair $w$ without retaining its measurement time. On the same branch require the uniform pair after that reading. The corresponding operator is $P_0|w\rangle\langle w|$ with $P_0$ the constant projector. The final X exchange price is zero. Keep all 66 choices in orthogonal records. Summing their effects gives $I/66$. No target frequency is supplied by this operation. Y records the initial exchange price of X on success. Y itself neither pays nor receives that amount.

Use the same calibrated neutral dimer at both owner types. The apparatus supplies the clocks, the common timing control, state preparation, addresses, selection and phase matching. Park other services, faces and unrelated contacts. As in the [finite reference construction](../../row_13/bounded_drive/SUPPLY.md), assume the controls, unused pointers and records are degenerate at the comparisons and interaction energy vanishes there. Here the energy account concerns initial and final exchange and electric terms on a finite subspace. The experiment does not bound the intermediate work of compiling every gate or transport radiation between the owners.

## Two ways of imposing the energy comparison

Let $F$ be the successful column including the X readout and all the stated flags. It is a contraction. For the **exact** instrument replace it by
$$
 F_*=\sum_E P^{\rm out}_E F P^{\rm in}_E
$$
using the total initial and final energy projectors. These include A,H,X,Y and the field. This operation keeps all equal-energy transitions. It is a contraction since the outgoing blocks are orthogonal. On each energy block the two diagonal defect operators $\sqrt{I-F_*^\dagger F_*}$ and $\sqrt{I-F_*F_*^\dagger}$ complete $F_*$ and $-F_*^\dagger$ to an ordinary two-flag unitary by singular value decomposition. This gives a finite energy-conserving extension including the failure outcome. The apparatus supplies the extension. The ordinary service alone need not conserve that energy.

The simulated comparison instead uses **a fixed set of waits**. Split a total of $M-1$ increments of length $1/4$ between before and after the operation. Superpose $j=0,\ldots,M-1$ early increments uniformly and test for return to the uniform timing flag. Use $M=2^{21}$ without tuning the waits to a gap. For A price $x_i$, neutral price $y_l$ and X gain $g$ the squared response is
$$
 D_M(d)=\left|M^{-1}\sum_{j=0}^{M-1}\exp(ijd/4)\right|^2,\qquad d=x_i-gy_l.
$$
Only X's gain changes. Y reads in its original units. Let $p_i$ be the squared projection of A's sharp word and $m_l$ the neutral multiplicity. The joint probability before terminal detector smearing is
$$
 \Pr(i,l,\mathrm{success})=\frac{p_i m_l D_M(x_i-gy_l)}
 {1152\cdot660\cdot66^2}.
$$
One factor 66 comes from the incoming mixture and one from the uniform return. Copying the division of the wait into an extra record gives $1/M$ in place of $D_M$. The [direct histories](test_weak_supply.py) evolve the charged word and the full X,Y amplitude for seven times, testing the norm and both energy moments without the difference formula.

## Exactly which lines can be supplied?

Use twice the exchange operator for the integer calculation. The neutral matrix on the 66 unordered pairs and the charged one on the 660 placements of U,L,L are sums of $I-S$ over the thirty chamber edges. For the charged input take the angular and doublet projection of U at 8, L at 0 and 2. Multiplying by 90 gives the integer column $v$ with squared norm 540.

The [annihilator tests](test_weak_supply.py) apply `TWO` to the entire neutral identity and `THREE` to $v$ by integer matrix multiplication. Both give zero. Each polynomial contains $C(t)=t^2-20t+90$. Reduction modulo 1009 and separately 10007 gives gcd degree two. Since the leading coefficients are units, this bounds the rational common degree above by two. With half gain, replace `TWO` by its value at $2t$. The common degree is zero. The code isolates every root by disjoint sign changes at rational endpoints. The 16 and 14 intervals exhaust the respective degrees.

For the neutral angular projector $P$ the [pair calculation](WEAK_ORBITAL.md) gives $30P$ integral. Its trace and the first moment of twice the price are 240 and 2400 on that integer scale. The quadratic annihilates its range. Thus each root occurs four times there. The first sixteen power traces agree by integer arithmetic with the proposed multiplicities on all sixteen distinct roots. The Vandermonde matrix is invertible, so no additional copies occur elsewhere. The calculation of $C$ only tells which prices can match. To verify actual charged support use the same lift $Z$ from pairs and the sharp input $a$. The polynomial `THREE` with $C$ removed annihilates
$$
 22v-Z(30P)Z^\top a.
$$
Thus the displayed lift includes the entire common-price projection. For $w=Z^\top a$, the contractions $w^\top(30P)w$ and $w^\top(2K_{\rm pair}-10I)(30P)w$ give 18 and 54. The normalized lift divides by $\sqrt{66}$. The exact matching prices and weights are consequently
$$
 x_\pm=5\pm\sqrt{10}/2,\qquad
 p_\pm=(1\pm3/\sqrt{10})/220 .
$$
No lower angular price exists on this chamber by the [inventory bound](WEAK_MINIMUM.md). A simpler neutral detector that reads only whether one port is occupied would give zero on both lines. Its indicator has zero projection on $P$ at every port. Both answers, occupied and unoccupied, are then dark on return to the uniform pair.

At unit gain the smallest nonzero detuning exceeds .0075369. At half gain every detuning exceeds .00173957. All have magnitude below $4\pi$. Away from equality the finite response is bounded by $(4\pi/(M|d|))^2$ by the sine bound on a half turn. At unit gain this limits the total unmatched contribution to fewer than 485 expected hits in the entire bank, against over 6.32 million exactly matched hits. This bound makes no claim that finite waiting conserves energy exactly.

## What was recorded?

Use seed 79044661258062 with $2^{59}$ simulated starts per bank. The simulation samples aggregate outcomes. Each trial starts after preparing the blank and the neutral pair. Record failure as well as both terminal windows and the remaining detector outputs.

| Timing and supply | Successes |
|---|---:|
| Unit gain, full wait | 6333952 |
| Half gain, full wait | 0 |
| Half gain, 128 choices | 341644 |
| Unit gain, timing copied | 365 |

The finite half-gain calculation gives .216 expected hits at full wait. Its sampled zero alone would give no exact exclusion. The short comparison illustrates the importance of resolving the closest false match.

Read A and Y on separate pilot banks by the [blind survey](WEAK_SURVEY.md#exposure-and-reference) with $2^{18}$ addresses and step $1/2$. All prices lie in one period $4\pi$. The independent zero and unit standards on $2^{42}$ starts each peak at 0 and 20861. Keep the first significant and the largest peaks with the original thirteen-bin windows. Both owners find 71320 and 137288, giving 3.4171 to 3.4206 and 6.5787 to 6.5835 exchange units. A has 6,331,374 successes and Y has 6,332,798. After leakage and sampling allowances the lower window accounts for at least 2.42% of the accepted weight at each.

Freeze those windows for both observers on the same fresh copies.

| A reports | Y lower | Y higher | Y outside |
|---|---:|---:|---:|
| Lower | 162365 | 0 | 0 |
| Higher | 0 | 6166477 | 2 |
| Outside | 0 | 10 | 1 |

Changing the joint X,Y opening to the product of its marginals preserves every A-only and X-only preparation statistic. In the new A lower row Y reports 9,698 lower, 9,826 higher and 142,285 outside. Given A lower, the matched rate is at least .9935 on the joint source and at most .0666 on the independent control. For these conditional binary readings use radius $\sqrt{\log(8192/.01)/(2n)}+10^{-7}$. For the pilot window frequencies replace 8192 by $8192\cdot2^{18}$ and subtract the [leakage bound](WEAK_SURVEY.md#exposure-and-reference) for the twenty-bin price bracket. These bounds give simultaneous 99% counting coverage on the specified simulated instruments. They omit systematic phase errors and costs outside the declared comparisons.

**What the neutral work establishes.** The added charge can share a measured energy change with a finite neutral supply while its donor ends at zero internal exchange and all squared electric prices return. The gain test and the independent neutral control can each break that agreement. A common energy per load still cancels between A and H. This experiment measures an exchange cost on a selected chamber and reference. Identifying that cost with a free electron rest mass requires more evidence.

Run `python -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_supply`.
