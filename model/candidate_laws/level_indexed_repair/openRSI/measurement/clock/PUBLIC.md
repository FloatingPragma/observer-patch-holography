# Can the buyer detect a failure of independent repeats?

**2a · Seven paired questions are necessary and sufficient.** At 1028 or 32674306 the buyer wants to predict the [two-write trine frequencies](README.md#three-prices-for-the-same-reading) on a possibly correlated pair of preparations A and B. The buyer may compare public signs on other pairs sampled from the same joint distribution. This predicts frequencies, with no need to read either private book. It does not deliver the label on one particular pair.

On each side of a trial select a straight question or one calibration operation. A straight question gives the three incoming signs by door, with product at settings 0,1,2,3 called $Z,L,R,D$ in this note. These letters denote **individual signs** here. The calibration operation $C$ uses [the junction split meter](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/split_meter/README.md), requesting all plus or all minus with equal probabilities, independently of the pair. A paired question fixes the two operations in advance. Count $C$ as one randomized operation, with both requests used when evaluating exact frequencies. The buyer compares the reports on the third receipt from each writer trial. The ability to pair the trials, the controlled requests, funding and reproduction of the joint source are supplied.

| Operation on A | Operations on B, one per paired question |
|---|---|
| Z | D |
| L | D |
| D | Z, L, D, C |
| C | D |

## Recover the prediction

For a split $v$ and an initial sign product the straight readings are determined by the [recorded response](PREPARATION.md). Write $S=(Z,L,R)$. Then $D=ZLR=-(Z+L+R)$ and the number of positives is $n=(3-D)/2$. For $j=0,1,2$ let $I_j$ indicate a positive at $S_j$ and let $\chi_j=D S_j$. Thus

$$
I_j/n=(3+3S_j+D+\chi_j)/8 .
$$

The three $\chi_j$ depend only on the split. The last two are $(-1)^{v_2},(-1)^{v_1}$, where $v_1,v_2$ are the bits of weights one and two. Since these bits are never both zero, $\chi_0=-1-\chi_1-\chi_2$.

In operation C score a door by $a=+1$ on agreement with its request, $-1$ on disagreement. A split always agrees. An unsplit door agrees for just one request. Consequently $1-2a$ averages to the sign $(-1)^{v_i}$ **for each fixed instruction**, even given all the other side's records. This recovers the products of each $\chi_j$ with D on the opposite side. The two straight cross terms involving R follow from the sum relation.

The probability of selecting A in the private rule is $n_A/3+D_B/6$, and the analogous identity holds for B. For every pair, the predicted frequency of label $j$ is therefore the expectation of

$$
\frac{2+S_{Aj}+S_{Bj}}6+
\frac{
3(D_A+D_B+S_{Aj}D_B+D_A S_{Bj})
+2D_A D_B+\chi_{Aj}D_B+D_A\chi_{Bj}
}{48}.
$$

Every term is available in the seven comparisons. No independence between A and B, equality of the two marginals or assumption of balanced signs is needed. This is a signed estimate of an ensemble frequency. Individual scores can lie outside the unit interval. For example, using the same Z+ instruction twice changes the Z frequency to $3/4$ even though every separate preparation check still gives the same answer as independent draws.

## Why six fixed pairs cannot suffice

Consider just splits 1, 2 and 7 for perturbations of the joint distribution. Average orientations independently and uniformly at each product. There are six types per side consisting of a split and its product sign. Odd functions under initial product reversal have dimension three with basis $Z,L,R$, as the three sign columns on those splits are independent. Every straight product reduces to one of $Z,L,R,D$ up to sign. The full straight triple gives only that product on these orientation averages. Each calibration operation is even in the product, since at least one sign is replaced by the request and the remaining proper subset is uniform.

Allow arbitrary perturbations with row and column sums zero, keeping both marginals fixed. A small signed perturbation on these types is possible in both directions around a product of equal opposite Z mixtures, which has positive mass on all types. Thus a linear target that fails to lie in the span of the measured contrasts cannot be recovered even by nonlinear postprocessing. Take a vector in the kernel changing that target, and the two nearby distributions agree on every measured table.

The target needs a nonconstant even contrast on A against an odd one on B and vice versa, by the $\chi$ terms. This requires at least one C–straight pair and one straight–C pair. Neither supplies odd–odd information. For the latter write $e_j$ for the three basis vectors and $d=(-1,-1,-1)$ for D. The necessary tensors are

$$
 3(e_j\otimes d+d\otimes e_j)+2d\otimes d.
$$

Each straight pair supplies one of 16 outer products from these four vectors. The [integer rank check](public.py) excludes all $\binom{16}{4}=1820$ four-element spans and verifies the listed five. Hence at least seven paired questions are required in this class. A randomized mixture retaining the identity of several different straight settings counts those settings separately. A different calibration or adaptive measurement is outside the bound.

Run **python3 -IBS public.py** here. The check reads the actual three arrivals for every straight question and both requests at each mount, and compares the prediction with all $3\times40^2=4800$ ordered instruction pairs. The comparison is retrospective on separate recorded writes. The counts are exact. Joint sampling in a laboratory would require a stable distribution across questions and estimates of the frequency errors.

## Can the calibration distinguish drift from a shared instruction?

In a separate census use **all eight requests on each side**, giving 64 request pairs. This asks a stronger question than the seven comparisons. Recover the joint distribution of both unsigned splits including correlations. No minimality is claimed for this larger census.

For each subset of the six doors across both trials multiply the agreements on the selected doors and average over requests. Reversing any one request cancels an unsplit contribution, while every split door always agrees. Each moment thus equals the probability that all selected doors split. Inclusion and exclusion on six bits returns the joint split table. Summing either side gives the other side’s calibration. The request choices must be independent of the pair and of each other. The splits themselves may be dependent.

On each mount we cross the two opposite-pole pools Z and L in both orders. The reconstructed fraction at split 7 changes from $1/2$ to $1/4$ when Z is replaced by L on either side. The probability that the two splits agree is $7/32$ for independent Z and L. With Z at both positions independently the match fraction is $5/16$. Reuse the same Z instruction on both sides and it rises to one with **both marginal calibrations unchanged**. The [replay](public.py) checks all 64 entries of each reconstructed table. This is an exact control built by pairing archived responses. It tests sensitivity to dependence of splits. Correlations confined to signs at fixed split can still be invisible.
