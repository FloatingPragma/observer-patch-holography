# Can two delivered negative qubits give a common exchange minus?

**The matched exchange gives plus for every identical pure input.** A proper turn of one arriving packet gives a perfect minus for one polarization. Changing the polarization reverses this reading. More generally, no fixed routing by full exchanges of slots can supply the missing minus on the whole recovered qubit when the field and equipment return as specified below. This includes routes that temporarily split both packets.

[Calculation and integer certificates](weak_interchange.py) · [Independent labelled checks](test_weak_interchange.py) · [Delivery and current signs](WEAK_RAIL.md) · [Line identification](WEAK_COLOUR.md) · [Earlier minus from the neutral holders](NEUTRAL_EXCHANGE.md)

## Two arrivals on one aperture

Use replicas at footprint 79044661257994, blocks 1485 and 1486 of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to every address below. The [balanced aperture](WEAK_SITE.md) uses 224 settled records and completes the incident faces with a specified exterior. The archive supplies the contacts. Both chambers, preparations, shutters, line tests, coherent order control and comparisons are supplied on fresh copies.

1. R = 691 sends its two rails into A = 664 on setting 00 of the [rail comparison](WEAK_RAIL.md). A parks its accepted packet. Move the upper at B = 667 into the vacancy at 665. Exchange H = 688 with 689 through 691, returning the intermediate stock. Both upper moves have zero net write.
2. At B prepare a second neutral blank with D and the alternating RGB triple. Use the same joint vacancy test on 0 and 9. The lower at 999 and a local vacancy supply the second rail pair. On each rail exchange the endpoints of 999–998–665–667 by the three forward contacts and the first two in reverse order. Every intermediate returns. In increasing endpoint convention the combined writes on 665–667, 665–998 and 998–999 are $3,-3,-3$ thirds on **either** input order.
3. Move the colour at J = 996 into the first vacancy at 999. H and J have twelve empty slots each. At A and B the entire inventory RGB, D, L has charge $-e$ per chamber. The replay checks divergence after all preparations including the displaced colour. The second delivery need not have the quiet work of the first. Its field remains common to the interference arms.

Apply the same calibrated attenuation at both senders. Include vacancy, attenuation, uniform-D and line refusals. The single successful map has Gram matrix $pI$ with $p\simeq0.0101088481$. Thus the probability for two successes is $p^2\simeq0.00010218881$ even with private references. In sequential preparation the two failure probabilities are $1-p$ and $p(1-p)$. Use the four-type line at $K\simeq4.97578376$ at both ends. No later outcome is selected.

## The order record

A compares two orders coherently. Each letter exchanges all twelve slots with that neighbour. Present corresponding slots one by one at the enrolled mouths, undoing local permutations after every booking. Park other exchanges, repairs, clock exposures and field steps during the commands. A booking contributes no elapsed time to this test.

| Order | Output at A | Output at B | Output at H and J |
| --- | --- | --- | --- |
| H B J J B H | A input | B input | empty |
| H B J H B J | B input | A input | empty |

Each transfer is into an empty chamber. On every labelled word the five occupied slots and seven vacancies cross with unit amplitude. Summing the twelve native writes gives $+3$ outward or $-3$ inward at A. Each arm uses each direction on every contact once. The writes sum to zero on every link for arbitrary incoming field. This also balances a fixed scalar phase per directed transfer. Copying the fourth field record on separate controls distinguishes the arms. Keeping that copy unread in the interference bank reduces every plus probability to $1/2$.

Use agreed charts at each mouth from preparation to readout. The two rail indices at B are local labels, even when its chart reverses the two physical ports. A stock in chart $P_i$ travels by $P_jP_i^{-1}$ to chart $P_j$. All intermediate changes cancel. Alternation orders the **three colours within each packet**. Their two coefficients multiply in either output order. With identical empty holders the order comparison on the accepted qubits is exactly the ordinary swap $S$. This holds before any probe of the final polarizations.

A reads the plus port of the balanced order control. The probability is $(1+\operatorname{Re}\langle U\rangle)/2$ for the relative operation $U$. The following are conditional outcome laws, with no counting error. The rail basis fixes Z and its equal sum and difference fix X. The senders can also each keep half of a separate Bell pair. Tracing those private halves gives $\operatorname{Tr}(U)/4$ for the contrast.

| Relative operation | Z+ pair | X+ pair | X− pair | Z+, Z− | Antisymmetric input | Two private halves |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Matched $S$ | 1 | 1 | 1 | 1/2 | 0 | 3/4 |
| Turn one arrival | 1/2 | 0 | 1 | 1/2 | 1/2 | 1/2 |
| Changed statistics $-S$ | 0 | 0 | 0 | 1/2 | 1 | 1/4 |

The turn at A on the crossing arm exchanges slots 0 and 9 by a proper rotation. It interchanges the slow columns of the prepared determinant and interchanges the input rails. The first interchange contributes $-1$. The line and vacancy projectors respect the turn. The input Gram matrix and its attenuation commute with rail reversal. Thus the turn induces exactly $-X$ on this qubit. A separate single-arrival test and the X− pair distinguish the apparent minus on X+.

For a changed transport rule use the exterior sign when ordering the two occupied chambers. Each move contributes $(-1)^m$ with $m$ the number of other occupied chambers strictly between the endpoints in an auxiliary ordering. It preserves all charge writes and every one-packet crossing. Reordering the four addresses leaves the closed sign unchanged. This control adds a statistics rule on the packet alphabet. A device giving a relative phase of $\pi$ only on the joint crossing would also match the last row. The registered full exchanges contain neither operation.

## Could a different routing hide a common minus?

Consider any deterministic word of full stock exchanges and slot permutations on the two chambers and empty slots. Require equal final fields for corresponding words, matched controller phases and no intervening filters, repairs, branch records or free evolution. Composing one arm with the inverse of the other gives a permutation of the raw slots. Two finite checks suffice.

**Splitting slots costs a D count.** On the entire four-dimensional line the probability that two specified slots both avoid RGB and L exceeds $3/10$. Suppose any two slots from one input route into different output chambers. Condition in the labelled expansion on RGB and L in both inputs and on the other packet's D. Whenever both slots are available, D has eight equally weighted possibilities. At least one of the two makes the final D counts wrong. Thus the failure probability exceeds $3/80$. This applies to entangled inputs as well. A raw permutation keeps different labelled words orthogonal in this inventory test. Routing an intact packet entirely into the empty outputs also fails.

**No permutation inside a packet negates both rails.** Write $J_0$ for the antipodal permutation and $G$ for the half-turn called HALF in the calculation. The line is even under $J_0$ by the spanning certificate below. The product $GJ_0$ fixes both admission ports, hence the injected columns. The turn $G$ has trace zero on the four-type, so the two independent delivered columns span its positive plane. The rank check below avoids assuming that an arbitrarily small second column survives.

Choose one certified vector $w$ in this plane. Its squared L weights separate the slots into four groups, in increasing order,

$$
(0,3),\quad (4,7,8,11),\quad (1,2,5,6),\quad (9,10).
$$

A permutation negating $w$ preserves each group. Of the $2!4!4!2!=2304$ possibilities none negates $w$. The replay checks the signed RGB action of every one. Thus there is no minus identity even allowing arbitrary permutations of the twelve slots.

A lossless exchange must therefore route the two packets intact, up to separate local permutations. To give $-S$ on all pairs the two remaining real isometries would each have to be scalar on the input plane, with opposite signs. The second check excludes this. The result leaves coherent sums of routes with selection, interacting motion, other neutral preparations and unbalanced controller phases open. It does not assign universal statistics to the law or identify an electron.

## Error bounds for the two finite checks

Use the [integer spectrum certificate](WEAK_COLOUR.md#identify-both-lowest-lines) for $2K$ in the four-type. All other levels are at distance at least $48432/10^6$ from $9951568/10^6$. Round four trial columns to multiples of $2^{-24}$, apply the exact character projector $\sum_g\chi_4(g)g/15$, then average with inversion. Call the resulting rational matrix $V$. The squared residual sum is less than $(48432/(2000\cdot10^6))^2$. Therefore its projection $W$ onto the chosen line obeys $\|V-W\|_F<1/2000$.

For each of the 66 pair exclusions let $F$ retain the words in which neither slot carries RGB or L. Integer Gram tests give $\|V\|<1.001$ and $\|FVa\|>0.549$ for every unit vector $a$. Hence $W$ has rank four, proving the inversion claim. The squared retained fraction on its span exceeds $(1097/2002)^2>3/10$.

For the second check apply the same procedure to one trial column and average also with $G$. Its rational approximation $v$ has norm between 0.999 and 1.001 and its line projection $w$ differs by less than $1/2000$. The input determinants use the two columns $(A_{\rm adj}+\sqrt5 I)(I-J_0)e_i$ for $i=0,9$, proportional to the slow projections. For the rail sum and difference with this common scale the exact norms are below 60 and overlaps with $v$ exceed 7. Both survive projection since $60/2000<7$. They have opposite turn parities, proving rank two.

The squared L weights of $v$ in distinct groups differ by more than $1/200$. Replacing $v$ by $w$ changes each weight and each permutation overlap by less than $2.002/2000$. For every within-group permutation $P$ the exact bound is $\langle v,Pv\rangle>-1/2$. Negating $w$ would require $-\|w\|^2< -0.99$. These margins make the certificates independent of the trial eigensolver.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weak_interchange"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_interchange.py
~~~
