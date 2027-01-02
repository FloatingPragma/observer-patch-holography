# From the first entry to the area of a closed region

**2a and 2b · OPH-15, OW-26 and OW-27.** Was a neighbour's first new entry a receipt or an issue? On the two bounded Level 202 experiments below, three such comparisons recover the centre's previous payee. An ensemble of those answers gives a statistical ruler. Using it, the entropy of two observers' previous records plus **1.90012769 times the whole enclosing area** has a local maximum at uniform enrollment. The enclosed volume stays exactly fixed. The coefficient is common to all three choices of neighbour.

The result is for an affine tetrahedron measured in units of disagreement between records. The physical calibration remains open. Separate probes show why assigning a length to every echo tick would be unsafe.

[Original forecast](FIRST_SIGNS_PLAN.md) · [Corrected forecast](THIRD_SIGN_PLAN.md) · [1225 books](first_signs.json.gz) · [1352 books](third_sign.json.gz) · [Acquisition](acquire_first_signs.py) · [Replay](first_signs.py)

## What was measured

Use the ordinary law, placement zero, seed 1477 on the bounded patch. Its contacts are unchanged. On each experiment the laboratory supplies the initial stock, four door phases, matched copies, grant order and clearance between batches. Each worker starts with one unit except for twelve empty stations. Six are the neighbours two contacts out and six are their distinct first payees one contact farther out. We selected centres with this property. Observer clocks are their own receipts. Issues are ordered entries, with no added tick.

| Centre O | Neighbours in cyclic order | Empty one step beyond them | Empty at the next step |
|---|---|---|---|
| 1225 | 1338, 1116, 1334 | 1229, 1457, 1013, 1017, 1453, 1221 | 1342, 1580, 1112, 918, 1574, 1332 |
| 1352 | 1473, 1469, 1239 | 1360, 1596, 1592, 1348, 1128, 1136 | 1481, 1727, 1717, 1465, 1235, 1247 |

Use the 54 settings of the [earlier four-station survey](../../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/README.md). Among the three possible next doors at each of the four stations, take those where the centre's predecessor door leads to a neighbour whose own predecessor points out. First give each neighbour two single grants in table order, clearing each time. Each of the four observers pays three times and returns to its original next door. The six second neighbours fill. These are actual signed payments. Let X be the last recipient paid by the centre and let $D_i$ be leaf i's last numbered issue.

On a new round, give two units each to the neighbours in a cyclic order I,J,K. Use all three starting points on matched copies. Each leaf counts **one** new receipt and three issues. The centre counts three receipts and three issues. The six farther stations fill. The counts alone cannot distinguish X.

Read the first new sign, with 1 for receipt and 0 for issue. O always starts with 1. Here are all the leaf answers.

| X | I | J | K |
|---|---:|---:|---:|
| I | 0 | 1 | 1 |
| J | 0 | 0 | 1 |
| K | 0 | 0 | 0 |

**Why.** The first centre issue goes to the successor of X. X must pay the centre within its first two issues. Every leaf sends at most once to the centre during the round. Indeed one full turn at each inner worker balances all six grants and fills the six outer vacancies with no return. No first worker can exceed those counts since its predecessors have paid at most their proposed totals. A worker left short would still owe its last door. The unpaid tails must balance internally, yet those last doors lead out through X or directly out. Thus no tail remains.

If X is I, I reaches O before J buys. J receives, pays three times by the end of its block and reaches O in time for K to receive first. If X is J, K is first in line at O, and J cannot be reached before its own purchase. By the end of that purchase K has received. If X is K, O pays I,J,K in that order. Before K buys, only I and J can have returned a payment to O. No third centre issue is possible.

**Correction and controls.** We first assigned the change from first to second place to the wrong neighbour. The second sign identifies its predecessor. This mistake gives 216 wrong labels in 324 ordinary cyclic rounds at 1225 per priority, counting serial and paired purchases. At the same station reversing the order of the buyers breaks 144 of 324 sign predictions. With one extra unit at 1457 the returning payment changes the receipt count at 1338 in all 648 tests and breaks 84 of the 324 cyclic predictions. The control costs the same six new grants.

The correction uses **each leaf's own first sign when that leaf goes third**. It is an issue exactly for X. We froze this rule before acquiring the second station. All 162 cyclic rounds per priority at 1352 agreed. The acquisition reverses traversal independently and checks the entire books for equality, retaining one copy per priority.

## What the ruler measures

For each leaf take that third-position sign. For O take its common first sign. For any two stations define the squared distance as the fraction of matched histories where their answers differ. This is the mean square difference of the binary reports. The laboratory matches trials and supplies their weights. For $p_i=\Pr(X=i)$, the reports themselves give

$$
 d_{Oi}^2=p_i,\qquad d_{ij}^2=p_i+p_j .
$$

The three displacement vectors are perpendicular by polarization. When each $p_i>0$ these comparisons require three Euclidean dimensions. Their tetrahedron has volume $V=\sqrt{p_i p_j p_k}/6$ under uniform affine volume. An individual trial supplies no such tetrahedron. The distances concern the ensemble.

Choose O and i as the inside observers. For the midpoint section separating them from j and k, the area is $A_{\rm mid}=\sqrt{p_i(1-p_i)}/4$. Let $H_i$ be the Shannon entropy in nats of the **earlier** pair $(X,D_i)$. Under uniform enrollment the two bins at $X=i$ each contain nine settings. The six other bins each contain six. If P is this pair's distribution and a star denotes the uniform enrollment reference, then for every enrollment

$$
 H_i-H_{i*}=-\ln(3/2)(p_i-1/3)-D_{\rm KL}(P\|P_*) .
$$

This follows by expanding relative entropy using the eight measured frequencies. Thus $H_i+8\sqrt2\ln(3/2)A_{\rm mid}$ is stationary at the reference and never larger, by concavity. The replay checks the two slopes on the directions towards all 54 individual settings, spanning every redistribution. Exchanging $1/3+h$ and $1/3-h$ between two probabilities with uniform weights within each X gives equal volumes and different areas. At the reference itself V is already maximal. An exact constant-volume path with the midpoint held fixed would have to keep all three probabilities unchanged.


## A closed boundary at exactly fixed volume

This extension was derived after acquisition. Use barycentric coordinates $w$ in the tetrahedron. Keep $w_j+w_k\le t$. This assigns zero to O and i and one to j and k before affine interpolation. The fraction of volume kept is the integral of $6u(1-u)$ from zero to t. Indeed the two within-pair intervals at $w_j+w_k=u$ have lengths u and $1-u$ in affine coordinates. Choose t by

$$
t^2(3-2t)V=V_*/2=1/(36\sqrt3).
$$

Write $a=p_i,b=p_j,c=p_k$. The whole enclosing area is

$$
 A_i(t)=t(1-t)\sqrt{a(b+c)}
 +(t-t^2/2)(\sqrt{ab}+\sqrt{ac})
 +\frac{t^2}{2}(\sqrt{bc}+\sqrt{ab+bc+ca}).
$$

The section has perpendicular sides parallel to Oi and jk. Faces Oij and Oik keep fraction $1-(1-t)^2$, while Ojk and ijk keep fraction $t^2$. At uniform enrollment $t=1/2$ and $dt=0$ because $dV=0$. Hence

$$
 dA_i=\frac{1+1/\sqrt2}{8}\,dp_i,\qquad
 \eta=\frac{8\ln(3/2)}{1+1/\sqrt2},\qquad
 d(H_i+\eta A_i)=0.
$$

The coefficient is forced within this comparison since a change in $p_i$ is possible at fixed enclosed volume. Its units are nats per statistical area.

**A finite bound.** For each probability between 0.32 and 0.35 put $s=\sum_\ell(p_\ell-1/3)^2\le1/1200$. Then

$$
 H_i+\eta A_i\le H_{i*}+\eta A_{i*}-0.12s.
$$

* Taylor expansion of $-\frac12\sum_\ell\ln(3p_\ell)$ gives $\ln(V_*/V)\le s/(4\cdot0.32^2)$ since the linear terms cancel. Exponentiating gives $V_*/V-1\le2.46s$. For $h=t-1/2$ the volume constraint reads $3h-4h^3=V_*/V-1$. Monotonicity and substitution give $0\le h\le0.83s$.
* At fixed t the area is concave on the simplex. The geometric means are concave and $ab+bc+ca=(1-\sum p_\ell^2)/2$. The tangent at the reference therefore bounds the area at $t=1/2$. For $1/2\le t\le0.51$ the derivative in t is at most $0.82$ since the section term is nonincreasing and the other terms contribute at most $(1-t)0.70+t(0.35+1/\sqrt3)$. The price of moving the plane is at most $1.91\cdot0.82\cdot0.83s\le1.30s$.
* Grouping the pair records by X gives $D_{\rm KL}(P\|P_*)\ge D_{\rm KL}(p\|p_*)\ge s/0.70$ by the second derivative of $x\ln x$ on this interval. Subtract the price above after the linear terms cancel. This also allows arbitrary changes in enrollment within each X class.

**Change the cut.** Tilt the plane to $w_j+w_k=t+\epsilon(w_i-w_O)$. At uniform enrollment swapping O and i preserves affine volume and reverses the tilt. Thus the exact volume adjustment has $t'(0)=0$. Edges from O and i to either outside vertex are crossed at fractions $(t-\epsilon)/(1-\epsilon)$ and $(t+\epsilon)/(1+\epsilon)$ respectively. The four outside pieces contribute $(\sqrt3-1)/12$ to the area derivative and the section contributes $-\sqrt2/12$. The sum is negative. Reversing the tilt raises the area at the same entropy and volume. The ceiling requires the specified parallel planes. Knowing only who is inside leaves this freedom.

**Leave the neighbourhood.** Even keeping parallel planes, choose multiplicities 2 on each setting with X equal to i and 23 on each other setting. This gives $(a,b,c)=(1/24,23/48,23/48)$. The same enclosed volume requires $t\simeq0.924597$. Area goes from 0.481687 to 0.581153, entropy falls by 0.142880 nats and the sum **rises by 0.046119 nats**. The maximum is local.

**Which apparatus would select these planes?** Let a lottery independent of history choose a station with probabilities w. Given only w, predict whether the station lies outside. The mean square optimal score is $q=w_j+w_k$. With equal costs for both errors and uniform affine volume, the best inside classification at the specified volume is $A_t=\{q\le t\}$. For any rival A of that volume the extra integrated error is

$
 R(A)-R(A_t)=2\int_{A\triangle A_t}|q-t|\,dV .
$

Indeed, calling a point inside instead of outside changes its error by $2q-1$ and equal volume cancels the constant $2t-1$. This selects the threshold up to sets of zero volume. We use the regular closed representative. The lottery and loss remain apparatus choices.

Independence matters. At 1352 take O, j or k with equal chances. Compare the third-position report with this second rule on matched copies. Select the sole direct responder among j and k when there is exactly one, otherwise choose O. Even after conditioning on $(X,D_i)$ the selected sign has the same distribution in both tests on all three cuts. Yet the outside probability changes from 36/54 to 26/54. A check of the chosen station's actual side separates the rules.

## A different measurement at 1352

After the preliminary grants give 1352 three units together on a matched copy. Match the three issues to the first receipt at each neighbour. A direct echo means that the neighbour's next entry pays 1352. Under uniform enrollment within X the next doors are independent given X. At X one of two choices returns the payment, elsewhere one of three. For any mixture of these three classes the predicted single, pair and triple fractions are

$$
 q_i=1/3+p_i/6,\qquad q_{ij}=1/9+(p_i+p_j)/18,\qquad q_{ijk}=1/18 .
$$

At uniform enrollment the counts agreed on both priorities and traversals. Each neighbour gave 21 echoes in 54 trials, each pair eight and the triple three. The counts for zero, one, two and three replies were 12, 24, 15 and 3. Every class also contains both silence and three replies. Changing the weights inside classes can therefore change the reply fractions while preserving every distance.

On triple replies 1352 records the return from 1239 at **new receipt one or three** according to intake priority, with the same first-sign distances. A receipt number can change with the order of collecting replies. This test supplies no independent duration or bearing.

## Individual forecasts without an enrollment assumption

After acquisition we used only the earlier unsegmented books to predict the **entire** new signed book at 1352. For each neighbour read $h_i$, the ordinal of its payment to 1352 among its three preliminary issues. The doors have made one full turn. Thus its first new issue returns directly exactly when $h_i=1$. This predicts each first reply separately, with no probability model.

The three launch doors start just after X. Collect direct replies in the registered priority. Each batch of m replies funds the next m issues in the same repeating list. A leaf reached again replies exactly when $h_i=2$. Repeat to silence. There can be at most three returns. Before a fourth, each leaf has received at most twice and can have paid the centre at most once. Its other payments stop at different outer vacancies. This proves the recursion. The signed books agree on all 54 settings under each priority. Zero, one, two and three total receipts occur 12, 15, 15 and 12 times respectively.

**Why the joint record matters.** For X equal to 1239 change the weights of the eight settings with $h\in\{1,2\}^3$ by $\delta(-1)^{\sum h_i-3}$, with $|\delta|<1/54$. Summing over any omitted bit cancels the shift. The replay checks that even the complete earlier books of the centre and any two leaves retain their joint distribution. The three areas, the three entropies and all pairwise direct reply probabilities stay fixed. Yet the triple direct reply probability and the mean total receipts both change by $\delta$. A full list of replies cannot be inferred from the three balances alone.

**A quantitative prediction from a single balance.** Let $B_i$ be the drop in $H_i+\eta A_i$ from its reference value in the local box. Split the relative entropy in the proof into its X part and the conditional door part. The proof leaves

$
 B_i\ \ge\ 0.12s+\sum_x p_x D_{\rm KL}(P(D_i|x)\|P_*(D_i|x))
 \ \ge\ 0.12s+2(q_i-1/3-p_i/6)^2 .
$

For the second step retain only the direct reply bit, which is determined by the previous door. Binary relative entropy has second derivative at least four in its first probability. Average the squared deviations and apply convexity. This bounds the single reply fraction for arbitrary weights in the box even when the joint forecast is ambiguous.

## What remains for gravity

The [fixed-volume implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) requires the relevant entropy and area on the same paths. Here the laboratory computes an ensemble comparison across copies. We have yet to establish that its pair entropy describes the required region, that the statistical ruler gives observers' proper areas or that the selected cuts represent physical surveys. The [mean gravity test](MEAN_FIELD.md) needs a displaced area contrast and optical comparisons for the same source. The coefficient above gives no conversion to G. Neither the 265-load purchases nor the two centres here may stand in for one another.

Run **python3 -IBS first_signs.py** here for the independent replay. It checks both forecast and archive digests, signed books, controls, exact midpoint slopes and numerical checks of the moving boundary. **python3 -IB acquire_first_signs.py** with NumPy repeats both acquisitions and compares the saved books, including the independent traversal check. The 6,048 rounds count 5,184 at 1225 and 864 at 1352 including traversal repeats. They are controlled settings, with no assumption of independent sampling.
