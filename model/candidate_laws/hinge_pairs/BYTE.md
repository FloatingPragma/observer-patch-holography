# Can small reports identify the contact and repair missing readings?

[Plan](BYTE_PLAN.md) · [Reader](byte_reader.py) · [Missing group](middle.py) · [Trial](byte_trial.py) · [Tests](test_byte_reader.py)

**Yes, for these readers and preparations.** Each home reports 66 bytes, three per delivery. From those reports alone observers identify all 5,100 directed contacts across four Hinge Pairs screens and predict all 40,800 withheld bytes. [Hinge Corners](../hinge_corners/README.md) passes the same tests. The final law remains open.

**2a and 2b · OPH-09 to OPH-11.** The [integer experiment](LATE.md) left two possible clues about time. The size of an integer can reflect how long packets have travelled, and two observers might be using the same scale. Take only the residue of each received lane total modulo 251. Multiply it by a different unknown, fixed nonzero field element $s_i$ for each home, allowing coincidences. This is a supplied reader applied after the entire integer law has run. It discards magnitude and keeps exact field arithmetic. It gives no general tolerance to analogue noise.

## 2a · What remains measurable?

Keep the same 22 consecutive local groups, shuffling and unknown relative starts as in the integer comparison, with new openings. Try every other lane at all nine lags. Write $a_{ij}$ for the directed comparison from $i$ to $j$ and $K$ for the square of the gain. In the field,

$$
a_{ij}=\pm G s_j/s_i,\qquad K=G^2.
$$

Fit five coefficients on $(-x_{t+2},u_{t+2},x_t,u_t,z_t)$ to predict $z_{t+2}$ as in the [late comparison](LATE.md). Call the coefficients $(a,b,e,p,c)$ in that order. The earlier elimination still applies because the same scale multiplies every report of one home. It gives

$$
h_i=b/(2a),\qquad K=p/b,\qquad c=(1-6h_i)K,\qquad e=ac .
$$

Require nonzero $a,b,p$, rank five and the two checks on $c,e$. To discard impossible reports quickly, take three combinations of seven rows annihilating the four input columns and test all three projected minors. A valid reply must pass every one. Solve all survivors using all twelve rows. An unfiltered search over every Level 0 choice in the test fixture checks the elimination.

Require reciprocal partners with $a_{ij}a_{ji}=-K$, a common nonzero square $K$ and consistent origins as before. The measured $a_{ij}^2/K$ must give consistent ratios $s_j^2/s_i^2$ on the whole graph. This identifies the squared scales relative to one home. It preserves the freedom to change local signs with the corresponding changes of orientation. All estimates here are residues. Lifting a measured value to a unique real rate needs more information.

| Level | Root | Opening | Directed contacts | Held bytes correct on each law |
|---|---|---|---:|---:|
| 0 | 0 | 14130282 | 60 | 480 |
| 1 | 12 | 14130283 | 240 | 1,920 |
| 2 | 7 | 14130284 | 960 | 7,680 |
| 3 | 5 | 14130285 | 3,840 | 30,720 |

Reverse priority on odd levels. Both [Pairs receipts](byte.json) and [Corners receipts](../hinge_corners/byte.json) give kernel digests on 40 deliveries, before the reader changes scales. The factors use the opening seed plus 2,000. The squared gains are respectively 80 and 25 modulo 251. All pairings, delays, squared scale ratios and rates agree with the withheld checks. Each of the last eight complete groups comes from recursive prediction beyond all training windows.

## 2a · Can a reader remove the gain?

Yes. The same readout change can be applied independently by every home, starting the count at its **own** first displayed arrival. Multiply all three reports at local position $t$ by $r^t$ for any nonzero $r$ in the field. The other end's position for the reply is $t+l_{ij}$. Substituting in the [late equation](LATE.md) gives

$$
a'_{ij}=r^{l_{ij}}a_{ij},\qquad K'=r^2 K,\qquad h'_i=h_i.
$$

In fact $s'_i=s_i r^{-o_i}$ absorbs the choice of local origin, since $l_{ij}=1+o_i-o_j$. The same transformation with $1/r$ reverses it for every candidate lag. Thus this fit cannot distinguish a common multiplicative change of readout per local group from a changed gain and a different fixed scale at each home. The observed numbers do change. The ambiguity concerns the attribution of that change.

As an apparatus test, repeat the Level 0 comparison on the same recorded traces. For $r=2$ the inferred squared gain changes from 80 to 69 on Hinge Pairs and from 25 to 100 on Hinge Corners. Using the inverse of the smaller positive representative of the two inferred roots gives $r=51$ and $r=201$ respectively. Both squared gains then become one. On all four readings the blind fit preserves the contacts, relative starts and local responses and predicts all 480 later bytes in the new units. The receipts give the factor, new squared gain and number predicted. This prevents using growth of packet values by itself as a clock calibration.

## 2b · Fill a missing group from the two on either side

Assume a fitted connected network with an odd ring, paired lanes, fixed nonzero transmissions and reciprocal product $-K$. One **group** here is a vector of aligned lane totals from all homes. The grouping is inferred under the one-delivery comparison in [the earlier trial](LATE.md). The following results assume that inference is intact.

Call the outside groups $X,Z$ and the missing group $Y$. Let $X_{ij}$ be the input **at $i$** on its side facing $j$. For each home the reflected values on all three sides use a common term, twice the local sum of means in that home's units. Denote these terms on successive deliveries by $v_i,w_i$. Then

$$
Y_{ji}=a_{ij}(v_i-X_{ij}),\qquad Z_{ij}=a_{ji}(w_j-Y_{ji}),
$$
$$
w_j=a_{ij}v_i+Z_{ij}/a_{ji}-a_{ij}X_{ij}.
$$

Thus every contact gives an invertible affine relation from the first copy of home $i$ to the second copy of home $j$. To see uniqueness, go round an odd ring twice, alternating forward and inverse equations. The linear part on each edge in the direction of travel is $a_{ij}$ on one circuit and $1/a_{ji}$ on the other. The product is $-1$ on a Hinge ring because the scales telescope, each sign squares to one and there are an odd number of reciprocal minus signs. Equivalently the product is $(-1)^m\prod a_{ij}^2/K^m$ on a ring of length $m$, with the product of squared scale ratios equal to one. The affine map with slope $-1$ has a unique fixed point since 2 is invertible. Following the odd ring connects the two copies of a home. Connectivity then reaches both copies of every other home. Check all remaining equations and recover $Y$. The proof uses the measured scale consistency. A bipartite graph can leave a tie.

The first interpolation used the outgoing orientation for the second trip and failed on both laws. The return is received on the original lane, with the opposite directed coefficient. The equations above give the correction. On the same releases all thirteen choices of the missing middle group in each fifteen-group window now agree. The measured local response $h$ is unnecessary for this interpolation.

## 2b · Correct three wrong groups out of fifteen

Use the fitted recurrence and assume $1-6h_i$ is nonzero everywhere, as verified here. For any four successive groups each coefficient matrix is invertible. The fourth group has identity coefficient. The second has a nonzero diagonal coefficient on the receiving lanes. After removing permutations and nonzero row factors, the first and third have local blocks

$$
(1-6h)I+2hJ,\qquad -I+2hJ
$$

where $J$ is the three by three matrix of ones. On the common direction their eigenvalues are $1$ and $6h-1$. On zero sums they are $1-6h$ and $-1$.

Any three of four determine the fourth. Three consecutive groups also determine the entire sequence in both directions. Two distinct sequences must therefore differ in at least two groups of every four and at least one of every three. Split fifteen as $4+4+4+3$ to obtain distance at least seven. This suffices to correct three unknown bad groups. Among five disjoint triples one must be intact. Extend each triple in turn and accept only a sequence differing from the received one in at most three positions. At most one can qualify.

The trial checks every consecutive triple, damage to both end groups and a further change to group six. A separate Level 0 test tries all 455 sets of three changed groups. These bounds protect measured totals after the rule has been learnt. They give no guarantee of learning from corrupted comparisons or of storing a quantum state. The [vote experiment](../hinge/packet_clock/SYNDROME.md) concerns a different message and law.

```sh
python -B -m model.candidate_laws.hinge_pairs.byte_trial
python -B -m model.candidate_laws.hinge_pairs.byte_trial --control
```
