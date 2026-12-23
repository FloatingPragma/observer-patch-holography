# Can an observer check what the comparison preserves?

[Fold](../README.md) · [Plan](PLAN.md) · [Two registers](README.md) · [Exact tests](test_memory.py)

**2a · Observer measurements.** Ask whether two Z signs agree, record the answer and put it aside. Will two later X readings still agree? The [earlier derivation](../QUANTUM.md#which-assumptions-select-the-update) optimizes disturbance over every history. Here a small list of certainties replaces that optimization. Only one-tip and two-tip predictions need a rank hypothesis. The final law remains open.

## A sufficient calibration

Use a repeatable comparison of Z signs, with the calibrated product mean. Work in aligned frames at each encounter. Require the following only on fresh pole products, once per calibrated comparison.

* On the four signed Z products the later individual Z signs have their original values.
* Choose each of XX, XY, YX and YY. On all four signed pole products for that choice the corresponding later **product** has its original value.

The two final readings are ordinary local tests. Neither uses the outcome of the comparison. For a single Z question require the original Z signs on the two Z poles.

Keep the following hypotheses explicit.

1. Unread repetitions use the same local rule on the enlarged history. Every local future event used below, including a comparison followed by product tests, has probability linear in the ordinary word means including normalization. It suffices that the local blind prediction tables have ranks four and sixteen for one and two tips respectively. Product poles already span that many columns. Include histories selected by readings of other tips and by earlier answers. An extra flag visible only on a second use could violate this premise.
2. Keep the product preparations, ordinary direction calibration, consistency of the comparison with the corresponding ordinary product mean, repeatability, positive probabilities, common handedness and frame changes of the [Fold argument](../QUANTUM.md). Require the same calibration in each question frame. Include the tilted and three-tip tests of the crossing sign.
3. Disjoint comparisons and readings of untouched tips can exchange order, with consistent marginals. In particular one can condition on all the outside signs before applying the one-tip or two-tip hypothesis. This is a restriction on local access. Independent distant implementations remain open.

## Why this fixes the unread rule

Write $F$ for the matrix taking the sixteen ordinary means to their new values when the parity answer is ignored. Product inputs have coordinates $(1,x)\otimes(1,y)$. Every later mean is affine in each input separately. Positivity on the dense rational unit directions bounds each local vector by one, including after conditioning.

**Longitudinal readings.** At $x=+Z$ the first output Z mean equals one at both poles $y=\pm Z$, hence at their midpoint. An affine function bounded by one attaining one there is constant. The same applies at $x=-Z$. For fixed $y$ an affine function bounded by one taking opposite extremes at these two $x$ poles must be $x_z$. A transverse slope would exceed one near a pole. Thus ZI survives, and so does IZ. Repeatability and the product calibration preserve ZZ. On each answer branch the product is certain. Conditioning on the other ordinary Z sign then forces the local transverse means to vanish. Consequently all eight words with just one transverse letter vanish, including those with an identity partner.

**Four remaining means.** Whenever either input is a Z pole, that output Z sign remains certain. Condition on any ordinary direction on the other output. The same certainty forces every transverse product mean to vanish. An affine function in each of $x,y$ vanishing on both pairs of such poles contains only terms $x_i y_j$ with $i,j$ transverse. Thus the four transverse products transform by a closed real matrix $B$. Each calibration above fixes one diagonal entry of $B$ to one.

The key constraint is that another observer can ask again. For each integer $r\ge1$, apply the unread comparison $r$ times to a positive transverse pole product. Its initial four-vector is a coordinate vector. Every entry of $B^r$ is therefore a sign mean in $[-1,1]$. Each eigenvalue has modulus at most one. Since their sum is four, all four equal one. Any nontrivial Jordan block would give unbounded powers. Hence **$B=I$**. For example, an extra contribution from YY into XX could escape a single XX calibration. A shear of that form with no reverse term would grow linearly on repeated YY inputs.

The analogous single-tip statement follows from the pole calibration and certainty. For a word with any ordinary spectators, condition on their readings first, apply the local result and average with the spectator product. This determines all unread words without a rank optimization on larger instruments. Multilinearity in spectator directions follows by conditioning on the other readings one at a time.

## From the unread map to the answer branches

This supplies exactly the unread input to the [crossing-sign proof](../QUANTUM.md#which-assumptions-select-the-update). In brief, the mean product of consecutive ZZ and XX answers is linear on the local word table. Positivity at each Z and X pole removes all terms except $c\,m(YY)$. For instance at the first positive Z pole the absolute value is at most $1-|y_z|$, forcing every affine coefficient there to vanish. Two overlapping parities on three X inputs force $|c|=1$ after correcting signs. The two common tilted directions $(3X\pm4Y)/5$ would give an average $171/125$ for the positive choice. Hence $c=-1$.

On branch $s$, the certain parity now gives $m_s(YY)=-s\,m_s(XX)$. Turn the second frame a quarter turn to obtain $m_s(YX)=s\,m_s(XY)$. Together with the ordinary Z relations and the two unread equations this gives
$$
 2p_s m_s(U)=m(U)+ks\,m(V),\qquad m_s(V)=ks\,m_s(U)
$$
for the four pairs and signs in [the update table](../QUANTUM.md). Only positive branches are conditioned. Repeating the spectator argument gives the installed rule on every reachable word and hence, by induction, on every finite sequence. No optimization of disturbance enters this implication.

## Finite precision

One can bound the transverse part directly with an extra symmetry. Keep the longitudinal calibration exact. Suppose the unread rule commutes with independent quarter turns about Z and a simultaneous half turn about X. On the transverse plane write $J$ for a quarter turn. Commuting with each $J$ leaves only the four products of $I,J$ since a two by two matrix commuting with $J$ is a linear combination of them. The half turn reverses each $J$ and removes the odd terms. Thus $B=aI+bJ\otimes J$. Power boundedness gives $|a\pm b|\le1$. If the product fails with probability at most $\epsilon$, then $a\ge1-2\epsilon$ and $|b|\le1-a$. Every transverse product mean therefore changes by at most $4\epsilon$. This bound concerns the unread map under the extra symmetries.

## Measurements and a destructive control

The [exact calculation](test_memory.py) exhausts positive branches for one and three comparisons and for separate Z releases. The sharp comparison preserves every specified sign or product. Separate readings have the very same initial parity distribution and lose the later transverse product half the time.

On each sphere the [fresh panels](counts.jsonl) gave zero losses in 256 longitudinal and 1,024 transverse releases. Separate Z readings lost **254 of 512** transverse products on 20 homes and **240 of 512** on 80. For a single one-comparison input with 32 fresh independent repeats, zero losses give a one-sided 95% upper limit $1-0.05^{1/32}$, about 0.089. This is a per-input bound. It cannot certify exact preservation, predictive rank, interchange with spectators or unlimited reuse. The exact conclusion for Fold uses the installed rule. A different memory has to pass the stated premises.
