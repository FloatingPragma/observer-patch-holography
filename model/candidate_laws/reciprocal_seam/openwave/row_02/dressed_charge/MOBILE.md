# Letting the compensators move

Observer 726 can compare a lower weak single on its two leaves with the same lower held at the junction. **With all material contacts and radiation active on the released arm, the local phase gives 3/4 at unit gain through 108 records**, with an arm error below $5\times10^{-11}$ on the specified preparation. There is also an exact stationary construction at a different gain. It keeps all four charged stocks mobile and costs **0.5173187606** above their parked reference, of which **0.2959963568** is the local lower comparison. These are predictions in exchange-clock units. The same charge is present in both arms. A vacancy-referenced electron mass remains open.

[Calculation](mobile.py) · [Tests](test_mobile.py) · [Journal reader and paired leaves](fork.py)

## Contacts and field calibration

Use **20261203-electric-seams-v1**, complete Level 4, seed 2026120113. The Level 4 manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The replay authenticates the strict 726–732 contact and both ends of all 6,789 enrolled links on 5,120 addresses. The runs below are commissioned replicas with coherent controls. Observer 726 counts comparison records, with the other readers comparing equal counts under c3. Use $\tau=n/3$ for $n$ such records from the release. All energies use the same action and clock convention as [the full-field release](RELEASE.md).

| Junction | First arm | Second arm, in order |
|---:|---|---|
| 726 | 727 | 732 |
| 1598 | 1586 | 1593 |
| 2080 | 2083 | 2272 |
| 483 | 480 | 481, 290, 291, 288 |

Use the [electric charge calibration and full exchanges](../../../electric.py). The simultaneous generator contains the longitudinal cost $U_G$, the principal field rotation with all occupations and $t(I-S_e)$ on every enrolled edge, with $t=J/2$. Here $S_e$ performs the swap and the matching electric translation. This is a supplied release after preparation.

Removing any edge in the table isolates its distal arm segment. The incidence gradient of that segment's indicator is exactly the signed unit edge. The tests verify all eleven such cuts against the full enrollment. Thus each compulsory displacement is orthogonal to every c4 radiation mode by $DC=0$ for incidence $D$ and face boundary $C$. Its electric difference persists under the full field step even while exterior waves propagate. When the distal arm is empty its flux is zero by Gauss. Relative to a stock held at the junction, placing charge $q$ at depth $j$ on the arm costs $jq^2/36$ in either field calibration. This statement measures the new flux on bridges. It uses no hardware length as a physical ruler.

## A finite comparison at unit gain from the strict source

Start with the registered local input of a vacancy at 726, a neutral upper at 727 and a double at 732. Supply one colour each at 2901, 2906 and 2942 with all other material seats vacant. Supply the balancing field gradient and radiative vacuum. Retain the lower-at-732, upper-at-726 output, of probability $1/2$ over both collar records. Move the two uppers in order from 726 and 727 to 2929 and 2930 through vacancies. The replay verifies 89 and 90 neutral exchanges. The other birth output is a failure.

Bring the lower to 726. On one coherent arm, prepare the normalized difference of placements at 727 and 732 including the bridge writes. Two controlled equal-length routes and an odd-port projection give this difference with probability $1/2$. Match the success amplitude on the reference arm. Keep failed heralds separate. On the released arm all stocks move under the full generator. The reference holds only the lower at 726 by disabling the three incident exchanges. After $n$ records undo the routing on the occupied input subspace and compare two quadratures of the control. Use a matched unitary decoder with orthogonal outputs for leakage. Any constant preparation and decoder phase is removed at zero delay.

**Why the exterior cancels to finite accuracy.** First delete only the exchange between 726 and 681 in the released calculation. The two hops from the leaves to 726 cancel exactly on the odd combination, including their fields. The leaf diagonal is $t+1/4$. The exterior Hamiltonian is identical to that of the reference. Its longitudinal cost sees charge $-3$ entering at 726 in either case. Its radiation evolves with the same couplings. This holds even with arbitrary motion of the five remote stocks. Thus this auxiliary arm acquires the relative phase $\phi=\tau(t+1/4)$.

Restore the 726–681 exchange. On the auxiliary arm the junction stays vacant. The omitted term has norm $Jp_{681}/\sqrt2$ on the evolving vector, where $p_v$ is the **square root** of the probability of occupation at $v$. Indeed a swap from an occupied neighbour to a vacancy sends that part to an orthogonal output. Let $A$ be the adjacency in the exterior. Only incident exchanges can raise an occupation amplitude, each by at most $J/2$ times the neighbouring amplitude per unit $\tau$. This follows by projecting the Schrödinger equation onto occupation and taking the incoming norm, since the compressed diagonal evolution preserves norm. It also follows by variation of constants at a zero amplitude. The field translations are unitary. Iterating the integral inequality gives $p(s)\le \exp(sJA/2)p(0)$ componentwise.

The shortest path from 681 to any occupied exterior seat starts at 87 edges. Each row sum of $A$ is at most three. Duhamel's inequality therefore bounds the full arm error by
$$
\frac{J}{\sqrt2}\int_0^\tau\sum_{k\ge87}\frac{(3Js/2)^k}{k!}\,ds
=\frac{\sqrt2}{3}\sum_{k\ge88}\frac{(3J\tau/2)^k}{k!}
\le\frac{\sqrt2}{3}\frac{z^{88}}{88!(1-z/89)},\qquad z=3J\tau/2<89 .
$$
At 54 records $z=27$ for unit gain and the bound is below $3.4\times10^{-9}$.

**Independent bound through 108 records.** For distance $d_v$ to 681, use weights $w_v=9^{-d_v}$ and the mean weighted occupation $F=\sum_v w_v p_v^2$. A swap on $u,v$ changes this mean at a rate of magnitude at most $J|w_u-w_v|p_up_v$. Indeed only the one-occupied-end components exchange weight, the between-component matrix element has norm $J/2$ and the derivative pairs it with its conjugate. Neighbouring distances differ by at most one. Hence $|w_u-w_v|\le(8/3)\sqrt{w_u w_v}$. The arithmetic-geometric mean bound and degree three give $F'\le4JF$. With five external stocks at distances at least 87,
$$
p_{681}(s)\le\sqrt{F(s)}\le \sqrt{5}\,3^{-87} e^{2Js}.
$$
Integrating the same omitted exchange gives an arm error at most $\sqrt{5/8}\,3^{-87}(e^{2J\tau}-1)$, below $5\times10^{-11}$ through 108 records at $0<J\le1$. This bounds the absolute probability error in either control hand. At later times a colour or upper reaching the junction can distinguish the two paths. This argument gives no stationary conclusion on that preparation.

## What the two hands resolve

The two plus probabilities are $(1+\cos\phi)/2$ and $(1+\sin\phi)/2$ up to the above error. Changing gain preserves the alphabet, routing, symmetry and reference clock.

| Gain | One record | 54 records | 108 records |
|---|---|---|---|
| 1 | 0.984456, 0.623702 | 0.797460, 0.901892 | 0.353931, 0.978188 |
| 1/2 | 0.993072, 0.582948 | 0.044435, 0.706059 | 0.830158, 0.124506 |

With 32,768 independent heralds per hand the simultaneous 99% Hoeffding allowance for all twelve probabilities is $\epsilon=\sqrt{\log(2400)/(2\cdot32768)}<0.01090$. Double the empirical fractions and subtract one to recover the two signed components. The reconstructed vector lies within $2\sqrt2(\epsilon+5\times10^{-11})$ of the true phase vector on that event. Taking the arcsine of this radius bounds the angle error by $\delta<0.031$ rad. Use the first angle on the declared prior $|\phi_1|<\pi/2$. For the next delay choose the turn nearest the previous estimate scaled by the delay ratio $r$. Since $(1+r)\delta<\pi$ for both ratios 54 and 2, the turn is unique. Intersect the three energy intervals with half-widths $3\delta/n$.

The [reader](mobile.py) takes only the counts and this clock calibration. Sampling the auxiliary probabilities above with seed 726732 gives the following plus counts and outward-rounded intervals. These are synthetic data. The journal contains no such acquisition. For the entire bank a coupling of trials by common uniform random numbers bounds the chance of any difference between auxiliary and full-arm counts by $12\cdot32768\cdot5\times10^{-11}<0.000020$.

| Gain | One record | 54 records | 108 records | Energy interval |
|---|---|---|---|---|
| 1 | 32230, 20488 | 26153, 29539 | 11579, 32020 | 0.749190 to 0.750904 |
| 1/2 | 32529, 19071 | 1400, 23037 | 27218, 4104 | 0.499190 to 0.500904 |

## What persists after the finite comparison?

For the simultaneous release at any gain and every time, **the two leaves together retain at least one stock**. Their parity alone does not say which stock. To see this, write $a,b$ for the leaves and $c$ for their junction. Let $P$ transpose the leaves with the corresponding bridge fluxes. The interchange of leaves preserves the static cost and acts trivially on radiation. It exchanges the two incident swaps and commutes with every other term. Thus a prepared odd pair stays odd. Two vacant leaves have even parity.

The two incident exchanges have an exact local energy identity. Write $A_3$ for the projector onto the fully antisymmetric combination on $a,b,c$. On odd inputs,
$$
t(2I-S_{ac}-S_{bc})=t(I+3A_3).
$$
Indeed, the three transpositions act by ordinary permutations in the basis carrying the required bridge fields. Expand $6A_3$ as the signed sum of the six permutations and use $P=-I$ on the input. The [test](test_mobile.py) checks this identity on all three-slot label words. Thus observer 726 can infer at least $J/2$ of exchange cost on those links at every exposure. If the inventory contains only charged stocks and vacancies, the two bridges also carry at least $1/36$ of field energy.

With a neutral upper available, a different odd pair can carry no charge. When an upper reaches $c$, the sum of incident swaps connects the normalized difference of $(L,0,U)$ and $(0,L,U)$ to that of $(U,0,L)$ and $(0,U,L)$ with matrix element one. The lower is then at the junction. This explicit coupling shows why permanent occupation and retention of the negative tag are separate claims. The finite bound above concerns the specified remote preparation.

## An exact line with a vacant background

For this distinct test supply just one lower and three colours with every other seat vacant. There are no upper partners. Start from the four junctions in the order of the table, lower first. The parked longitudinal energy is between **1.0193479352 and 1.0193479354** by the [six resistance bounds](SCREENING.md#a-cut-measured-by-the-observers). Supply the radiative vacuum. Put a normalized odd combination on each equal pair. On the asymmetric split use amplitudes proportional to
$$
(-1,1,1,x,1/3)
$$
in the order 480, 481, 290, 291, 288. The charges travel with their bridge writes. A common colour frame permits either the [colour singlet or a symmetric word](ARRIVAL.md). Their supports stay disjoint, so each permutation has the same energy. The tests sum the full action on both 240-word combinations.

The short arm forces the colour energy $t+1/36$ above its junction. To match it on the long arm, write $x=1/(36t)$. The shifted matrix divided by $t$ has diagonal $(1,1+x,1+2x,3x)$ and off-diagonal $-1$. Its determinant is $x(6x^2+3x-4)$. The positive solution gives
$$
x=(\sqrt{105}-3)/12,\qquad J_*=(\sqrt{105}+3)/144 .
$$
The long-arm vector $(1,1,x,1/3)$ then solves all four equations. Its first entry cancels the short-arm hop into 483. Thus the product is an eigenvector on the complete graph. The replay keeps all 108 output words from the 40 input placements, including the junctions, and checks every longitudinal increment against a separate full-graph solve.

Relative to all four charges parked the energy is $4t+(9+1+1+1)/36$. Hold only the lower instead, leaving the other three modes active. The same comparison subtracts their three lines and isolates $t+1/4$. The gain was selected to match the arms. It is an apparatus setting. With the lower line replaced by an even leaf combination and its junction, the trial compression is
$$
\begin{pmatrix}t+1/4&-\sqrt2\,t\\-\sqrt2\,t&3t\end{pmatrix}.
$$
At the chosen gain its lower eigenvalue is below 0.11466, compared with the odd line at 0.295996. A lower trial energy rules out calling the odd line the lowest excitation of the full medium.

**Falsifiers.** Keep the same spatial loader and test return to its complete prepared vector including the field. At $J=1$ the failure probability after 13 records is at least 0.42185. At $J_*$ move the lower to the asymmetric split in place of a colour, with the balanced field changed accordingly. The failure probability after 15 records is at least 0.40939. To obtain these bounds let $V,M_4$ be the second and fourth central energy moments. The first action cancels every junction amplitude in both controls, so two applications including the full second output suffice. For two independent spectral draws $E,E'$ the failure equals the mean of $1-\cos((E-E')\tau)$. It lies between $V\tau^2-(2M_4+6V^2)\tau^4/24$ and $V\tau^2$ by the cosine inequalities.

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.mobile
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_mobile.py
```
