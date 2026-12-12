# Can the two observers weigh the pair without pricing a donor?

**The measured pair excess is 4.07368 to 4.07388 neutral exchange units.** Switching the chambers separately gives 2.03680 to 2.03699 each. Both start on a lowest weak singlet for a fixed inventory. A different weak doublet from the same repair has the same charge changes and **zero** internal excess. The two outcomes differ in the rotations the observers can resolve. The positive number prices a selected angular excitation in this apparatus.

[Clock and edge counters](weak_pair.py) · [Integer checks](test_weak_pair.py) · [All physical words](test_weak_pair_words.py) · [What the four settings identify in Lean](WeakPair.lean)

## Preparation and clocks

Use the [verified opening](GATEWAY_PAIR.md) 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. A 1553752664 uses port 0 and H 1553752688 uses port 3. The booking and the four neighbouring contacts come from the slice. The preparation, clocks, coherent scheduling, filters and counts below are new calculations on replicas.

Each observer holds five doubles D, five vacancies V and one each of the upper U and lower L. Each of A's other neighbours 1553752996 and 1553752667 and H's other neighbours 1553752691 and 1553752644 holds three copies of the three colours and three vacancies. In thirds of $e$ each sends 9 outward to its central chamber. Other exterior stocks are vacant. Other links including AH start at zero. Thus both central divergences are $-18$. Hold the faces and supports fixed. Suppress further services. During the dwell expose only the seam-local squared electric price $E^2/36$ and the thirty internal odd exchanges $K=\sum_{ij}(I-S_{ij})/2$ in each open chamber. There is no load contrast term. An internal swap leaves the owner's total charge fixed.

Use the [neutral dimer](RELEASE.md#source-and-clock) for duration. A and H compare matched exposure records on the supplied clock transfer. Each short or long comparison also has an independent phase bank for the odd versus even neutral dimer at the same duration. The clock setting identifies the first half turn. The pointer estimates the actual angle within it. These measurements use exchange units. No simulation rank enters as time.

## A lowest singlet

Let $G$ be the port adjacency, $x$ the gateway and $u$ a unit eigenvector with $Gu=\sqrt5 u$ and $u_x=0$. Take the difference of the first two neighbours of $x$ in port order, subtract its antipodal image and apply $I+G/\sqrt5$ before normalizing. The reference amplitude for U at $i$, L at $j$, and any of the 252 remaining fillings is

$$
 R_{ij,d}=(u_j-u_i)/\sqrt{24\cdot252}.
$$

Each port permutation intertwines the uniform sum over fillings with its action on the two single positions. Antisymmetry gives weak spin zero. A transposition acts on this difference by acting on $u$. Hence $KR=rR$ with $r=(5-\sqrt5)/2$. Complementing the two weak occupation bits on every port exchanges V with D and U with L and sends $R$ to $-R$.

This energy is minimal for **every** weak singlet with this inventory, even with arbitrary amplitudes on the fillings. Label all twelve stocks separately and pull back an amplitude along the map forgetting the repeated labels, dividing by $\sqrt{5!5!}$. This is an isometry intertwining every exchange. The singlet sums to zero over the two orders of the singles at each fixed filling. It is orthogonal to the constant. By [Caputo, Liggett and Richthammer, Theorem 1.1](https://arxiv.org/pdf/0906.1238#page=4), the first nonconstant energy of this interchange operator equals the one-particle gap with edge weights $1/2$. For the adjacency the constant gives 5, even zero-sum vectors give $-1$ and the odd space gives $\pm\sqrt5$. The [integer checks](test_weak_pair.py) verify these actions. The gap is $r$. Changing the inventory matters. A uniform superposition with six D and six V instead gives a weak singlet at zero with the same total load and charge.

## A single service

Use the [strict write and its complement](../../row_08/NATIVE_CHANNEL.md) on the unmeasured reference pair. Select incoming contrast $+2$ on the resulting collar and keep both coin values. The charged outcome has outward change $+3$ at A. The order U,L has amplitude $+1/2$ per coin. The other order L,U has amplitude $-1/2$ and no field change. The reversed contrast exchanges the two roles. Measuring the incoming D,V positions before the wait would change the reference.

| Chamber | D | V | U | L | Load | Charge | Weak third component |
|---|---:|---:|---:|---:|---:|---:|---:|
| Either before | 5 | 5 | 1 | 1 | 12 | $-6e$ | 0 |
| A after | 4 | 5 | 2 | 1 | 11 | $-5e$ | $+1/2$ |
| H after | 5 | 4 | 1 | 2 | 13 | $-7e$ | $-1/2$ |

The hypercharge changes are $+1/2,-1/2$. The new flux readings $+3,-3$ complete both Gauss sums. The two charged chambers are complements in this weak alphabet. The parked colours do not undergo a global conjugation.

Use the [weak doublet and the odd four-dimensional rotation type](WEAK_ORBITAL.md#how-to-isolate-the-lines), retaining outcome 22 and resolving $K<4$ versus $K>4$. The uniform sum over the 126 remaining fillings at each triple intertwines every permutation. The two prices are $5+s\sqrt{10}/2$, $s=\pm1$. The service creates the same minority-first columns up to sign on both sides. Each is the [delivery column](WEAK_ORBITAL.md#what-survives-delivery) times $\sqrt{126/252}$. This includes the incident D or V flag. Each has squared norm $11/24$ before the angular selection.

In the notation of that calculation let $C=30P$, $D_2=2K_{\rm pair}-10I$ and $M$ be $Z^\dagger$ applied to the unnormalized insertion (differences $u_j-u_i$). On the odd transverse space generated by antipodal differences of differences between neighbours, the integer checks give

$$
 M^\dagger C M=5445 I,\qquad M^\dagger D_2 C M=-7623 G
$$

as compressed forms. Divide their signed combination by $48\cdot66\cdot60$, including the factor $1/\sqrt{10}$ on the second term. The single-side weights are

$$
 p_s=\frac{11}{384}\left(1-s\,\frac{7\sqrt2}{10}\right).
$$

For one contrast and one current the pair yield is $p_s p_t/2$ per initial trial. Two lower lines give 0.16247%. This includes both coins and all vacancy costs. The [full calculation](test_weak_pair_words.py) applies the replacements and exchanges on 33,264 blank words and 83,160 words of each charged inventory. On the lower line each end resolves fifth-turn bins 1 and 4 equally. This preparation accesses two bins with the two angular signs correlated. The [separate-reference turn test](WEAK_TURN.md) requires its own reference.

## Measuring the excess

Compare one early service followed by a dwell with the same dwell followed by one late service. Carry the same collar register in both arms and compare only at the end. On a given selected outcome both orders leave the same record up to phase. The filter commutes with the dwell and the unmeasured reference is stationary. Thus at neutral exposure $t$ the early bra against the late ket gives $\exp(i t\Omega)$ with

$$
 \Omega = F + g_A(k_A-r)+g_H(k_H-r).
$$

Here $F$ is the measured field term, $g_A,g_H$ the exchange gains and $k_A,k_H$ the two selected prices. Copying the time of service erases the fringe. A service phase common to the two histories cancels. Coherent order control and histories with no other timing mark are supplied. The archived clocks do not supply that superposition.

| Wait settings and retained outcome | Measured interval |
|---|---:|
| Both parked, charged order, field alone | 0.24995 to 0.25005 |
| A alone, after field subtraction | 2.03680 to 2.03699 |
| H alone, after field subtraction | 2.03680 to 2.03699 |
| Predicted sum | 4.07360 to 4.07398 |
| Both open, after field subtraction | 4.07368 to 4.07388 |
| Reverse contrast and charge, after field subtraction | 4.07369 to 4.07389 |
| Both open at half gain, after field subtraction | 2.03679 to 2.03699 |
| Neutral order, no field change | 4.07373 to 4.07384 |
| Upper line at H, after field subtraction | 7.23551 to 7.23686 |

A second instrument selects one uniform internal edge and counts the odd swap flag before and after preparation on separate copies. Thirty times the difference estimates $k-r$. It gives 2.03681 to 2.03698 covering both receivers. The signed charge and angular selections together give the same switching cost
$(5+\sqrt5-\sqrt{10})/2$ on the two conjugate preparations.

Changing the reference changes the cost. Extend the five adjacent values of $u$ evenly rather than oddly across antipodes. This raises the reference to 3. At both mouths the normalized selected outgoing columns agree with the first experiment to $10^{-13}$, yet the pair excess becomes 0.83761 to 0.83782. The individual edge meters give 0.41878 to 0.41894. This accounts for the [earlier reading](WEAK_ORBITAL.md) with the excited reference.

## A charged outcome with no internal cost

The [angular minimum](WEAK_ANGULAR.md) holds even for arbitrary spectator amplitudes with the stated inventory. The [crossing measurement](WEAK_CROSSING.md) compares its two copies through the same contact.

On the original reference keep the normalized triple amplitude $(2u_i-u_j-u_k)/\sqrt{360}$ with the same uniform fillings, where $i$ holds the minority single. The three minority positions sum to zero. This weak doublet transforms as the port vector and has price $r$. It reaches the lowest energy for its fixed inventory and weak weight by the same interchange bound, since the doublet is orthogonal to the constant quartet. Its overlap with the issued column has magnitude $33/\sqrt{48\cdot360}$ by summing the differences at $x$. The charged pair occurs with probability $(121/1920)^2/2$. It fails the four-dimensional rotation test. The field-corrected interval is $-0.00008$ to $0.00010$.

The [four-setting identities](WeakPair.lean) determine both switched contributions and their sum. Adding an unknown energy per material load shifts the two individual parked prices in opposite directions and leaves **every** setting unchanged. Equality of the exchange meters follows from the complement on this apparatus. The pair excess is independent of that energy convention. Neither the absolute energy of an added load nor the choice of a physical vacuum follows. The neutral outcome, the lower doublet and the dependence on the reference preclude assigning this number to the electron from these records alone.

## Reproduction and uncertainty

The simulation draws aggregate binomial counts with seed 79044661258011 and $2^{42}$ trials per quadrature. Each triple counts rejection, minus and plus. The edge banks use the same number of prepared copies per setting. Conditional on $n$ retained copies, bound each binary frequency by $\sqrt{\log(8192/0.01)/(2n)}$ plus a numerical allowance of $10^{-9}$. The union bound gives at least 99% simultaneous sampling coverage. The complex pointer uses the two signed means. A disk of radius $d$ about $z$ gives angular radius $\arcsin(d/|z|)$ if it excludes zero. The timing-copy control fails this requirement. With the nominal waits $1/24$ and 2, the first phase cannot wrap since $|\Omega|\le61$ from the sixty projectors and the link. Propagate its ratio to the long clock and accept only a unique consistent phase lift. These intervals cover counting noise on ideal apparatus. They omit clock-transfer and preparation systematics.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weak_pair" --verify-public
here=model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge
python -B -m pytest -q -W error "$here/test_weak_pair.py" "$here/test_weak_pair_words.py"
lean -DwarningAsError=true "$here/WeakPair.lean"
~~~
