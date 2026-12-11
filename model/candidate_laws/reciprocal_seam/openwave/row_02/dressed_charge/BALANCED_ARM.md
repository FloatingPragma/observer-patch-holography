# Two equal charge thresholds measured against one weak stock

The root observer can test each sign separately. **Adding a lower to one contact costs $(\sqrt{17}-3)/8=0.14038820$** against the root. Removing a lower from its partner costs the same. A joint transfer with the root restored costs $0.28077641$. The equality follows from the measured cuts and an exact symmetry of the two active contacts. It fails on other placements of the same charge. The unit is the neutral exchange energy of a commissioned apparatus.

## Which records enter the test?

Use Level 4, seed 2026120113 of `20261203-electric-seams-v1`. The [run manifest](../../../runs/manifest.json) for the four complete spheres has SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The [Level 4 manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level4/manifest.json) has SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [journal](../../../runs/level4-seed2026120113.npz) has SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The [calculation](balanced_arm.py) checks enrollment, the signed primary writes and their opposite readings. The archived electric record is a change relative to preparation. Absolute fields, compensating colours, the switches and timing come from replicas. The selection uses the observed sharp results and the enrolled graph.

| Root $r$ | Contact A $(a,b)$ | Contact B $(d,e)$ | A colour path | B colour path |
|---|---|---|---|---|
| 3569 | 3571, 3568 | 3580, 3574 | 3544, 3412, 3444 | 3583, 3582, 3570 |
| 3702 | 3708, 3711 | 3669, 3671 | 3709, 3706, 3685 | 3677, 3679, 3678 |

In table order the four primary input load pairs are $(2,0),(2,0),(0,2),(2,0)$ and the first owners read currents $3,3,0,3$ in thirds of $e$. Each gives the weak singles $U,L$ of charges $0,-3$. On a replica, for each collar coin the strict write amplitudes are $+1/2$ on $U,L$ and $-1/2$ on $L,U$ with the signed input contrast. The order $U,L$ is accepted at both contacts with probability $1/4$ per root. Each other order pair also has probability $1/4$. The same order at both fixtures has joint acceptance $1/16$ for independent launches. The interference experiment starts after the sharp herald.

Use the paths $r,a,b$ and $r,d,e$. Attach A's three colours in order at $b$ and B's at $d$. Each path carries labels 1, 2 and 3 of charge $+1$ each. Close every other field link incident on these twenty non-root sites, eleven of the 6,789 enrolled links. The roots retain an exterior connection of 22 links. Use the merged face rule of [c2](../../../SPEC.md#declared-construction) on this supplied aperture. The colours stay parked. Put a weak upper on each root. Other exterior matter is vacant. Prepare each strict contact with the tabulated incoming vacancy and double order and a static Gauss field for the whole device with the common c5 covariance. Book these disjoint writes alone and retain both collar coins. The selection reproduces the four archived sharp charge changes on this altered background. On the first supplementary comparison exchange $d,e$ once after the herald, with a free field step. This makes R. The original journal supplies neither the altered background nor this exchange.

| Sharp preparation | Root | A | B | Incoming stems $r\to a,r\to d$ |
|---|---|---|---|---|
| R | $U$ | $U,L$ | $L,U$ | $0,0$ |
| I | $L$ | $U,L$ | $U,U$ | $0,-3$ |
| S | $U$ | $L,L$ | $U,U$ | $3,-3$ |

The positive switch exchanges $r,d$ on R. The negative switch exchanges $r,a$ on I. A comparison from R to S books both in order. All loads remain one. The primary guard is quiet and a dressed exchange changes the electric reading at its first owner by exactly its change of charge. During a dwell only $(a,b)$ and $(d,e)$ have material exchange exposure. S is held for every dwell because each enabled exchange meets identical labels. The bookings supply this hold.

## What makes the two local readings equal?

Take positive orientation away from the root. Each bridge carries minus the sum of the charges beyond it. With $n_i=1$ for $L$ and zero for $U$, the two arms read

$$
E_A=(3(n_a+n_b-1),-3(1-n_b),-3,-2,-1),\qquad
E_B=(3(n_d+n_e-1),3n_e,-3,-2,-1).
$$

Both ends check each sign. Every face boundary vanishes on a bridge. Hence these readings contribute $\|E\|^2/36$ in the [c4 convention](../../../SPEC.md#declared-construction), and no swap on the tree excites any transverse mode. All exterior modes factor out even during the two-switch comparison. The ten words with two lowers on five weak sites have zero total charge including the colours. Every word has identical exterior readings.

Map $(n_a,n_b,n_d,n_e)$ to $(1-n_d,1-n_e,1-n_a,1-n_b)$. This exchanges the two arms, reverses both variable readings on each and keeps each colour path's three readings. It squares to the identity and interchanges the dressed contact swaps, including their electric kicks. The [checks](test_balanced_arm.py) cover all sixteen local columns. At fixed neutral root this acts within the six balanced words with two lowers on the contacts. Both R and S are fixed. The intermediate supplier setting I has a different boundary charge. The involution applies to the contact Hamiltonians and their fixed backgrounds. It supplies no symmetry of the loader, of arbitrary spectator motion or of the whole graph.

Use the [simultaneous meter](TRANSFER.md) at gain $J$, with c4 action 18, no extra linear phase, and zero energy splitting of the parked root. One observer record on the continuing clock gives exposure $h=1/3$ against the neutral hand. The simultaneous coupling is a choice of reader. An idle primary service supplies no such coupling. At one lower per contact, order each basis with the R orientation first. The exact matrix on either contact is

$$
H_R=\frac{14}{36}I+
\begin{pmatrix}0&0\\0&1/4\end{pmatrix}
+\frac{J}{2}\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
$$

Write $g=\sqrt{J^2+1/16}$. The ground reading is $14/36+\epsilon$ with $\epsilon=(J+1/4-g)/2$. On matched ground preparations calibrated electric and dressed odd-parity readers give the higher field cost with probability $(1-1/(4g))/2$ and odd parity with probability $(1-J/g)/2$. The first probability times $1/4$ plus the second times $J$ gives $\epsilon$. In S both local readings are $23/36$ with zero odd probability. Each difference is $\Delta=1/4-\epsilon$. Interchanging the two sign assignments gives $32/36$ on each arm and increases each difference by $1/4$.

The two roots can operate separately on the same field graph. The exterior charges and flux from either balanced fixture vanish at every step. The two dwells therefore add exactly, including their active exchanges. The [independent calculation](test_balanced_arm.py) solves the full 5,120-owner field problem for every one of the 100 joint weak words and compares the joint return with the product of the individual returns. Two S preparations cost $4\Delta$ above their joint stationary reference.

## Resolving each line with a sharp start

The counter requires no ground preparation. At the root, compare a coherent exchange programme with a hold programme using a controller in an equal superposition. Exchange or hold once per booking with a free field step after each. During $n$ further records use the same material and field dwell on both alternatives. Reverse the exchange bookings, again with a forward field step each. All decisions are local to the root and its booked neighbours. Keep the choice coherent until reading the controller, and record the result on a fresh replica for each quadrature. A stored choice record erases the interference. The local clocks compare equal booked counts. The two roots can compare their results later by ordinary receipts.

Write $Z$ for the inner product of the switched output with the hold output. The two binary settings give probabilities $(1+\operatorname{Re}Z)/2$ and $(1+\operatorname{Im}Z)/2$. At zero dwell the single switch gives phase $+1/12$ from its extra $1/4$ of bridge energy for one step. The double switch gives $+1/3$ from the three extra costs $1/4,1/2,1/4$. The decoder measures this phase at zero dwell separately.

For either single switch, the untouched contact evolves identically. The charged contact on the switched branch is stationary. On the other branch the sharp R ordering has overlap squared $w=(1+1/(4g))/2$ with the ground line. With $t=n/3$ this gives

$$
Z(n)/Z(0)=e^{it\Delta}\bigl[w+(1-w)e^{-itg}\bigr].
$$

For the joint switch the normalized return is the square of this expression. The ten-word propagation uses the actual swaps, both electric phases and every terminal word. It checks the product rule before fitting any line.

## Testing the order of the field and the exchange

A second counter applies a booked exchange pulse of area $J/3$ before each free [c3 step](../../../SPEC.md#declared-construction). It uses the same clocks, charges and full exchange switches. The partial pulse is supplied. The pulse and field do not commute in R. After removing the scalar phase $-(14/36+1/8+J/2)/3$, the one-contact unitary is
$$
\exp(i\sigma_z/24)\exp(iJ\sigma_x/6).
$$
Its eigenangles are $\pm\theta$, where $\cos\theta=\cos(1/24)\cos(J/6)$ and $0<\theta<\pi$. The charged line is unchanged. For the positive-angle eigenvector of the reduced step, the weight of the sharp start follows from the imaginary part of its upper diagonal entry. The same return formula holds with
$$
\Delta_{\rm step}=1/8-J/2+3\theta,\qquad
g_{\rm step}=6\theta,\qquad
w_{\rm step}=\frac12\left(1+\frac{\sin(1/24)\cos(J/6)}{\sin\theta}\right).
$$
This is a quasienergy comparison. A measurement of the sum of the two instantaneous local terms would give a different observable.

For $J=1$ and $1/2$ both readers have $w\ge0.62$. Read both quadratures at zero delay, one record and $n=3\cdot2^k$ for $0\le k\le16$. Each uses 65,536 independent shots. For two roots, signs, timing choices and gains this gives 608 means. Hoeffding's inequality and a union bound give simultaneous 99% complex error

$$
b=\sqrt{4\log(1216/0.01)/65536}<0.027.
$$

Reject an idle magnitude below 0.97 or any delayed magnitude below 0.21. Outside the exceptional event all pass. The measured angle after removing the measured idle phase differs from $t\Delta$ modulo $2\pi$ by at most $\arcsin((0.38+b)/0.62)+\arcsin b<0.75$. Start in $[-7,7]$, which encloses the calculated frequencies and their shifts by $\pm2\pi$. At the first delay $7/3+0.75<\pi$. Tripling or doubling the delay then gives an angular uncertainty at most $4\cdot0.75<\pi$ about the preceding midpoint. Lift to the nearest turn and intersect with the resulting interval of half-width $0.75/t$. Reject empty intersections. The final width is at most 0.000023.

The one-record comparison distinguishes a shift of both lines by $2\pi$ that preserves every other sampled delay. A shift by $6\pi$ preserves every integer record, including the longest delay. The simultaneous Hamiltonian and the ordered step's choice of eigenangle supply the frequency branch. Increasing the duration sharpens the interval on that branch.

| Dwell | Exchange gain | Exact gap to eight places | Enclosure of all four simulated single-switch intervals |
|---|---:|---:|---:|
| Simultaneous | 1 | 0.14038820 | 0.140384 to 0.140391 |
| Ordered | 1 | 0.14024755 | 0.140230 to 0.140254 |
| Simultaneous | 1/2 | 0.15450850 | 0.154502 to 0.154521 |
| Ordered | 1/2 | 0.15444375 | 0.154432 to 0.154451 |

The changed gain preserves the alphabet, geometry, charge shifts and symmetry. The seeded counts check the reader under the given preparation and phase model. They contain no independent Collider acquisition of the dwell.

## Which changes break the result?

**Unrestricted field.** Reopen the eleven links. Write $T$ for S with both signs reversed and $V(X,Y)$ for static field energy at the two roots. All four words are exchange stationary. The interaction

$$
V(S,S)+V(T,T)-V(S,T)-V(T,S)
=-\frac14\sum_{ij}s_i s_j R(i,j)
$$

uses $s=(-1,-1,1,1)$ at each fixture in contact order. Here $R(i,j)$ is unit resistance between the indicated owners on the two different fixtures. The identity follows by polarizing the squared minimum flow for the two changes $3s$. The [integer field bounds](../../row_22/relaxed_potential.py) put it between $-0.02115613418$ and $-0.02115613349$. The same combination is zero on the restricted aperture. Even with the links closed, putting the negative switch at one fixture and the positive switch at the other with both roots neutral requires an exterior flow. Its static cost above the local terms is $R(3569,3702)/4$ between $1.83907272175$ and $1.83907272180$.

**Native bridges.** At the unrestricted contacts $(235,234)$ and $(726,732)$ the loading roots are 232 and 681. The archived inputs both have loads $(0,2)$, with first-owner currents $-3$ and 0. The near stock of the second contact also has a parked neutral leaf at 727. These are native bridges with all compensating colours outside. Prepare one lower on each tested contact in separate experiments. For removal put $U$ on the root and colours on the first three addresses below. For addition put $L$ on the root and colours on all six, repeating labels 1, 2 and 3. Other spectators are neutral.

| Root | Exterior compensators |
|---|---|
| 232 | 148, 244, 180, 151, 212, 168 |
| 681 | 686, 683, 674, 687, 680, 682 |

For either experiment the exterior field is unchanged by the transfer. With one lower, the stem reads 3 and the contact reads 0 or 3. Preparing $L,L$ changes these to 6 and 3. Preparing $U,U$ gives 0 and 0. Against the stationary one-lower line this gives $1-\epsilon=0.89038820$ for addition and $-1/4-\epsilon=-0.35961180$ for removal at unit gain. The two experiments have different compensating backgrounds. They test sensitivity to placement.

## Which energy does the root identify?

Adding a root splitting $u$ per lower during the dwell shifts the positive and negative readings by $+u$ and $-u$. An extra term $aE$ on both oriented stems shifts them by $-3a$ and $+3a$. Their sum during the dwell is $(u-3a)n_r$. On the calibrated frequency branch the mean of the two single-switch readings isolates $\Delta$ and half their difference isolates $u-3a$. The pair line alone loses the difference. A linear term active during loading also changes the measured idle phase.

A local energy assignment proportional to conserved charge has a different effect. For each region $X$ add $-\mu Q_X/3$ to its assigned energy, counting the colours in their own arms. Gauss's law gives

$$
-Q_A/3=n_a+n_b-1=E_{ra}/3,\quad
-Q_B/3=n_d+n_e-1=E_{rd}/3,\quad
-Q_r/3=n_r.
$$

These terms sum to zero on **every** balanced word, including the double and vacancy inputs when $n_i$ counts a lower in the double. The [cut check](test_balanced_arm.py) verifies this before and after the writes. The total generator, both idle phases and all returns are identical. In I the root's $+\mu$ cancels B's $-\mu$. In S the assignment adds $\mu$ to A and subtracts it from B.

The stated flux and parity meters have fixed definitions. Requiring the two assigned local energy operators to transform into each other under the proved contact involution selects $\mu=0$ in this family, since S is fixed and its two excesses must agree. Conjugation of the total generator alone allows every $\mu$. Thus the single-switch tests measure a transfer against the specified weak root and check the equality of the local meter readings. An absolute energy for a lower above vacancy or an electron rest mass independent of that instrument does not follow.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.balanced_arm"
python -B -m unittest "$pkg.test_balanced_arm"
~~~
