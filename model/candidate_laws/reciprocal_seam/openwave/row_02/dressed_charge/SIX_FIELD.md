# Can three charged placements carry the whole exchange record?

Observer **1557806857** compares three cycles in each order. Both arms restore the weak labels and transport exactly the same total charge on every link. A three-placement unitary with the registered permutations and any fixed phases predicts zero minus flags. With the three enrolled faces active the same controller predicts **0.23081795**. The outgoing electric field retains information about the route. An exchange sign alone cannot account for this comparison.

These are probabilities on commissioned replicas. The [Collider enrollment](../electron_weighing/free_scale/README.md) fixes the rank-49 booking at 1557806150 and 1557806151 in `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The preparations, control, gates and terminal counters below are supplied. The archive contains no acquisition of this experiment.

## Charge and the remote comparison

Omit the common prefix 155780. Take the [tree loader](six_charge.py) with hub 6857, tips $A,B,C=(6150,6862,6859)$, inner owners $(6151,6863,6858)$ and outer owners $(6148,6861,6905)$. Start with 0 and 6 at the first tip and inner owner, colour 1 at B, the weak lower at C and colours 2 and 3 at the remaining inner owners. Supply outer colours 1, 2 and 3. Other owners are vacant. After the strict repair, move the label at 6151 to B by transposing the endpoints of the path through A and the hub. Swap B with the hub, wait five comparisons and swap back. Each comparison includes one c4 step with $h=1/3$. The count of 13 is a booking count on the participating readers.

The two strict collars have equal weight. Within each, the amplitudes for the upper to finish at A and B have opposite signs and equal magnitude. Keep both paths unread. The hub, tips and inner owners enclose $-3$ thirds of $e$ in either case. Colour permutations leave all electric writes unchanged. The fixed colour labels suffice for these records. A coherent colour singlet would require its own preparation.

Use the 36 enrolled edges and the oriented boundary $C_f$ of all three hexagons. For the compact preparation extend the tree flux by zero and use its value $F_0$ as the electric mean, with zero magnetic mean and [c5 vacuum covariance](PATH_CLOCK.md). This is a displaced vacuum since $C_f^\mathsf{T} F_0=(-2,0,0)$. The sharp transport $F_t$ adds every booked electric write to $F_0$. The active field also evolves between those writes. The table gives the compact transport at the three terminal placements, before adding that evolution.

| Upper | $C_f^\mathsf{T} F$ | Nonradiating energy | Face energy |
| --- | --- | --- | --- |
| A | $(6,0,0)$ | $7/17$ | $35/204$ |
| B | $(3,0,0)$ | $147/272$ | $35/816$ |
| C | $(0,0,0)$ | $7/12$ | $0$ |

Each row sums to $7/12$. The incidence matrix $D$ has rank 31. The three face columns leave two more circulation directions in $\ker D$. Write $P$ for the orthogonal projector onto the face columns and $H$ for the projector onto $\ker D\cap\ker C_f^\mathsf{T}$. Nonradiating energy includes **both** the gradient and $HF$, with total $\|(I-P)F\|^2/36$. Face evolution preserves these components. Material transport can change them. Equal material endings here fix every accumulated sharp write because all currents run on a tree. The [calculation](six_charge_field.py) checks this equality before forming overlaps.

On separate copies after loading, the tips read the upper and **6886 and 6887** compare opposite electric readings. Conditional on A or B, the first owner's mean in thirds is respectively $-0.28135036$ or $0.10400746$. Both conditional variances are 4.06454385. The positive sign probabilities are **0.44450628** and **0.52057198**. A common unread coin cannot erase this distinction. Each joint probability with its upper address is half the corresponding conditional probability. The field quadratics above vacuum including the active response are 0.51114094 and 0.77675791. They include the support and loading work.

## Can the six owners transfer their charge and recover it?

On a new copy supply an upper $U$ at the hub in place of its vacancy. It travels and returns during loading. Both stocks read zero charge, so every electric write and phase is unchanged. The six owners are the three tips and three inner owners. Their charge is $-e$ after loading. The hub now belongs to the apparatus. Use the [seven-comparison colour selector](SIX_CHARGE.md#preparing-the-inner-colour-singlet) before the strict preparation. The sign herald has probability $1/6$. Condition the following probabilities on this herald. Preserve both strict collars and leave the location of the upper unread. The [calculation](six_charge_field.py) inverts the common seven steps and verifies the forward replay in rational arithmetic to reach the compact mean before loading. Starting at the compact mean **before** colour selection instead gives the uncorrected control below. The weak detector by itself gives the same readings for matched sharp colours.

The hub prepares a uniform coherent selector over the three tips and fully swaps with the selected tip. Include one field step. Read whether the selector returns to its uniform vector and whether the hub now holds $L$. This joint hit means the six owners are neutral and the hub has received $-e$. On a hit, keep the same material and field, wait $n$ extra field steps and use a fresh uniform selector in the same way. The second hit requires the hub to return to $U$. The two probabilities $p$ and $q_n$ count the first hit and both hits, respectively, per accepted colour preparation.

| Preparation | $p$ | $q_0$ | $q_3$ |
| --- | ---: | ---: | ---: |
| Near tree, no faces | $1/9$ | $1/81$ | $1/81$ |
| Compact mean at strict booking | 0.13407019 | 0.02493017 | 0.02351277 |
| Uncorrected colour preparation | 0.13638314 | 0.02603239 | 0.02471866 |
| Farther returns, compact mean at strict booking | 0.13503171 | 0.02557118 | 0.02417901 |

To see what the selector measures, label the charged inputs by the lone $U$ and the neutral outputs by the lone $L$. For different indices $i,j$ exactly one swap takes $i$ to $j$. For $i=j$ none does. Each accepted route contributes amplitude $1/3$ from the two selector overlaps. Include the prescribed electric translation. In frames relative to the endpoint sharp transports, the successful matrix before the common final evolution is $M/3$ with $M_{ji}=1-\delta_{ji}$. Lowering uses $M^\dagger/3$. Without the uniform projection, the probability of transfer is $2/3$. No transfer with uniform acceptance has probability $1/9$, and no transfer with rejection has probability $2/9$. The other transfer outcomes have total probability $2/3-p$ on the first attempt. The same split applies at the second, multiplied by $p$ and with $q_n$ joint hits.

Under a common weak frame, $M$ is the restriction of $J_+=\sum_i |U_i\rangle\langle L_i|$, with the reverse coming from $J_-$. Independently of this interpretation $A=M^\dagger M=I+\mathbf1\mathbf1^\mathsf{T}$ has eigenvalue 1 on the two zero-sum modes and 4 on the symmetric mode. Thus $p$ is $1/9$ on either doublet, $4/9$ on the quartet and $2/9$ on a sharp placement or the dephased strict pair. For the coherent pair with residual field overlap $c$ after aligning the transports, $p=(2-\operatorname{Re}c)/9$. The last step cancels between histories reaching the same terminal word. The compact panel gives doublet weight $(4-9p)/3=0.93112276$ **in these aligned frames**. This measures a charged-to-neutral matrix element with a compensating reservoir. Identifying a genuine weak symmetry requires the common frame, its transport and the action on the other degrees of freedom.

In particular, $A^2=5A-4I$. If the intermediate evolution preserves the two eigenspaces of $MM^\dagger$ on the neutral outputs and the reverse meter uses the same frame, then $q_n=(45p-4)/81$ for every wait. This predicts **0.02510072** on the compact panel. The actual field step depends on the intermediate word. The calculation retains the residual displacements in the eight returning histories and sums only equal final words. The measured projector would therefore depend on when the comparison is made. The static interpretation fails even though the one-step matrix agrees.

For $n=3$ score each copy by $\mathbf1_{\rm both}-(5/9)\mathbf1_{\rm first}+4/81$. The mean is zero under the static identity and $-0.00158795$ on the compact panel. The score has range one. For $2^{23}$ independent accepted copies the chance of an error larger than 0.00057 in the mean is below 1% by Hoeffding's inequality. A cut at $-0.0008$ separates the two predictions on this event. These are prospective sampling bounds for the stated preparations. The responses leave spatial spin, fermionic exchange and lepton family unresolved.

## A comparison that restores every label

Let $X$ exchange A and B and $Y$ exchange B and C. For a pair $(i,j)$, move each tip other than $i$ to the hub and back in tip order. Swap the hub with $i,j,i$ in succession. Repeat the initial padding. Withholding the middle swap gives the reference. All eleven bookings include their field step. The hub prepares an equal coherent control of two schedules and reads its minus output. The phase convention gives $p_-=(1-\operatorname{Re}c)/2$ for the total left-right overlap $c$. A quarter-turn of the right arm gives $(1+\operatorname{Im}c)/2$. Identical schedules calibrate these readings at 0 and $1/2$.

| Preparation | Withhold vs X | XY vs YX | Three XY vs three YX |
| --- | ---: | ---: | ---: |
| Charged tree only | 1 | 0.75 | 0 |
| Compact, faces active | 0.89031195 | 0.64420941 | 0.23081795 |
| Start at $(I-P)F_0$ | 0.87142864 | 0.63384138 | 0.23266367 |
| Start at $(I-P-H)F_0$ | 0.92978329 | 0.61726967 | 0.23266367 |
| Outer colours one link farther | 0.88148346 | 0.64123145 | 0.23095938 |
| Neutral control | 0.84876967 | 0.69654344 | 0.09759970 |

Read schedules left to right. The two changed initial means keep the same covariance. The farther owners are 6192, 6853 and 6910. The neutral control uses an upper at C, vacant outer owners and the 21-comparison neutral loader. All rows retain the strict relative sign. The [path calculation](PATH_CLOCK.md#full-field-calculation) applies the electric scalar and the ordered Weyl displacements after each comparison. Pair only equal final material words in the overlap and include their signed weights. For the compact charged cycles the quarter-turn minus probability is **0.52258439**, giving visibility **0.54025560**. The [independent calculation](test_six_charge_field.py) uses the raw 36 electric and three magnetic coordinates and their ordered commutators.

## Bound independent of a fitted exchange phase

On three orthogonal placements the booked permutations allow an arbitrary fixed phase per input per gate. Three XY pairs visit every input once at X and once at Y. Three YX pairs do the same, with identical endings. Both therefore multiply every placement by the same product of phases. Even a minus sign on every transposition cancels. This argument assumes the calibrated permutations and no additional memory. If each implemented gate differs from its fixed unitary by at most 0.05 in operator norm, telescoping six gates per arm bounds the minus amplitude by $6(0.05)$ and the probability by 0.09.

For each starting tip after loading, compare the two 79-record histories. Their compact transport difference $f$ vanishes at the end. Write their electric difference as $f+C_f u$ and magnetic difference as $b$. With $G=C_f^\mathsf{T} C_f$, start at zero and iterate

$$
b\gets b-h(C_f^\mathsf{T}f+Gu),\qquad u\gets u+hb.
$$

At the end the exact quadratic $Q=(u^\mathsf{T}Gu+b^\mathsf{T}b-hu^\mathsf{T}Gb)/36$ exceeds **2.97** at A and **2.08** at B, for either compensator distance. The common initial field cancels. For the displaced vacuum $Q=\sum_j\Omega_j|\Delta z_j|^2$ in coherent coordinates with $\Omega_j=\sin\theta_j/h\le3$. The conditional overlap magnitude is $\exp(-\|\Delta z\|^2/2)\le\exp(-Q/6)$. Averaging the two bounds gives visibility below 0.66 even with arbitrary phases. The cubic Taylor lower bound on $\exp(Q/6)$ suffices. Thus **$p_->0.17$** regardless of a fixed phase calibration.

For 4,096 independent replicas at each of the two cycle phases, Hoeffding's bound gives simultaneous error below 0.028 with probability above 99%. At zero control phase a cut at 0.13 separates the two bounded predictions on this event. These are sample sizes for a proposed measurement. Controller noise, a changing calibration or extra unresolved modes require separate controls. The comparison establishes sensitivity to the field history. Spatial spin, exchange of two complete excitations and a rest energy remain separate questions.

## Can later bookings erase the field record?

There is an exact restriction for any two equal-length paths on the driven links above with a common start and equal terminal sharp transport. Take one comparison or wait and one positive c4 step per record. The difference of the two current writes at record $t$ obeys $C_f^\mathsf{T}\delta j_t=(x_t,0,0)$. Only the first face touches these driven links. All $x_t$ are integers of magnitude at most eight, twice the charge range. Currents invisible to this projection remain tied.

The face mode $(1,-\sqrt2,1)$ has eigenvalue $6+\sqrt2$ under $G$. Its electric kick is proportional to $x_t$. The c4 rotation $z$ satisfies $z+1/z=(12-\sqrt2)/9$. Thus $\mathbb Q(z)$ contains $\sqrt2$, and the nonreal $z$ is quadratic over $\mathbb Q(\sqrt2)$. Its primitive irreducible polynomial is

$$
81z^4-216z^3+304z^2-216z+81.
$$

Equal final displacements would require $\sum_{t=1}^N x_t z^{N-t}=0$ after removing a common final rotation. By Gauss's lemma the first nonzero coefficient would be divisible by 81. Hence **any difference in this projected current history survives every finite continuation** within the stated controls. This covers waits and repeated cycles. A field inversion or a different driven aperture falls outside the proof.

The owners 6886 and 6887 can detect the difference using fresh replicas of each route. Once the sharp transports agree, the remaining difference has coordinates $(u,b)$ as above. Write $T$ for their free step and $r=(0,0,1,0,0,0)$ for the oriented remote reading. Stacking $rT^k$ for $k=0,\ldots,5$ gives determinant $-1/14348907$. Thus at least one of the first six electric means differs. This gives no uniform precision guarantee for arbitrary histories. For the compact charged cycles, condition on the returning upper at A or B and read after three more free steps. The respective positive sign probabilities are **0.79831 and 0.69793** on the forward route, **0.19417 and 0.18464** on the reverse. These readings use separate copies from the coherent control.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.six_charge_field"
python -B -m unittest "$pkg.test_six_charge_field"
~~~
