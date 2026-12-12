# Do the lengths of the branches set the three gaps?

On this three-tag comparison **a common tree fixes both electric gaps**. Changing its compensating field can move the energy zero or destroy the sharp readings. It cannot tune the gaps while keeping the three labels sharp. At the measured charged-lepton spacing the tree would need at least **642 links on one path**. Every shortest-path tree from the central receiver of this camera has paths of at most 188 links.

[Arithmetic and polarization proof](Distances.lean) · [Finite comparison](compare.py) · [Results and manifest digests](readings.json) · [Four actual circuits](../nine_electric/README.md) · [Full field with extra records](../nine_echo/README.md)

## The readings

In the common charge frame label nine weak positions 0 through 8. Exactly four report upper. The others report lower. Fixed positive references bring the enclosed charge to $-e$. Let $ij$ denote uppers at $i,j$ in a local group of five. On the left, the two unnormalized preparations are
$$
a=02-03-12+13,\qquad b=01-23-04-14+24+34 .
$$
The right preparations relabel $(0,1,2,3,4)$ to $(5,6,7,8,4)$. Combine $a$ on both arms, $b$ only on the left or $b$ only on the right. The shared position 4 is upper only when it appears in the written word. These three signed columns occupy 16, 24 and 24 disjoint words. All pass the common weak lowering test. Compare them in that order.

Among diagonal functions of degree at most two on the 126 words, the pair indicators span 36 dimensions. Equating the values on each of the three supports leaves eight. The three readings have rank three in this space. The geometry of the field matters. For functions of degree at most one, the only surviving direction is the constant. The calculation checks both ranks over the rationals.

## Why the reference cancels

Freeze one of the four split readings of the opposite arm. In the common tree frame write $X_{ij}=F+v_i+v_j$, with $v_i$ the change in flux due to an upper and $F$ the common remainder. The diagnostic electric work is $E_{ij}=\|X_{ij}\|^2/36$. A fixed circulation is allowed in $F$. Sharpness gives
$$
 E_{02}=E_{03}=E_{12}=E_{13}=A,\qquad
 E_{01}=E_{23}=E_{04}=E_{14}=E_{24}=E_{34}=B .
$$
Polarizing first on $01,23,02,13$, then on the other crossing and finally on $04,23,02,43$ gives
$$
36(B-A)=\langle v_0-v_3,v_1-v_2\rangle
=\langle v_0-v_2,v_1-v_3\rangle
=2\langle v_0-v_3,v_4-v_2\rangle .
$$
The calculation tests both arms and all four held words. These equalities do not depend on an origin for the energies. They predict the changed-compensation control on the 25-owner and 31-owner circuits.

Divide each slope difference by three to get an oriented unit path. At one edge, mark the positions on either side by zeros and ones. The first two overlap products on this edge are $(0,0),(1,1),(0,-1)$ or $(-1,0)$. The nonzero cases require different two-against-two partitions of positions 0 through 3. A tree cannot have two such partitions. Removing one edge leaves every other edge in just one of the two components, so the second split must keep the other component together. The equality of the two sums therefore leaves only the positive split $01$ against $23$ or no split. The two sums count the common segment with nonnegative sign. The last inner product then forces that segment to have even length $2d$. The gap is $d/2$.

On the two arms the sorted readings are therefore $A,A+p/2,A+q/2$ for integers $0<p<q$ whenever all three differ. The measured [laboratory fraction](../independent_energy/five.json) is inside $[0.0591876,0.0591937]$. This interval lies strictly between $10/169$ and $9/152$. Both $169p-10q$ and $9q-152p$ must be positive integers, and
$$
q=152(169p-10q)+169(9q-152p)\ge321.
$$
The fraction $19/321$ passes the arithmetic comparison. No placement is inferred from this fraction. At least $2q$ links must occur on one path of any successful tree. Reversing the energy order replaces $p$ by $q-p$ and leaves this bound unchanged.

The portable camera of the [Level 202 release](../defect_histories/README.md) contains 10,153 owners in the component of 1569394661. The farthest recorded shortest distance from that owner is 94. The sorted breadth-first tree has diameter 186. Every shortest-path tree from this owner has diameter at most 188, and even a different root in this component gives at most 376 by the triangle inequality. This excludes the measured gap fraction **for these tags on such trees**. It makes no claim for an arbitrary winding route, a resolved field mode, a separately coupled excitation or a larger observation region.

## Can a small perturbation lower the observed work?

Keep the total charge and the weak doublet. In the electric apparatus use coherent comparisons of permutations against idle, with other dynamics parked during the perturbation. On the active arm, each odd or even comparison gives the projector $(I\mp S)/2$. For two pairs in a row of the table, $S$ exchanges both pairs under one flag.

| Pairs | Flag | Gain |
|---|---|---:|
| 24 | odd | 2 |
| 12 and 34 | odd | 4 |
| 13 | odd | 2 |
| 13 and 24 | even | 2 |
| 04 and 12 | even | 2 |
| 01 | odd | 1 |

Enable the summed generator only with both pairs on the opposite arm odd. This coherent condition leaves the third tag alone. In the normalized basis $a,b$ the generator is $6I-\sqrt6\,\sigma_x$. The calculation applies the full permutations on all 126 words and checks both arms, including the unused tag. The probability of a change is $\sin^2(\sqrt6\,t)$ at supplied action $t$. Starting on either higher line the mean work drops by its gap to the lowest times this probability. The change can be arbitrarily small. The same action on the lowest raises its mean. Individual transposition terms on the active five positions, even with arbitrary real gains, cannot mix this pair while preserving its two-dimensional span. The joint flags extend the experiment.

Consequently the two higher lines are not minima against this enlarged class of comparisons preserving charge and the weak response. If a separate family record must be conserved, the pulse changes that record. A spontaneous transition or a lifetime does not follow from a commissioned pulse. [Five-position minimum test](../../../../openwave/row_11/README.md)

## Replay

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.charged_lepton_comparison.nine_tags.compare ../large-defect-collider --verify
~~~

The script checks the camera hash and both release manifest hashes against the [signed relay receipt](../independent_energy/seven_relay.json). The [electric replay](../nine_electric/README.md) checks the raw archive rows and the endpoint exchanges.
