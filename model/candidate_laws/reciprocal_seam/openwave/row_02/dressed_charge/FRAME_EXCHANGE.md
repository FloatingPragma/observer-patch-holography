# Can the same line show spin, exclusion and an exchange minus?

**Yes, with a prepared neutral reference.** One receiver can see the [slow spinor](FRAME_TURNS.md), a zero at equal orientation and a minus on exchanging two activations. Reversing the neutral preparation interchanges the two insertion ports and changes the exchange sign. Both settings leave the stationary energy unchanged. These controls distinguish the response of the complete instrument from an intrinsic assignment to the charged line.

[Calculation](frame_exchange.py) · [Independent replay](test_frame_exchange.py) · [Charged routes](FRAME_ARMS.md) · [Neutral register](FRAME_NEUTRAL.md)

## One preparation for all three counts

Use Level 4 of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the 1,177 charged-arm owners and the 160 additional neutral-register owners attached at 3010–3011. Prepare the same thirty strict services and neutral words on fresh replicas. Keep all shutters in the combined booking. The incoming mobile regions are vacant. Lower singles are parked at the stores. Supply coherent controls, the choice of alternating or symmetric neutral preparation and a matched c4 step for each comparison on the clock at entrance 663.

Compress every active standing line to its entrance before turning or moving it. Inactive mobile sites are vacant. Restore the lines on release. A slot is active precisely when its lower is out of the store and the corresponding neutral word is blank. In increasing order of active slots withdraw the labels $1,\ldots,k$ to custody, for $k=0,1,2$. This fixes the phases of the basis. Closed neutral routes carry zero current. The selected standing energy above the all-parked reference is $k/4$ in both preparations. The register adds no electric or released exchange energy. The controllers do work during preparation and transport.

For each turn move the neutral words to the same destinations as the slots. The 9,715 neutral comparisons fit inside the 2,221,110 charged routing comparisons. The two sets of moves have disjoint support and leave the stem untouched. All 120 destination permutations are even. The [complement phase](FRAME_NEUTRAL.md#complement-phase) is therefore the sorting sign of the active slots for the alternating preparation. At one activation this sign is always positive. At two, the chart phases multiply and the sorting sign gives precisely $\bigwedge^2 U_g$. The tests reconstruct the phases from the complementary word orders on all 435 pairs for every turn.

## What happens at a second insertion?

First request label 1 at north, slot 4, and require it in custody. This succeeds with probability $1/30$. Activate that arm and select the slow plane with probability $1/147$. The resulting normalized amplitudes are $u=\sqrt{15}\,P|4\rangle$. Keep the other outcomes as failures. For a second insertion supply a control with amplitudes $v=\sqrt{15}\,P|y\rangle$ prepared from the same calibrated turn matrix. It sets which site to address. This is a declared preparation of the measuring instrument.

1. In branch $j$ move neutral word $j$ to the second store and require label 2. Book all 335 comparisons even on a repeated site, which always fails. For $j$ distinct from the first site $i$ the label succeeds with probability $1/29$. Activate $j$ by exchanging its entrance and store. The first activation pays the same holding cost in every branch.
2. With the two charged sites occupied, reversibly recode the address into a bit telling whether the newly addressed site is the smaller or larger one. The unordered occupied pair and this bit recover the address. Clear scratch registers and recombine the bit in the plus and minus basis. Record both ports. Recording which insertion went to which site would destroy the interference.
3. At $i<j$ the plus amplitude in the alternating preparation is $(u_i v_j-u_j v_i)/\sqrt{58}$. The minus port has a sum instead. The signs follow from withdrawing the two labels in opposite orders. Symmetric preparation interchanges the ports.

Writing $z=x\cdot y$ with $x$ north, the turn probabilities give $h=|u^\dagger v|^2=(1+z)/2$ and $s=\sum|u_i v_i|^2=(1+z/3)/30$. The probabilities conditional only on the first preparation are
$$
p_+=(1-h)/58,\qquad p_-=(1+h-2s)/58,\qquad p_\mathrm{fail}=1-(1-s)/29 .
$$
Thus the zero is interference at a specified port. The other port still accepts pairs. At opposite orientations the plus rate is $1/58$. Every nonzero alternating plus output occupies the same one-dimensional exterior square of the selected plane. The unitary turns restrict to determinant one there, checked by applying each turn to the pair. The probability of finding the occupied pair at $i<j$ is $(1-x_i\cdot x_j)/450$ for the unit bearings $x_i,x_j$. Each arm has marginal occupancy $1/15$.

| Second slot | Alternating plus | Alternating minus | Other outcomes | Symmetric plus | Symmetric minus | Other outcomes |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0 | 2184 | 63352 | 2094 | 0 | 63442 |
| 0 | 263 | 1845 | 63428 | 1939 | 258 | 63339 |
| 16 | 1169 | 1108 | 63259 | 1077 | 1190 | 63269 |

These are simulated multinomial counters on 65,536 first preparations per setting, seeds 2959664 and 2959663. A simultaneous 99% Hoeffding radius for all 18 frequencies is $\sqrt{\log(3600)/(2\cdot65536)}<0.008$. The exact zero follows from the amplitudes. The counters alone give a bound.

## Compare two closed routes

On a fresh successful opposite pair, read its unordered positions. For example, 4 and 16 occur with probability $1/225$. Move the occupied slots to 2 and 26 with a joint permutation of charged and neutral addresses. Use the same initial permutation for both routes. After this position reading the input to the exchange is sharp. The comparison tests the transport of the two activations. It does not test preservation of their original superposition along the path.

Use 2 as hub and 1, 3 and 26 as A, B and C. Compare the [matched words](SIGNED_FORK.md) `AAACBACCCB` and `ACCABCAACB`. Each letter transfers the hub and one neighbouring slot, moving their neutral words in parallel. At the end of each transfer one of those two slots is active. The echo moves other charges transiently. The paths have the same multiset of completed placements, 51,060 comparisons and integrated squared reading 208,562,420 each. The first path exchanges both active origins and two spectator labels. The second restores all four. Origin markers belong on calibration copies only.

The charged word, custody and every field agree at the output. The exchange of the two neutral labels gives minus with certainty for alternating order and plus for symmetric order. Keeping a record of the two different orders destroys their overlap and gives equal ports. Leaving the register fixed for the entire closed comparison gives plus even with the alternating input. In that last control the neutral blanks need only match the charged positions at the endpoints. This dependence on the neutral apparatus survives perfect electric matching. Neither the sign nor the selected energy establishes an electron identity on its own.
