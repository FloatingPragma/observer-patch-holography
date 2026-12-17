# A local electric reading reveals that both pairs changed places

**2a · The comparison.** Change only the colour at D on a fresh release. A measures the electric reading on AB at its fifth continuing write. Every initial charge and every initial link distribution agrees. The probability of seeing the lower at A changes from .4219651 to .4372347. The comparison also works with two preparations that agree even on all the initial single-site colour readings.

**2b · What A can infer.** The two local frequencies predict a joint event on separate copies stopped three writes earlier. Both weak partners have moved out to AD and both named colours have moved in to BC with probability **.24992985**. A can distinguish both weak orders and predict an upper arrival at the other end E. No field continuation or fitted speed is used.

[The release](BIRTH.md) · [Receipt](strand_response.json) · [Interval replay](strand_response.py) · [Independent checks](test_strand_response.py) · [Lean](StrandResponse.lean)

## Exactly which release?

Use the [ABCDE opening](opening.json) on release 20261203-electric-seams-v1, Level 202 radius 3,000, seed 2026120202. Manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. Holders A through E are 1597171498, 1597171509, 1597171517, 1597171519 and 1597171516. The archive supplies the opening, contacts and priorities. The colour preparations, release and fresh-copy predictions below are finite follow-ups.

The strict comparison at BC starts with a double and a vacancy. Give A, D and E the three distinct colours **2, 3 and 1**. This changes the common-colour preparation of the earlier experiment. Keep the same zero exterior and electric readings \(1,-2,-2,-1\) before the strict write. Both collar outcomes yield the same normalized odd weak order up to an overall sign. Use both. The resulting two BC readings are +1 and −2 with equal probabilities. The comparison keeps these electric changes with their respective weak orders.

After release the registered free visits are BC, then AB and CD together, then DE, periodically repeated. Prices are the sum of the four squared electric readings divided by 108 at every visit, including idle contacts. Each active contact adds \((\pi/4)(I-S)\) for the swap \(S\) with its electric shift. The [registered sector](../../dynamics.py) has 120 words when the colours are distinct. No transfer is booked during release. Count all continuing writes from the local release record, including waits. Matched stopping is supplied. No field clock conversion is required.

## Two ways to carry out the comparison

A needs only the terminal AB value in its own outward orientation. The outcomes −3, 0 and +1 distinguish lower, upper and colour. A cannot see which colour it holds through this instrument.

| AD preparation, with colour 1 at E | A lower at five | A upper at five |
| --- | ---: | ---: |
| 23 or 32, each a separate launch | .42196511 | .33629781 |
| 22 | .43723465 | .33467018 |
| Even sum of 23 and 32 | .43723465 | .33467018 |
| Odd difference of 23 and 32 | .40669557 | .33792543 |
| Order recorded and result discarded, equal weights | .42196511 | .33629781 |

* **Two sharp launches.** Use 23, then replace 3 at D by 2. No relative-phase preparation is needed. Use the two tagged positions for the target event in the original 23 launch only. The duplicate-colour launch is a calibration. The first route by which D can affect A uses CD at two, BC at four and AB at five.
* **Relative sign.** Supply the normalized even and odd combinations of 23 and 32. Both have identical local colour distributions and the same distribution of *all* jointly measured initial labels and electric readings. At write five the sign becomes distinguishable at A. A relative quarter turn instead gives the dephased answer. There is no inference of an arbitrary complex phase.

To see the equivalence, interchange every 2 and 3 in the labelled sector. The visits and weak detector commute with this interchange. Even and odd contributions do not interfere in the reading. A sharp order has equal weight in the two. More generally the only visible parameter of a colour preparation on these orders is the real expectation of interchange. On the even subspace send each normalized equal sum to its word with both colours 2. This is an isometry intertwining all the swaps, prices and weak readouts, including a swap of the two colours themselves. Hence the even probability is the 22 probability. Write \(\Delta_q=p_q^+-p_q^-=2(p_q^{22}-p_q^{23})\), for charge \(q=-3,0\).

## Which two histories interfere?

Let \(r_q\) be the probability of charge \(q\) at B after the first free visit. No intermediate reading is taken in the inference. Put
\[
 g=\pi/4,\quad w_x=\sqrt{g^2+x^2/4},\quad
 R_x=\cos w_x-i(x/2)\sin(w_x)/w_x,\quad
 T_x=g^2\sin^2(w_x)/w_x^2 .
\]
For a price increase \(x\) on exchange, the two stay amplitudes after removing the common phase are \(\overline{R_x},R_x\). The transfer probability is \(T_x\). For AB at two, BC at four on the history in which AB stayed, and CD at two, the respective price differences are
\[
 d=(q^2-1)/108,\qquad e=(4-(q+1)^2)/108,\qquad h=((q+2)^2-4)/108 .
\]
At two the AB and CD transfers are disjoint. The joint crossing with charge \(q\) at A has probability \(J_q=r_q T_d T_h\).

At write five the simultaneous CD has no effect on the terminal A marginal. List moves after the initial BC visit as bits in the order AB, CD, DE, BC, AB. To contribute to the sign difference, a final word with charge \(q\) at A must be reachable from both starting AD orders. [Enumerating all bits](test_strand_response.py) gives just these alternatives, with \(q\) at B after the first visit.

| Starting AD order relative to the final colours at BC | Move bits |
| --- | --- |
| Same | \(0,1,z,0,1\) |
| Same | \(1,1,z,0,0\) |
| Reverse | \(1,1,z,1,0\) |

The last two paths have exchanged both pairs at two. The colours meet on BC at four. Their exchange phases are \(\lambda_+=1,\lambda_-=-i\). The first path has the same common transfer factors, including one AB move, and acquires the BC stay amplitude instead. On all three paths the other weak label reaches D at two. The DE visit contributes the same factor at fixed \(z\), which disappears on summing over \(z\). The crossed paths pay the changed idle AB price on visits three and four. After cancelling common phases the sign-sensitive contribution is
\[
 J_q|N+\lambda_\pm M|^2,\quad
 N=\overline{R_dR_e}\exp[-i(g+e/2)],\quad M=R_d\exp(-2id).
\]
It follows that
\[
 \Delta_q=F_qJ_q,\qquad F_q=2\operatorname{Re}[(1+i)\overline N M].
\]
This proof applies to arbitrary common preparations on the two weak orders independent of the colour choice. The full numerical comparison uses the strict odd launch. The independent matrix check tests the identity on the entire two-dimensional input space, including coherence between orders.

## Predictions and controls

| Charge at A after the joint crossing | \(F_q\) | Recovered \(J_q\) | Withheld \(J_q\) | Charge at E after three writes | Predicted and withheld E rate |
| --- | ---: | ---: | ---: | --- | ---: |
| Lower | .24019832 | .12714111 | .12714111 | Upper | .12720085 |
| Upper | −.02651101 | .12278875 | .12278875 | Lower | .12273108 |

E can first see the other weak label at three. Its rate is \(r_qT_hT_{d'}=J_qT_{d'}/T_d\), with \(d'=((-3-q)^2-1)/108\). Thus the lower response alone predicts the upper arrival at E. It also gives \(r_{-3}=.50884135\). Since \(r_0=1-r_{-3}\), the upper contrast at A is then predicted to be −.00325525. Neither the upper terminal reading nor E's report is needed to fit this prediction.

At two the weak sites are AD and the two named colours are at BC on the inferred event. Under the [centre and half-separation comparison](BIRTH.md), the planar centres coincide. The weak pair's half-separation grows by .80277151 material units and the colour pair's shrinks by the same amount. This identifies an exchange of two sets of sites through a terminal response. It supplies no individual crossing record, metric force law or evidence that an internal size is an independent direction of ordinary space.

* **Intermediate record.** Ask only whether A holds a weak label after write two, and discard the result. This distinguishes the first history from the other two. Both signs give the same terminal probabilities, .27891853 lower and .22103447 upper. The interference used by the inverse is lost.
* **Price.** In a diagnostic calculation remove the electric price while retaining the exchange. Both \(F_q\) vanish. The joint crossing still occurs with probability \(1/4\). The fifth-write test would miss it.
* **Reverse influence.** Keep the distinct colours and record the initial BC weak order or leave it unrecorded. At write fifteen E sees a 2 or 3 with probability .37803997 or .33114906 respectively. This is an aggregate reading on the named colour pair. The two initial electric histograms agree.
* **More distant control.** Change only E from colour 1 to 3. A's lower response agrees through write seven and changes from .20517233 to .14565217 at eight. The first route is DE at three, CD at five, BC at seven and AB at eight. These are order constraints on contacts of the release. They do not calibrate optical time.

## Can A measure the electric coefficient?

There is a separate inverse check in the receipt. Keep the exchange angle and the quadratic price family, now with an unknown common coefficient \(k\in[0,1/32]\) in place of \(1/108\). This interval is a supplied branch. Write \(L_q(k)=F_q(k)T_{d(k)}T_{h(k)}\). The two observations give \(\Delta_q=L_q(k)r_q\). Without using the predicted BC order, A can solve
\[
             \Delta_{-3}/L_{-3}(k)+\Delta_0/L_0(k)=1.
\]
Both denominators vanish at zero, which the nonzero measurements exclude. Using first-order interval series on 32 closed subintervals, the replay bounds \(L_{-3}'>4\) and \(L_0'<-.7\). The observed signs then force the left side to decrease strictly. With error \(10^{-5}\) per sharp probability, the sum exceeds 1.0017 at .00918 and lies below .9982 at .00934. Thus A separately identifies the coefficient within **[.00918, .00934]**, including \(1/108\). The comparisons are calculated with the registered coefficient, so this demonstrates sensitivity and inversion inside a specified family. It does not derive the coefficient from a separate law.

## Resolution and replay

The calculation encloses the five-site response by 160-bit ball arithmetic and reports probabilities rounded to 13 decimal places. For individual sign-rate errors bounded by \(\epsilon\), the crossing error is at most \(2\epsilon/|F_q|\). At \(10^{-5}\) the two bounds are below .000084 and .000755. For the two sharp preparations the bounds double. Propagate them to the other end with \(T_{d'}/T_d\). These are conditional instrument requirements. No shot counts are claimed. The calibration of the electric price, visits and preparation is held fixed.

From RER run the following commands.

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.strand_response
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib -p no:cacheprovider "$k/test_strand_response.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/StrandResponse.lean")
~~~
