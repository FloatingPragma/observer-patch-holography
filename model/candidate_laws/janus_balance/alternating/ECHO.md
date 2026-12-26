# Can repeated comparisons turn a clock hand?

**Two different turns survive on selected records. Most attempts fail.** The same detector question on port 1 gives incompatible return ratios for the two hands. The ratios are in 0 to .2740 and .6501 to .9323. A change of viewing angle on one common rotation cannot explain the difference. Only 867 of 122,880 starts survive two cycles.

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This is a local OPH-09 comparison. The [plan](ECHO_PLAN.md) specifies two appointments, two challenges and a control. The [service](echo.py), [other reader](echo_trial.py), [counts](echo.json) and [checks](test_echo.py) are separate from the [routed experiment](ROUTED.md).

## 1 · What is changed?

Keep the [two sign operations](PROOF.md). Each end of each contact starts a comparison from port 1. Each continues the one just heard from its partner. Each history has two comparisons per pair, forward then reverse. The lower address launches hand X, the higher launches Y. The input, choice of frames, number of pairs, ticket independence and sharp challenges are supplied. There is no oscillator in the decision procedure.

A pair asks in one frame, then uses a proper turn of that frame that reverses both distinguished directions 5 and 7. Call that turn $F$. Both reports are weak. Code a weak frame by the image of 5 with a negative flag. There are six distinct codes. Each question and reply crosses the ordinary contact. The two pulses have a fair first sign and their product is the reported answer. The [private comparison](../SIGN_CHANNEL.md) uses native signs and rational choices.

Keep going when the two products agree. Otherwise mark a failure, retain the signed port on that report and issue ordinary repeats. Ask a fresh sharp question at the appointment even after failure. After the challenge repeat the signed reading. All previous pages stay available. Every continuation comes from earlier direct receipts and the home's own reports. This leaves the [coverage and final delivery](../../janus_exchange/law.py) unchanged. Induction over the previous pages gives order independence.

### Why these two directions?

Write $L$ for the forward spatial factor, $L^*$ for the reverse and $M$ for the analysing vector. Then $LM=L^*M=M$ and $LL^*=(1-d)I+MM^*$ with $d=M^*M$. Suppose the second comparison analyses $M'$ and we want the probability of equal products to be independent of the incoming response $v$ **for each** common sign $i$. Four times the probability of that branch is

$$
1+M'\cdot M + i(M+L^*M')\cdot v.
$$

Since $L$ is invertible, this forces $M'=-M$. Of the sixty proper turns precisely $F$ does this. The [check](test_echo.py) enumerates them. Reversing the axis by a proper turn reverses the sense of transverse rotation, so $FL^*F^{-1}=L$. The two spatial factors now turn the same way. Multiplication cancels both cross terms involving intensity. Each common sign has probability $(1-d)/4$ on every preparation. On success the comparison has made the proper turn

$$
R=\frac{L^2-MM^*}{1-d}.
$$

It fixes $M$ and has twice the transverse angle of $L$. This conclusion concerns normalized responses. A rejected pair has a different response and leaves a visible record.

### Two frequencies from the same device

Each cycle uses one pair in the original frame and another in a frame $U$ around port 0. Advance its ring by one place for X, two for Y. The cycle on success is $D_U=URU^{-1}R$. There is no fitted increment. For any spatial rotation write $t(D)=\operatorname{tr}D-1=2\cos\theta$. The six contrast axes have frame sum $2I$, so half the sum of their six axial returns gives the trace. Substituting the port comparisons gives

| Operation | $t$ | Norm of $t$ | Norm of $t^2-4$ |
| --- | ---: | ---: | ---: |
| Single pair | $-1+2/\sqrt5$ | $1/5$ | $41/25$ |
| X cycle | $-(17+\sqrt5)/10$ | $71/25$ | $341/625$ |
| Y cycle | $-6/5$ | $36/25$ | $4096/625$ |

The norm multiplies the two conjugates over the rationals. A root of unity plus its inverse would be an algebraic integer with integral norm. Thus none of the phases is a root of unity. Over $K=\mathbb Q(\sqrt5)$ the two cycle eigenvalue pairs solve $z^2-tz+1=0$. Each discriminant is negative, hence a nonsquare in this real field. Their quotient is a nonsquare too, since its norm is $341/4096$. In the compositum there is an automorphism inverting the first phase alone. Applying it to a putative relation $z_X^a z_Y^b=1$ for integers $a,b$ gives $z_X^{2a}=1$, forcing $a=b=0$. The two angles have irrational ratio even allowing full turns. This algebraic result concerns the exact instrument. No finite precision test of the angles implies irrationality.

Even the first pair and its version in the one-place frame generate a dense set of response turns under unrestricted successful repetition. Powers fill each axis circle. The axes are distinct because $M$ has a nonzero component both along and perpendicular to port 0. Their infinitesimal rotations and their commutator span the three rotation generators. The closure is therefore the whole connected rotation group. The two finite spheres realize only short words. A tempting control illustrates the risk of testing too little. If $U$ instead interchanges 0 and 1, the two orders give ports 11 and 1 from port 1. Yet each full cycle just permutes the twelve ports. Ordinary label memory could carry that result.

## 2a · What the two observers read

The [booking](ECHO_PLAN.md) fixes one cycle on 20 homes and two on 80. On the first chart the appointment asks port 1 half the time and otherwise draws uniformly from a specified face. On the second chart it asks port 1. The setting is independent of the earlier products. Use only successes for the sharp means. Each row for survival uses all 61,440 starts of that hand at that size.

| Reading | Hand | Trials | Prediction | Mean | Radius |
| --- | --- | ---: | ---: | ---: | ---: |
| Survival at one | X | 61,440 | .08378 | .08499 | .00699 |
| Survival at one | Y | 61,440 | .08378 | .08348 | .00699 |
| Survival at two | X | 61,440 | .00702 | .00688 | .00699 |
| Survival at two | Y | 61,440 | .00702 | .00723 | .00699 |
| Port 1 at one | X | 2,562 | −.0894 | −.0796 | .0684 |
| Port 1 at one | Y | 2,548 | −.5578 | −.5495 | .0686 |
| Port 1 at two | X | 423 | .9168 | .8913 | .1684 |
| Port 1 at two | Y | 444 | −.2462 | −.2162 | .1643 |
| Fresh face | X | 2,660 | .7507 | .7579 | .0672 |
| Fresh face | Y | 2,581 | .7507 | .7559 | .0682 |

The simultaneous 95 percent radii are rounded up. Independent ideal tickets on disjoint directed histories justify the bounds conditional on eligibility. The seeds make the implementation reproducible. Both face lower limits exceed .6315, the [ordinary reset ceiling](../FRESH.md) computed separately on each face. This rules out drawing one signed native direction before the fresh request and using its ordinary sharp response. A larger table of conditional replies is still possible.

For tilt $\beta$ the axial return after $j$ cycles is $m_j=1-\sin^2\beta(1-\cos j\theta)$. Thus $(1-m_2)/(1-m_1)=2+t$ for a fixed active step. The two forecasts are .0764 and .8000. Even a common arbitrary phase distribution at each appointment would give the same ratio on both hands with fixed sensitivities and the same selection law. The measured intervals are disjoint. A detector whose sensitivity changes between the two chart sizes is outside the control.

## 2b · What is shared?

For example, on 20 homes, 0 and 1 each recover both launches on their mutual contact. Each uses its own sent pages and its direct receipts. No phase readout, private state or elapsed time from the scheduler enters a score. The [audit](echo_trial.py) follows each launch separately, advances the five ring readings by permutation, and uses the conditional table with a reflection and reversed second sign. It verifies private pole draws by independent cuts, the compiled probabilities, all outgoing reports, passive copies, terminal receipts and both readings of every trajectory. The first booking on each chart also agrees under all three orders.

Each receipt block lists the preparation seed range, atlas digest and digest of the sequence of whole-book digests. Pair counts start at zero completed pairs and end with all pairs successful. Sharp counts are negative then positive. The [checks](test_echo.py) rebuild all eight blocks.

The two hands use **different successful histories**. The [two-fringe theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1711-L1722) also needs a common law of elapsed times and zero compensated fringe defects. Neither is measured here. There is no independent duration for waits, motion, a physical period or a rest energy. The [loss bound](RECOVERY.md) explains the obstacle to making these comparisons into a persistent clock.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.echo_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_echo.py
~~~
