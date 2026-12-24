# Can repair change both an oscillation and a travelling signal?

**Archived on 24 December 2026.** No excitation that moves after release was shown on this law. See [the archive](../README.md#hinge).

[Plan](PLAN.md) · [Rule](kernel.py) · [Local measurements](rates.py) · [Opposite pulses](pulse.py) · [Two phases at one home](CLOCK.md) · [Measuring the gap](BALANCE.md) · [Tests](test_pairs.py) · [Scorecard](SCORECARD.md)

**Yes, on Hinge Pairs.** All 1,620 homes in three releases give the same coefficient from two different comparisons. Moving one repair switches the sign of a remote response. At one home two frequencies slow by **different** factors. Thus one change of local memory accounts for all three effects, while one affine rescaling of the measured phases fails. The final law remains open.

Hinge is a leading research candidate. This is an experiment on the free packets of [Hinge Corners](../hinge_corners/README.md), which remains the control here. Unison Spindle and Loom remain the reference and its control.

On the [spatial test](BALANCE.md) two changing patterns predict a frequency at zero spatial response on a separate disk. The squared gap is 3 in the chosen spatial units. The same frequency occurs on another pattern with nonzero spatial response. Neighbour comparisons tell them apart.

[Receivers four and eight contacts away](REMOTE.md) also recover the gap without any record at the source. They predict a [difference in squared phase slopes](SPEED.md) that a common change of clock cannot remove. The proof gives a constraint on finite linear repairs.

[Crossing two pulses](CROSSING.md) changes the intensity while preserving the linear response. Removing one repair from the medium changes the signal even beyond the changed home. In the [comparison with Hinge Ratio](../hinge_ratio/PROBE.md), Pairs gives a fixed response in the [first transmission](ratio_probe.json) and follows the same fixed rule on the [later replies](ratio_return.json). After a [receiver copies a different book](../hinge_ratio/BOOKS.md), the recovered comparisons still predict [which response follows](book_return.json). In a [steady preparation](../hinge_ratio/PHASE.md), both rules give [the same local phase](phase.json). On [a local clock](../hinge_ratio/PATCH.md) Pairs also timestamps [five pulses](patch.json). Across [six approaches](approach.json) two require a gain calibration or aligned neighbours when the changed word is arbitrary. With [one switch](../hinge_ratio/FRONT.md), exact cancellations on the [first arrival](blind.json) leave six late signals in the [stream](stream.json). The extended comparison keeps the true source in all 27 [rotated cases](rotated.json).

On [one ordinary release](LINK.md) the five-sided rings guarantee comparisons that calibrate the gain. From the first two deliveries the observers predict 13,600 later totals across four levels. With only [shuffled late reports](LATE.md) they also recover who replied on each side and how the histories line up. With [one byte per lane](BYTE.md) the late comparison still works under independent changes of scale. The fitted rule corrects three damaged groups in fifteen.

On fresh releases observers [recover the entire surface](RINGS.md) as a network of reports. Its rings predict 1,700 omitted transmission coefficients on other repairs. The reconstruction supplies no physical distances or depth.

[Corner differences](TURN.md) alone recover all the contacts and relative origins again. They also reveal a local turn and assign each slot to its corner. Changing the actual routing in the control leaves all sums identical but breaks the corner assignment.

[Two simultaneous switches](SURVEY.md) can be identified by each of twenty receivers. The finite survey gives three directions under a specified comparison of the switches. Six distinguishable pairs share the same mean position.

[The first changed words](FRONTS.md) at the twelve rings expose cancellation along different routes. On the reserved Level 3 opening, three senders predict another 99 arrival counts. The surface already accounts for them.

[After a home loses its reports](RETENTION.md), neighbours recover the part of its packet balance retained between deliveries. A separate account of every transfer agrees.

[Six internal registers](MEMORY.md) suffice for the same packet replies at each home. The individual records exclude five for any fixed affine update with the current nine inputs.

## 1 · What is changed?

On Hinge Corners, fixing the corner votes fixes the whole free transfer up to frame signs. An opening can change the launch but [cannot change that transfer](../hinge_corners/FREQUENCY.md#changing-the-source). Keep the same repair, contact signs, corner correspondence and initial count of writes on the two sides incident to each corner. Change what remains after a reversal.

A home with $r$ incident reversals retains $r$ pairs of words at **each** corner. There are $d=5+2r$ inputs per corner, the original three external words, two local words and these pairs. Initially every input at that corner equals its count. At each send reflect all the inputs in their mean. Send the original five replies on the same signed connections as before. Return each extra pair of replies $(a,b)$ locally as $(-b,a)$. The number of pairs is frozen after repair. No local frequency or physical duration is specified.

Each signed delivery reverses sign when repeated twice. Keeping this property on real retained coordinates requires even dimension by determinants. One pair suffices for a nonempty memory. This explains the choice of pairs. Neither the number per reversal nor coupling them through this mean is forced by the axioms.

The [local execution](kernel.py) applies the original settlement one corner at a time. At each subsequent send the words from the preceding complete receipt group determine the next words. With fair ordered delivery and the same release guards as [Hinge](../hinge/LOCAL_PROTOCOL.md), choosing the next eligible sender cannot change the contents by induction on that ordinal. Integer delivery multiplies by $G=315$, the least common multiple of 5, 7 and 9, to clear denominators. A tree has at most two sides of a triangle. The control uses $G=5$. Both the reflection and the signed transport preserve squared norm after normalization. Word precision grows.

## 2a · What the two comparisons measure

All reported means use external input words and the signed returns reported by neighbours. The [return calibration](../hinge_corners/read.py) uses the first two deliveries. Comparing unequal inputs at the same corner gives $G$ from the negative slope of the aligned replies. Adding $G$ times the input to the aligned return and dividing by $2G$ gives the raw corner mean. Each of three neighbours supplies a copy. The first signs fix orientations. The setup supplies the pairing of reports, contacts, shared endpoints and local ordinals.

Write $m_t$ for the triple of means divided by $G^t$. Let $L$ be the signed external sum with endpoint transport. Let $K$ take the previous corner minus the next. On the full inputs $W$ is signed delivery and $E$ replicates a value at each corner on all its lanes. Then $W^2=-I$, $E^T E=D$ with $D_{hh}=d_h$ on the three corners of home $h$, and $E^T W E=L+K$. Each extra pair cancels in this last sum. For normalized inputs $x_t$ the equations are

$$
x_{t+1}=W(2E m_t-x_t),\qquad m_t=D^{-1}E^T x_t .
$$

Substitution gives $x_{t+1}=2WE m_t+2E m_{t-1}-x_{t-1}$. Hence with $B=2D^{-1}$,

$$
m_{t+1}-m_{t-1}=B(L+K)m_t,\qquad m_1=\tfrac12 B(L+K)m_0.
$$

The [reader](rates.py) estimates $B$ without the number of inputs or reversals. It works in raw integers, where the lag coefficient becomes $G^2$ and the coefficient on the right becomes $GB$.

* On the sum over corners, $K$ vanishes. Divide the measured change by the signed sum from neighbours.
* On the differences take $v=3m-\mathbf1\sum_i m_i$. At each home take the determinant of the measured change in $v$ against $Lv$, using the first two independent coordinates. This cancels the external term. Divide by the determinant of $Kv$ against $Lv$. If $Lv$ vanishes use a nonzero component of $Kv$ directly. Where the comparisons give no denominator retain the ambiguity.

Use means 1 to 8. Require one coefficient satisfying every informative comparison. The two readers share the calibration and report matching. Their input channels are separate. To check the preparation afterwards, sum the three launch counts recovered from first replies. Each reversal adds two to their baseline of six.

| Level, opening | Homes with $r=0$ | $r=1$ | $r=2$ | Later triples of differences predicted from the sum | Later sums predicted from differences |
|---|---:|---:|---:|---:|---:|
| 0, 14130248 | 12 | 8 | 0 | 320 | 320 |
| 2, 14130249 | 161 | 152 | 7 | 5,120 | 5,120 |
| 3, 14130250 | 640 | 622 | 18 | 20,480 | 20,480 |

On [Hinge Pairs](rates.json) both estimates give $2/5,2/7,2/9$ respectively. Use each estimate to continue the other channel recursively from its readings 7 and 8. All sixteen further comparisons per home agree. The [Hinge Corners control](../hinge_corners/pair_rates.json) gives $2/5$ wherever identified. At home 1274 of Level 3 the internal term is either zero or parallel to the external term throughout training. Thus we cannot start the full reverse forecast there. The forecast of differences from sums agrees everywhere. The root is 0 except on Level 3, where it is 7 with reversed priority.

## 2b · A spatial change visible only in the differences

Let $T=B(L+K)$. The two-step response has $m_{t+2}+m_{t-2}=(2I+T^2)m_t$. Because $B$ commutes with $K$ and $LK=-KL$,

$$
T^2=BLBL+B^2K^2+B(LB-BL)K .
$$

The last term vanishes at a home with equal coefficients on all its incident connections, or on sums alone. Use the coefficients learned from sums to predict differences at lag two. All 25,920 rolling comparisons agree. Omitting that term changes 20,144 of them. On the control none change. This comparison uses the preceding measured differences and is separate from the recursive forecasts.

## 2a and 2b · What arrives at the other end?

On a new Level 3 release compare a path in both directions against a third copy on the same sphere. The [plan](PLAN.md) gives the fourteen addresses and their corresponding sides. The controller takes the threefold product of first signs on pilot 14130251. This keeps all votes positive and makes the signs identical across the rotated copies. Reverse the listed tree sides at positions 0 and 13 and at the indicated interior positions on each copy. Repair restores those sides by uniqueness of the tree solution. To emit, negate all three opening signs at home 193 on the first path and at the rotated image of 656 on the second. This leaves every vote unchanged. It negates the corresponding launch in the aligned frame. No emitter is changed in the third region.

The [receiver calculation](pulse.py) uses half the difference between the reference and the probe, in corresponding corner order. The two emitters are outside each other's comparison regions through the observations. Alignment changes no receiver sign. A separate no-emission run at position 5 gives zero throughout. Each run has its own pilot or uses the listed pilot for its law. No subtraction between runs enters a reading.

The predictor takes the first nine external deliveries on the reference path and its two neighbouring layers after gain calibration. It estimates the $b_j=B_{jj}$ from sums, and reads the initial triple and link signs. There is one shortest path of length 13 and no external walk of length 14, checked from the contact map. In $m_t$ the top power of $T$ has coefficient $1/2$ for $t>0$. Other powers are shorter by at least two. Thus the first nonzero response $p$ at 13 is the transported launch times $\tfrac12\prod_{j=1}^{13}b_j$. At 14 there must be exactly one local $K$ in this path. Moving it through each remaining side reverses its sign. The result is

$$
m^{\mathrm{probe}}_{14}=Kp\sum_{j=0}^{13}(-1)^{13-j} b_j .
$$

| Extra positions | Magnitude at 13 relative to the empty interior | Coefficient of $Kp$ at 14 forward | Reverse |
|---|---:|---:|---:|
| none | 1 | 0 | 0 |
| 5 | $5/7$ | $-4/35$ | $4/35$ |
| 6 | $5/7$ | $4/35$ | $-4/35$ |
| 5 and 6 | $25/49$ | 0 | 0 |
| 4 and 6 | $25/49$ | $8/35$ | $-8/35$ |
| 5 and 7 | $25/49$ | $-8/35$ | $8/35$ |

All [observed profiles](pulse.json) agree. On [Hinge Corners](../hinge_corners/pair_pulse.json) every relative magnitude is one and every coefficient is zero. On both laws the first arrival stays at 13. The rotation distinguishes the two single changes, even though their prompt amplitudes agree. It measures an alternating sum of rates. Other placements with that same sum and product can give the same two readings.

**Limits.** This is a response to a frozen record of local repairs, identifiable with a two-dimensional network and storage at each home. This pulse takes the same number of deliveries in each setting. A proper time delay remains open. The [two phases](CLOCK.md) discriminate a change in response from one affine conversion of the recorded intervals. Stress, a third direction, gravity, moving particles and quantum measurement from the repair remain open.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge_pairs.rates
python -B -m model.candidate_laws.hinge_pairs.pulse
python -B -m model.candidate_laws.hinge_pairs.clocks 14130252
python -B -m model.candidate_laws.hinge_pairs.clocks 14130253
python -B -m pytest -q model/archived_laws/hinge_pairs
~~~

Append `--control` to the rates, pulse and first clock commands for Hinge Corners. Each digest takes the concatenated compact JSON integer arrays of complete arrivals in home, corner and lane order. Pair records include zeros through lane nine when fewer are active. A separate array execution uses actual endpoint names and final sign changes. All internal and external words must agree. Only external reports enter the readers.
