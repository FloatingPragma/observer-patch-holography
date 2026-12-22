# Do two like signs recoil from a quiet encounter?

**2a · The two later paid motions can change in opposite directions.**
On a quiet 0–6 encounter, both signs receive native turns without
moving or paying work. Their later raw departure probabilities on
separate contacts depend on the shared setting. Conditioning on
that setting makes the two departures independent. Conditioning
on each traveller's own ready answer also removes the difference
in its departure probability. This is a test of recoil inferred
from motion records, with the local admission mechanism held to
its independently checked prediction.

[Executable](paired_exits.py) · [Receipt](paired_exits.json).
Run `python -B -m model.candidate_laws.duet.openwave.paired_exits`
from the repository root. The calculation uses positive branches
of the ordinary Duet lottery. There are no new sampled histories.

## Two independent exits on shared records

Use the [Duet rule](../SPEC.md) at L0, with doubles at 0 and 6
and singles elsewhere. Give 0, 1, 6 and 15 reserve 3.5, all other
homes 3 and all edges blank. Give each double the triplet ray
$(e_0+e_1)/\sqrt2$. Every other hand is upper ray $e_4$. Repeat
with both doubles replaced by vacancies, keeping the hand
preparations.

Match the first question of 0 and 6 to the quiet load comparison
on their shared edge, with both ready. Each of the two possible
settings is evaluated separately and also averaged fairly.
Require the next questions at 0 and 1, and independently at 6
and 15, to be the corresponding load questions in the settings
that attempt moving the sign. Keep every ready and wait answer
on both attempts. At their shared encounter the signs never
exchange or change load, price or edge. Both later moves are
affordable whenever both ends answer ready and cost one unit
on their respective blank edge. All work and phase answers on
accepted exits are summed. The two signs remain identifiable
by their shared arrival contacts if they move, and by retention
if they do not.

The two exit questions can be incomparable in the delivered
history. The reader sums their permitted orders using their local
lists. Either order gives the same conditional joint table.
After the first pair completes its matched question, other
comparisons omitting the still-pending pair are summed. They
cannot alter that remaining pair's incoming reading. No common
elapsed time or relative ordering of unrelated questions is
assumed. The observations are the two own ready bits, their
partners' bits and the signed work recorded by each movement.

For the no-encounter control, choose stable face 0 at home 0 and
stable face 4 at home 6. These faces contain the respective exit
partners, omit the other traveller, and are disjoint. Require the
traveller to answer ready on its face. Sum all other face answers,
including waits. Each of the two independent local lists then
contains its specified exit question. Their actual native stable
faces supply the same ready count of one on the respective
travellers as the quiet encounter, and preserve their prices.
They apply no turn. The code checks each of the sixteen other
answer combinations on each face. All legal interleavings of the
two face-and-exit lists are included in this control's address
match, including orders in which one exit occurs before the
other face. The outstanding face's actors remain pending until
its recorded question, so the earlier independent exit cannot
change their relevant price or edge records.

## 1 · The quiet instrument is a product on each recorded branch

Let $M_i$ and $W_i$ denote the native ready and wait operators at
the recorded price. On equal loads the accepted quiet comparison
has branch operator

$$K_{RR}=(U M_0)\otimes(U^\dagger M_6),$$

where $U$ is the native port-0 turn at the selected angle. Any
wait gives the corresponding product of the local readiness
operators without a turn. The executable checks these four
operator identities on the full five-level pair, directly against
the native [pair instrument](../quantum/instrument.py). In the
native product preparation each conditioned pair state remains
a product. The quiet branch has no exchange, link increment,
work readout or sharp phase analyser. Its complete positive
branch fixes the source's post-comparison ray given its own
input, price, ready answer and known setting. The other sign's
conditional state supplies no further factor in that ray.

For the later attempted movement of sign i, write $r_i$ for its
new ready probability and $q=e^{-(3.5-\gamma)/16}$ for the
ready probability of its fresh upper target. The motion probability
on that offered moving setting is $r_i q$. On the two disjoint
matched exits, the joint readiness distribution is the product
of the two pairs' local distributions. The native calculation
checks each of the sixteen combined two-answer patterns in both
permitted orders, including all failed moves. It sums the unused
work and phase outcomes on accepted moves. Those read the new
singles and do not act on the other departing sign. The two
success probabilities and their product therefore give the
following comparison.

| Earlier contact | 0→1 succeeds | 6→15 succeeds | Both succeed |
| --- | ---: | ---: | ---: |
| Separate stable faces | .78571651 | .78571651 | .61735044 |
| Quiet setting 0 | .79653755 | .77553979 | .61774657 |
| Quiet setting 1 | .77553979 | .79653755 | .61774657 |

These probabilities condition on the corresponding prefix and
matched exit settings, before either exit answer. Both sign
preparations give the same table. This is a positive control for
opposite changes in local motion rates at fixed price and edge
budget. Neither earlier encounter pays work, and each later
successful motion costs the same one unit. Matching local
comparison counts has preserved the different native turn
operators.

## 2 · Match the clocks and expose the shared setting

On the actual selected moving setting, conditioned on the
traveller's own ready answer the move succeeds with probability
$q=.9463688551$ in all three arms. Given both travellers' own
ready answers the joint success probability is $q^2=.8956140098$.
The code independently sums the four corresponding observed
patterns, both for each encounter setting and for the fair
mixture. Their conditional table factors. This comparison has
no extra impulse inferred from the different raw readiness rates.

As a direction control give 4 and 16 their own extra spare halves
in a separate preparation. The two outward headings 0→4 and
6→16 are then also affordable. Test those instead of 0→1 and
6→15 after the same quiet encounter. The two local exit rates
and the probabilities conditional on the respective own ready
answers agree with those above. The other headings have the same
work requirement. This is a comparison of native contact
addresses at held local prices. It supplies no physical bearing
or momentum standard.

If the reader hides the common fair setting, there is instead
an observable negative covariance of the two successful-motion
indicators on the matched attempts. In the mixture, setting 0
has marginal success rates $a=.79653755$ and $b=.77553979$,
and setting 1 exchanges them. Each component factors. The mixture
has means $(a+b)/2$ and covariance

$$ab-((a+b)/2)^2=-(a-b)^2/4=-.00011022645.$$

That result is entirely predicted by the common recorded setting
and the local responses. Keeping the two travellers' own readiness
answers also removes this conditional covariance at their two
specified attempted exits. No assumption of synchronized clocks
or equal flight times enters the calculation.

### Independent native turn controls

An accepted odd hold on a single-sign preparation reproduces the
individual turn at either home. Keep one sign at the tested home
and make the other home a single, with the same price and incoming
hand. The held local sign selects the available turn direction.
For a quiet setting with turn sign $2k-1$ at home 0, use that sign
on the isolated holder at 0 and its opposite on the isolated
holder at 6. The accepted holding setting is the same $k$ on
both isolated comparisons. It is important that only one of these
isolated signs is the same load sign as the original pair in each
like-sign arm. The other is its complement, because one native
odd hold at fixed placement has its turn sense tied to the load
sign. The isolated departure accordingly uses the native moving
choice of that sign. The two local rates reproduce the two quiet
encounter rates within $10^{-12}$, including their paid work.
This is an actual one-body turn comparison, with the complementary
load sign explicit. It supplies no same-sign single-hold imitation
of the opposite turn.

A separate control retains the original two like signs and replaces
only the other sign's incoming triplet ray by $e_4$. The two-ready
encounter probability changes from .68796068 to .78495046 given
the setting. The tested sign's later conditional exit probability
is exactly the same as before. Both tested sides and both turn
settings pass this substitution check. This demonstrates the
independence of the conditional local turn response from the
partner's internal preparation. Unconditioned acceptance can still
depend on the partner's preparation through its readiness.

## 3 · Full yields and fluctuation scales

Every match includes the native orientation factors. A specified
oriented load offer has probability $x=13/1200$. The chance of
touching the four pending homes before the quiet encounter is
$7/20$. For a fixed setting the first matched encounter therefore
has probability $(x/(7/20))p_{\rm in}^2$, where
$p_{\text{in}}=.8294339505$ is the incoming mixed triplet ready
probability. The sum of the two possible orders of the matched
exit questions has address probability

$$\frac{2x^2}{(7/20)(5/24)}=.00321904762.$$

Both answer successes and failures are then included. For the
separate-face control the address probability sums the six
interleavings of the two face-and-exit lists using their appropriate
pending-home hazards. Its two source-ready probabilities multiply
to $p_{\text{in}}^2$. This gives the following full scores per
opening. The second column is the mass of the matched protocol
before selecting the two exit answers. The last column scores
one on two successful exits and zero for every other history,
including every miss.

| Protocol | Match probability | Both exits given match | Both exits per opening |
| --- | ---: | ---: | ---: |
| Separate stable faces | .00000798596 | .61735044 | .00000493013 |
| Quiet setting 0 | .00006854647 | .61774657 | .00004234434 |
| Quiet setting 1 | .00006854647 | .61774657 | .00004234434 |
| Quiet, either fair setting | .00013709294 | .61774657 | .00008468869 |

The receipt gives all four disjoint movement outcomes and the
miss probability for every protocol. Their different address
matches mean that the full score per opening is not a common
conditional mobility comparison. Each both-exit score is a
Bernoulli variable. For N independent openings the standard
error of its empirical mean predicted by the finite model is
$\sqrt{P(1-P)/N}$ using the per-opening column. On N retained
matched preparations use the corresponding conditional column.
The receipt stores those variances. The covariance of the fair
mixture has a single-observation fluctuation scale .16807456
for the centred covariance score. With independent matched
observations its usual sample-estimation scale is approximately
$.16807456/\sqrt N$. The conditional contrast is small, and the
address matches reduce the available sample greatly. These are
model-predicted fluctuation scales, without a measured error bar
or a discovery claim.

**Scope.** The [single-carrier recoil reader](RECOIL.md) shows
why a native heading probability on an own ready tick can be
independent of the carried phase. The like-sign experiment adds
an explicit two-body encounter, two independent later motions
and an apparent opposing-movement response on a coarser record.
The conditional product identity and both native local controls
explain that response on this preparation. Later unrestricted
histories can correlate the signs through further shared settings,
readiness admission and reserve or edge history. Neither the
present product argument nor its clock-conditioned null excludes
such collective correlations. A momentum-exchange reading,
independently calibrated inertial mass and physical flight speed
remain open. The experiment supplies a small discriminating
comparison for those recoil premises rather than their calibration.
