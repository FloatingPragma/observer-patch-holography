# Do the recorded free flights identify the triplet phase?

**2a · Retrospective prediction on the existing unsteered releases.**
The native triplet phase and its removal give different probabilities
for the travelling sign's future clock answers. The archived triplet
release contains 3,071 such answers, including 1,808 waits. It favours
the disabled-phase and dephased-ready forecasts over the native one
by 1.45 and 1.09 nats respectively. The native prediction is ahead of
the reversed-phase forecast by .70 nats. This finite archive supplies
no positive discrimination of the native phase against all three
alternatives.

A [follow-up with a terminal phase answer](free_age/README.md) on
6,144 new free releases distinguishes these forecasts. That comparison
uses a second sign, a different reserve and cancellation as the stop.

[Executable](flight_likelihood.py) · [Receipt](flight_likelihood.json)
· [Original release](row_04/MOBILE.md). From the repository root run

~~~sh
python -m model.candidate_laws.duet.openwave.flight_likelihood
python -m model.candidate_laws.duet.openwave.flight_likelihood --audit
~~~

The second command independently replays the native detector and
conditional density on every archived event. The archive is the
original compressed set of offers, readiness masks and tags. The
reader checks its uncompressed SHA-256 against the original receipt.
No new draws or fitting are used in either replay.

## Observer records and competing ready phases

The unsteered release starts a lone double at 0, with the triplet
ground ray $e_0$ (run T) or the upper ray $e_3$ (run D). The original
experiment used two stopped panels to distinguish the hand sectors.
Here keep every question of the traveller at its holder, from the
opening through the archived stop, including at home 0 and after
one of those panels stops. The sequence of holders is inferred from
the shared handoffs. The receiver's ready answer at a handoff belongs
to its incoming old hand; the travelling hand is read at its next
question. Each ready answer is a mark on that holder's own clock.
Waits remain in the sequence of comparisons. The prediction uses
the shared handoff prefix reconstructed after delivery; its earlier
availability to the next receiver has not been measured.

In the score basis let $B=Q-G$ and $p=e^{-\beta B}$ at the incoming
price of the tracked sign. Compare four fixed instruments on the
same offered settings, turn angles and work ledger:

| Forecast | Ready action within T |
| --- | --- |
| Native | $\sqrt p\,e^{i\beta B}$ |
| Disabled | $\sqrt p$ |
| Reversed | $\sqrt p\,e^{-i\beta B}$ |
| Dephased | Apply the native ready operator, then sum projections onto score 0 and the score-one plane. |

The dephased alternative preserves the coherence within the degenerate
score-one plane. It erases the relative coherence between the two
triplet scores on each successful question, before any accepted turn
on that question. Every model has the native positive wait operator,
readiness effects and port turns. The dephased map also preserves the
upper-doublet sector. These are comparisons against stated changes
of the holder's ready phase, with no additional hidden outcome in
the public record. The alternatives alter neither the initial state
nor the phase of any other hand.

For each model propagate its own unnormalized conditional density
through every holder answer, normalizing on that answer. For a
both-ready accepted load question use the appropriate native port
turn or its adjoint, depending on the holder's endpoint and the
fair setting. The travelling link phase is scalar on T or D and
therefore cancels on its density. No phase analyser reads the hand
while it remains on the lone sign. Reserve and face operations
have no hand turn. The prior ready probabilities on the four carried
densities generally differ because earlier turns mix score sectors.

At the next question the pre-answer forecast is
$q_m=\mathrm{tr}(p\rho_m)$ for each model $m$. The observed outcome
$a=1$ on ready, zero on wait, gives the signed log likelihood increment

$$\ell_m=a\log(q_{\rm native}/q_m)
 +(1-a)\log[(1-q_{\rm native})/(1-q_m)].$$

This computes the forecast before entering the current answer into
its model and conditions each alternative on its own carried density.

## Why the remaining answers cancel

These openings contain only one signed deviation, which persists
through every allowed load comparison. Every question to its holder
applies the local instrument. An accepted load action factors into
the two local turns and, on displacement, an exchange of hands and
local block-scalar link phases. The receiving-single detectors act
on the **other** hand. Ordinary contacts with the holder do not
entangle it with another hand. All other comparisons may update
the other hands, but their conditioned densities are identical
between these four forecasts on the same past record. This follows
inductively from the common opening, independent readiness draws,
identical conditional turns on those hands, and the common ledger
update on each recorded offer and bit pattern. Thus even if a phase
variant changes the probability of a later move, the location and
price specified by any past record are common to its conditional
predictions.

The probabilities of the offers and settings are independent of the
hands. Peer ready/wait probabilities and the work and sharp phase
outcomes at the new single cancel in the likelihood ratio of the
complete record. The only nontrivial factors are the recorded holder
answers above. The original stopping rule also depends entirely on
observed records: its thresholds and computational cap are common to
the compared models. Hence these increments give the likelihood ratio
for the same stopped history. For each fixed simple alternative,
the exponentiated running score is a mean-one likelihood process
under that alternative. This formal statement does not provide a
new discovery threshold for choosing models retrospectively.

The global proposal sequence is available in the compressed receipt
for replay. To check the causal reading, reconstruct the partial
order from each participant's own ordered questions. Re-evaluate
all four predictions in a reverse-priority topological order
of exactly these records. In run T this moves 21,196 of the 22,083
events to different replay positions, while preserving every
holder's local version, clock and incoming price at each tested
answer. The complete tested holder tape, its hash and each score
agree. The other runs give the same check. This comparison respects
the common local event order and introduces no global time coordinate.

## Scores and controls

Positive entries favour the native model. The following are nats on
the unmodified T release, with ready and wait contributions given
separately. The conditional information is the sum of binary relative
entropies between the native and alternative predictions along the
actual visible prefixes. The fluctuation scale is the square root
of the sum of their one-answer conditional variances under the
native model.

| Alternative | Ready contribution | Wait contribution | Total | Conditional information | Fluctuation scale |
| --- | ---: | ---: | ---: | ---: | ---: |
| Disabled | −9.816 | +8.362 | −1.453 | .598 | 1.094 |
| Reversed | −.791 | +1.491 | +.701 | .355 | .843 |
| Dephased | −5.521 | +4.434 | −1.087 | .274 | .741 |

Thus omitting the waits would materially change the comparison.
The maximum differences between native and alternative ready
predictions on this very history are .03001, .01928 and .02025.
The mean absolute differences are .00659, .00560 and .00512.
Distinct conditional predictions are therefore available even though
very little accumulated conditional information is present in this
particular release. The forecast states and information sums use the
actual history; they give neither independent repetitions nor a
sampling discovery claim.

For the native D release all four forecasts agree exactly through
1,300 holder questions and 59 transfers. This is a negative control
for a phase acting within T. Run D_loss is the original deliberately
altered control that resets the carried ray to $e_0$ at every
handoff. Applying that same known reset under the four phase
hypotheses gives the following scores on all 1,331 holder questions:

| Alternative | Native minus alternative, D | Native minus alternative, D_loss |
| --- | ---: | ---: |
| Disabled | 0 | −.140 |
| Reversed | 0 | −.228 |
| Dephased | 0 | −.078 |

The reset comparison contains still less conditional phase
information. Its scores concern the altered control, not a second
native T trajectory. The phase models are fixed from the instrument;
this analysis was selected after the original sector-classification
experiment, and has no independent replicate.

**OW-03 and OW-30.** Earlier [conditional pulse tests](SELF_START.md)
and [first-return signals](FIRST_RETURN.md) derive the phase effect
on selected native histories. The new reader tests phase sensitivity
on an unrestricted, stopped flight using every holder answer.
It supplies an exact likelihood comparison and demonstrates that the
phase affects some of those forecasts. The recorded trajectory gives
mixed, small likelihood differences and does not independently
establish the native phase over its removal. A separately calibrated
rest-energy frequency, wavelength and physical time of flight remain
open.
