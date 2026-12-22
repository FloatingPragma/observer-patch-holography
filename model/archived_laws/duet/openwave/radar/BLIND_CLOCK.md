# Reading the late choice with one clock

**Home 8 answered 425 of 512 questions correctly (83.01%) using
only its own ready replies.** The protocol uses controlled contacts.
It hides every phase and work answer while leaving the physical
measurements in place.

[Archive](blind_clock.json.gz) · [Reader and bound](blind_clock.py)
· [Refund check](refund_gate.py) · [Free release control](sector_read.py)

In a different, free experiment, even a reader with all the clock,
price and work records through the first departure has mean accuracy
at most 66.94%. The difference is that the repetitions interrogate
the single **again after the first measurement**. A clock can read
the consequences of a measurement without consulting the answer.

## 2a · Preparation and detector

Use the [two-bit preparation](TWO_BITS.md) on L0. Put an extra
double at 8. Prices are 3.5 at 0, 1, 3 and 4, and 3 elsewhere.
All hands start at $e_4$ and edges are blank. Prepare two uniform
bits $x$ by ordering 13 approved holds of 0 with 1 and 13 with 4.
Ask once on face 0, transfer a half from 1 to 2 and make the
0→4 and 2→3 moves. Only now choose $y$ independently and uniformly
to ask for the left or right bit. Apply this setting at the 3–4
cancellation. An unread answer still leaves the detected ray at its
own home.

Home 3 and home 4 have one spare half each. Route the one at 4
along 4→7→17→8. The following instrument spends and returns the
same one unit. All addresses are supplied. Repeat each requested
payment, hold or move until approved and retain every wait.

1. On 3–8, hold the double at 8 and then move it to 3, using
   choices 0 and 1. The single arrives at 8. Prices fall from
   3.5 to 3 at both ends.
2. Ask **exactly 32** questions on face 6, payee index 0, whether
   approved or refused. Its five homes are 8, 12, 13, 17 and 18.
   The face has zero contrast throughout. All 32 replies at 8 count.
3. To return, hold the double at 3 then move it to 8, choices 1
   and 0. Both prices recover to 3.5. Repeat until there have been
   eight clock readings at 8. Omit the last return.

Home 8 has eight groups of 32 yes or no answers, in order. Call
a group fast if it has **at most four waits**. Guess one if every
group is fast and zero otherwise. No price, work, phase, earlier
journal, setting or elapsed time outside the groups enters the guess.

| Requested bit | Guess zero | Guess one |
|---|---:|---:|
| 0 | 227 | 42 |
| 1 | 45 | 198 |

The 512 simulated trials include 167,838 recorded offers and
122,731 ready replies on the measured face questions at 8.
The decision rule and sample size were fixed before sampling.
Under the [one-bit comparison](TWO_BITS.md), independent shared
coins are allowed but only one classical bit about $x$ crosses the
choice of $y$. This gives a ceiling of 75%. The one-sided binomial
upper tail for 425 or more correct is $8.60\times10^{-6}$ rounded up.
The three-symbol model from the earlier comparison still suffices.
This experiment tests memory across the choice. It cannot count
how many symbols travel from 3 to 8 after that choice is known.

## 1 · Why an unread answer lasts

Write $p_{xy}$ for the computed probability of tag 4 at 3 from
[the ordered holds](TWO_BITS.md). The price changes on the contact
with 8 follow the same cycle regardless of these tags.

The turn in a hold and the turn in the subsequent move are inverse
on the single. Every intervening approval filter is scalar within
the upper doublet, as is the field phase. Both turns preserve the
separation of doublet and triplet. The work filter is scalar on
the doublet. Therefore an incoming $e_4$ always returns tag 4.
Every other native output has upper component either zero or
parallel to $e_3$. It cannot give tag 4 on the next such passage.
This holds for every allowed retry history. Prices remain bounded
and every requested comparison finishes almost surely.

Write $D$ for the event that the hidden meeting tag at 3 was 4
in this paragraph. At 8 the subsequent tag is then always 4.
Otherwise, after each sharp measurement the possible tags are
1 and 2 (score one), or 0 and 3 (equal weights on scores zero
and $\gamma=(3+\sqrt5)/2$). During a face group there is no turn.
The entire word law is a mixture over the initial scores since
all the local filters are diagonal. For a fixed score $g$ let

$$
p_g=e^{(g-3)/16},\qquad
F_g=\sum_{j=0}^4 {32\choose j}(1-p_g)^j p_g^{32-j}.
$$

The fast probabilities $F_0,F_1,F_\gamma$ are .340201, .678860
and .999136. Under $D$ all eight groups are fast with probability
$F_\gamma^8=.993106$. Otherwise the conditional probability per
group, even given earlier group results, is at most
$M=\max(F_1,(F_0+F_\gamma)/2)$. Thus all eight pass with probability
at most $M^8=.045107$ rounded up. No assumption of independent
resets of the non-4 tags is needed.

The two non-4 meeting tags are equally probable conditional on
missing tag 4. The rest of this controlled measurement uses only
3, 8 and a stable face. At fixed $y$ the chance of all groups
passing therefore depends on $x$ only through $p_{xy}$. The
earlier mean success of .8386193145 has positive advantage for
each setting. The clock's mean accuracy is at least

$$
1/2+(.8386193145-1/2)(F_\gamma^8-M^8)>.8210.
$$

The [192-bit calculation](blind_clock.py) uses unrounded factors.

## 2a · An independent refund measurement

Is this just a convention for scoring waits? Prepare the 3–8
edge alone at 3.5 at each end with one sign and one single. Keep
the sign's upper ray fixed at $e_4$. Give the single either $e_4$
or $e_3$. Apply an approved hold and move. Match the earlier replies
including one refusal on each side. Both preparations can pay
exactly one unit and have identical approval probabilities through
that move. Hide the receiving work and phase outcomes.

Ask for **one** immediate reversal. Score one unit refunded if
approved and zero on any wait. The hand of the sign remains upper.
The new single is $e_4$ or an equal mixture in the two clock
sectors respectively. Set $p=e^{(\gamma-3)/16}$ and $t=e^{-3/16}$.

| Initial single | Chance of one unit refunded on this question |
|---|---:|
| $e_4$ | $p^2=.953376$ |
| $e_3$ | $p(p+t)/2=.881424$ |

The [native calculation](refund_gate.py) checks both signs, both
ends and 36 nonzero branches of the unread meters. The difference
of .071952 is a change in the chance of registering a real refund.
A model using the new single's approval probability accounts for
the whole difference. There is no extra work per transfer.

In particular, keep asking only for this reversal until it succeeds.
Both participants count each attempt. On any refusal the prices
stay fixed and the two filters are diagonal. For the $e_4$ input
the probability of still waiting after $m$ attempts is $(1-p^2)^m$.
For $e_3$ it is

$$
\tfrac12(1-p^2)^m+\tfrac12(1-pt)^m.
$$

Indeed, each run of refusals acts separately on the two orthogonal
sectors. Sum its three possible reply pairs at each attempt before
averaging the sectors. Both tails tend to zero. Every successful
reversal credits exactly one half at each end, however long it took.
Measuring the credit by a deadline and measuring its eventual
amount therefore answer different questions.

## 2b · Why clocks through the first departure have a lower ceiling

Return to the earlier [free releases](DISPLACED.md), with their own
reserve distribution. Grant a decoder all subsequent clocks, prices,
contact settings and work readings through the first departure or
timeout. Hide the phase answers and exclude all lookups of preparation
records. In particular the receiver gets no prior timing side channel.

Up to the first departure, the single at 3 cannot move. Its unseen
phase tag leaves upper weight $w=(1+p_{xy})/2$ and otherwise the
ground triplet. The two non-4 tag rays have opposite cross terms
which cancel. All upper orientations give the **same** law of the
exposed records through the first work measurement. Turns within
the doublet and the work filter cannot distinguish them. The only
possible dependence on $x$ is through the sector mixture $w$.
Even a reader told the sector exactly scores at most
$1/2+(.83861931452-1/2)/2=.66930966$ on average.

The [likelihood reader](sector_read.py) uses the full sequence
of approvals at 3, its prices and its actual turns. Compare upper
replies with those of an initially ground triplet, updating the
triplet by each local filter and turn. All other factors cancel
in the likelihood ratio at fixed $y$. On a transfer to 3 include
the work likelihood ratio at 8, after the turn. The better guess
is one if the upper likelihood is at least as large as the lower
one, since each setting favours the same direction. There is one tie.

| Earlier free data, same 1,024 trials | Correct |
|---|---:|
| Price and clock likelihood at 3, including the recorded turns | 551 |
| Upper work answer at 8 on a departure to 3 | 620 |
| Combined likelihood through the first work measurement | 628 |
| Original direct phase detector at 8 | 836 |

The comparison is retrospective. These counts do not estimate a
gain from changing only the schedule. The supplied prices and
preparations differ. The new protocol uses the response **after**
the phase instrument has acted, repeatedly. Removing that physical
instrument altogether would leave upper orientations indistinguishable
to the clocks and work filters on these contacts. The late information
therefore has an operational effect. A self-starting material clock,
an energy-locked frequency and a freely propagating field still need
separate comparisons.

~~~sh
python -m model.candidate_laws.duet.openwave.radar.blind_clock --regenerate
python -m model.candidate_laws.duet.openwave.radar.sector_read
python -m model.candidate_laws.duet.openwave.radar.refund_gate
~~~

The first command reproduces the native archive byte for byte with
seed sequence (202612220958, trial, stream), streams 0 for the input,
1 for the late choice and 2 for the law. Omit the switch to verify
the archive and calculated bounds without resampling.
