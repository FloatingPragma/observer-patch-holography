# Which field response can the surviving sign reveal?

**As long as one sign travels alone, the records can resolve exactly
ten real linear components of its hand.** These are the nine components
of the triplet density block and the total doublet weight. One of the
ten fixes overall normalization. The native link can rotate the relative
phase of these blocks without leaving a trace on this carrier. A
different hand in the very same exchange can reveal the link.

This qualifies the [25-component result](CURRENT.md). That comparison
ends by cancelling the signed pair. The sharp analyser at the end has
access to components hidden during persistent motion. The two results
concern different tests.

An [interior crossing](LOOP.md) is detectable when observers follow
the travelling sign itself into a later cancellation. The [four-tick
comparison](CENTRAL.md) isolates a central phase across the whole
code. A [clock bound](PHASE_LIMIT.md) limits the sensitivity of late
detectors per opening, including all waits and failed matches.

[Calculation](carried_current.py) · [Record](carried_current.json).
The [return time comparison](TIME_READER.md) reaches the same rank
without local detector tags after launch.
Run `python -m model.candidate_laws.duet.openwave.carried_current`
from the repository root. Entries are calculated probabilities of
observer records, with finite interval checks of rank.

## 1 · An upper bound for every history

Fix a [single surviving sign](row_04/MOBILE.md), the ordinary product
preparation of the other hands or any fixed choice of those rays,
and the classical opening. Vary just the input on the sign. Consider
a specified finite record including every setting, wait, meter outcome,
reserve and edge reading. From one question to the next the sign can
hold or move. No strict repair is possible.

* Every question to its holder applies a filter preserving the
  triplet T and doublet D. On D both answers are scalar operators.
* An accepted load turn acts unitarily within each block. A move
  exchanges the two hands. The receiving **single** is measured
  sharply. The signed hand is on the opposite end. The central link
  is a scalar phase within each block.
* With this record fixed the other hands contribute a scalar factor
  to its probability, independent of the input on the sign. Indeed
  all pair operations here factor after following the exchange.
  The conditional draws at other homes can depend on earlier settings
  and prices. Those are already specified by the record.

Thus on the sign the product of branch amplitudes has form
$K_T\oplus zU_D$ with $U_D$ unitary. The input effect is proportional
to $K_T^\dagger K_T\oplus |z|^2 I_2$. Sums over unseen records obey
the same bound. No comparison of the complete delivered histories
recovers doublet polarization or coherence between T and D. In
particular, deleting or changing a block-scalar phase **only on the
travelling sign** preserves the law of every record. Changing the
edge ledger itself can change prices and the other hand's response.

The restriction does allow the [measured clock](CYCLE.md) and the
[transported quadratures](TRANSPORT_CLOCK.md). Both use relative
phase **inside T**.

## 2a · A matching lower bound after a transfer

Begin with blank seams, $Q=19$ everywhere, the usual opening hand on
the one sign at 0 and $e_4$ at each single. Repeat with the opposite
sign. Use the unmodified [Duet lottery](../SPEC.md). Match these
local records from the opening.

1. At 0 take a word $x$ of zero, one or two accepted load holds.
   The port letters 0, 1 and 5 correspond to partners 6, 1 and 4.
2. Take the accepted transfer 0 to 1. Keep work 3 and phase 4 on
   the new single at 0. The carried sign arrives at 1 at reserve 18.5.
3. At 1 take a word $v$ of zero, one or two accepted load holds.
   Its port letters 0, 1 and 5 correspond to partners 2, 0 and 5.
   Score a ready answer on 1's next question of any kind.

Each participating home has just the listed questions through its
last required action. Every hold and transfer includes both ready
ticks. Transfer consumes the sender's tick with the old hand. The new
hand is probed from the following question at 1. The contact lists
order all scored actions. To sum over outside events divide each
setting probability by the chance of touching any home with a pending
question. Keep 1 active until the terminal read. The sharp tag at 0
keeps all partners in D. Divide out their ready probabilities and
the two tag probabilities. These positive factors concern the apparatus
and can be calculated without the sign's input. The receipt also gives
the unscaled joint probabilities in events per trillion openings.

For a sign $s=\pm1$, the hold on its hand applies a turn of angle
$s\pi/6$ regardless of endpoint numbering. On the other end the
fair choice and the turn orientation both reverse. The transfer
applies the opposite angle. Write $M_q$ for a ready filter,
$K_q(w)$ for the ordered product of the hold operations $U_{p,s} M_q$,
and $\psi$ for the opening ray. After removing the known factors
the table of probabilities is

$$
H_{v x}=\left\|M_{18.5}K_{18.5}(v)\,U_{1,-s}M_{19}K_{19}(x)\psi\right\|^2 .
$$

The program compares this with all 169 native joint records for each
sign. Raw joint probabilities range from $2.46\times10^{-13}$ to
0.001523. To certify rank, factor the table into ten coordinates
of the unnormalized transported preparations and ten dual coordinates
of receiver effects. On each side elimination at 45 decimal digits
using [interval arithmetic](current.py) gives ten pivots excluding
zero. The common nonzero scalar in changing $M_{3.5}$ to either
filter can be omitted for this step. The two spans are full, so the
product has rank ten. The smallest nonzero singular values of the
scaled tables are about $6.6\times10^{-8}$ and $5.6\times10^{-8}$.
A finite sample need not resolve all these components.

## 2b · Which hand detected the link?

On another branch omit both hold words, transfer to 1 and immediately
transfer back. Keep work 3 both times and phase **0** on the first
single at 0. That prepares a superposition of both blocks on the
single. The incoming edge of the return reads $-s$. At its second tick
home 1 receives the single back and reports its phase. The selection
probability before that answer is $4.46\times10^{-7}$ for each sign.

| Sign | Edge | Probability of phase 0 at 1 | Removing the link from that single |
| --- | ---: | ---: | ---: |
| Vacancy | +1 | 0.412255 | 0.503209 |
| Double | −1 | 0.422620 | 0.335301 |

The control keeps the ledger, turn and work outcome. Removing just
the **sign's** link has no effect on either detector. The code also
checks this on 13 continuation words at 0. Both observers can match
the two exchange keys and agree on which hand was read. No common
flight time is assigned.

## Implication for FT-CURRENT, OW-01 and OW-12

On these ten components the calibrated turn action is conjugation
on T and the identity on the last component. The [generator argument](CURRENT.md)
gives $\mathfrak u(3)$ on T. Its scalar direction acts trivially by
conjugation, leaving eight visible infinitesimal directions. This is
a statement about the inferred ideal turns. It gives no new reversible
control. A faithful twelve-dimensional response on this surviving
sign alone cannot meet the [current theorem](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L259).
The [Lean adequacy result](../../../../Lean/Screen/SMStructureAdequacySurface.lean#L195)
still requires its full hypotheses.

The static signed offset and a phase measured on the opposite hand
do not select an electric unit for the travelling sign. An apparatus
that can recombine the blocks at cancellation is outside the
single-sign proof. The next comparison is a joint particle and
field reading that retains the identity of the excitation through
that measurement. A constituent charge and the group acting on
composite sectors remain open.

The [joint comparison](BACKREACTION.md) now bounds what survives when
two phase replies are pooled. Even after cancellation, all subsequent
work and motion probabilities in that protocol are insensitive to the
joint sign. The separate phase replies still distinguish it.
