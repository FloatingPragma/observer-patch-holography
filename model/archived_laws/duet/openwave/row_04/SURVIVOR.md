# After cancellation, which load can the observers follow?

**One excess keeps moving.** The remaining double returns to home
13 at its ticks 282, 297 and 466 during the counted leg. It ends
at 6 on tick 598 there. The contacts trace a continuing load. The
same observations give little preference to a carried quantum hand
over a much simpler clock using just the price and three equal weights.

## Comparison fixed before the draw

Use the [original Duet law](../../SPEC.md) on all 20 L0 homes. Put
doubles at 0 and 13 and a vacancy at 1. Every other load is single.
Use the executable's ordinary opening hand, blank edges and 19 work
units of reserve at each home. Start NumPy's default generator with
seed 21122026. Let it supply every proposal and every detector draw.
No operation, analyser or path is prescribed after release.

Count the first **40 odd exchanges moving a double** whose shared
records have the strict cancellation in their predecessor chains.
Count charges and refunds. Ignore holds in this count and retain
them in the record. Stop on the fortieth exchange. Check which
opening double the records link to those exchanges and whether that
line visits the same home again. A return, detector result or particular
route is never required for inclusion. A broken link, two possible
successors or loss of the remaining double would defeat the trace.

The stop is an analysis of the histories. Each packet has the
immediate predecessors at its participating homes. The strict
comparison belongs to a packet's past if any predecessor is that
comparison or already has it in its past. A remote move between
two unrelated questions need not belong to that past. The monitor
neither sends a signal nor changes the comparison being made.

## 2b · Match the two ends, using local clocks

The [receipt](survivor.json) lists all 40 exchanges, with the
sender's tick, receiver's tick and work paid. After delivery,
start at each opening double and follow its holder's own questions.
If the double remains, stay with that observer. On an odd exchange
to a new holder, continue at that observer's **next** question.
Use predecessor order for waits, which can repeat a tick. Apply
the same procedure to the vacancy.

| Comparison | Sender and tick | Receiver and tick | Joint work paid |
| --- | --- | --- | ---: |
| First counted handoff | 0 at 236 | 4 at 196 | −1 |
| First counted arrival at 13 | 18 at 319 | 13 at 282 | +1 |
| Next departure | 13 at 293 | 12 at 254 | +3 |
| Immediate reversal | 12 at 256 | 13 at 297 | −3 |
| Fortieth handoff | 16 at 551 | 6 at 598 | +1 |

For example, 12 counts two ready ticks between taking the double and
returning it. The 13 clock counts four ready ticks from sending to
receiving. Neither count is a calibrated distance.

## 1 · The account and the limit of identity

The route starting at 0 moves 20 times. The vacancy starting at 1
moves 14 times. They end in the same strict event on 9–19 at ticks
209 and 205. Those two observers record loads $(2,0)$ becoming
$(1,1)$, a new signed edge reading $-1$ and reserve labels in
half-units changing from $(31,35)$ to $(36,32)$. The strict event
frees two units of load cost. One goes to the edge and one to reserve.

The route starting at 13 moves 53 times in total. The 40 counted
exchanges visit 18 homes, all except 9 and 19. On each the two
participants' net reserve debit equals the increase in the square
of their edge reading. There are 24 charges of one, five of three,
nine refunds of one and two refunds of three. Ordinary payments of
reserve alone are separate events.

The two doubles have six successful quiet contacts before cancellation,
three at 6–16 and three at 3–4. Duet turns each hand in place at such
a meeting. The above attribution uses that convention. Exchanging
unobserved names on one such contact would reverse which name survives
with every report unchanged. The continuing **single excess after
cancellation** needs no such names. The excess is one unit relative
to single loads. An electric species has yet to be identified.

## 2a · Does a clock remember its journey?

This is a retrospective comparison. With the locations known, use
every question answered by the holder after the first counted receipt
through the fortieth departure. The holder says ready 423 times in
924 questions. The native work and phase detectors at each handoff
measure the newly arrived **single** at the departing home. The double
can instead be tested through its subsequent ready and wait answers.

Start with the ordinary opening hand. At each visit update it on
the recorded answer, apply any accepted turn and on an exchange
apply the incoming link phase with the recorded orientation. These
operations predict the next answer probability from the local record.
Check against the archived branch probabilities, which serve only as
replay data. For each rival use the same incoming prices and add the
log of the actual answer probability ratio over the 924 questions.

| Alternative prediction | Log advantage for Duet in nats |
| --- | ---: |
| Reset to the opening hand at each counted arrival, then evolve normally | 1.953 |
| Always use the upper score | 7.751 |
| Average the three lower ready probabilities equally at every question | 0.027 |

The last two alternatives need only the current price. All three
are comparisons with changed predictors. The near tie for the
equal-weight triplet leaves the hand's coherent memory unresolved.
One stopped history gives neither a lifetime estimate nor evidence
that the mobile reading selects a unique particle type.

## Reproduction

The [compressed journal](survivor.json.gz) holds every proposal and
participant record. The [reader](survivor.py) checks all 11,804
questions, including 10,732 with a wait. It verifies the local
accounts, predecessor chains and 32,434 readiness, 89 work and 89
phase records. Starting with each home's own stopped list, union the
previous versions of its three neighbours and keep all previous
entries. All 20 homes hold every packet at version 4. The stop on
complete delivery uses the full event count. It gives no local seal.

From the repository root run
`python -m model.candidate_laws.duet.openwave.row_04.survivor`.
Append `--replay` to draw the complete experiment again from the seed
and compare every proposal, detector result, conditional probability
and tick. Append `--write` only to replace both archive and receipt.
Discrete labels must agree exactly. The full replay allows relative
error $10^{-11}$ or absolute error $2\times10^{-12}$ on floats.
Archive offsets link copies and permit replay. They supply no observer
clock.
