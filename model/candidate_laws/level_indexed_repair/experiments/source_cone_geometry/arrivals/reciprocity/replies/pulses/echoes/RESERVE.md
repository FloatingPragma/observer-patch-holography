# Can a single remote payment change the clock reading?

**Yes.** When 562 stops paying regularly, the original four phases give three plausible wrong dates and 48 readings outside the lookup table in 154 complete comparisons. Using a different pair of reports, observers can recover both the appointment interval and the number of missed payments on a bounded range. This is a calculation and replay of level-indexed repair v0.1. The final law remains open.

## 1 · Supply and 2a · What the root knows

The [cut experiment](CUT.md) presumes full funding on every exterior working contact for the observation window. Its reports require matching by ordinal and payload. In those books the matched root intake includes 527's ticket with zero-based ordinal equal to the call number minus two. This holds for every complete tree at either priority. The phase calculation discards those ordinals, but a participant with all the matching information can read the date directly. The [outside comparison](OUTSIDE.md) tests what 527 can recover from a window with no ticket numbers.

There is a second warning even within the funded preparations. Take intakes 101 through 600 at 524, each marked by the next payment from 527. At either priority the branches give 309 payments from 275 and 468 from 537. The straight control gives 309 and 472. Changing the reserves at 514 and 516 and balancing them at 0 changes the ratio of the two counters in the same book. A common rescaling of time alone cannot account for this difference if each stream is assumed to have a fixed rate. Both counters are sensitive to the apparatus.

### The changed opening

This is a follow-up to an independent check that identified the inlet and the failure. Keep the [active branches](BRANCHES.md), complete Level 3, seed 61081, placement one and 51,000 units. Move 2,750 from 562 to 0 so 562 has one resident and a reserve of 250. All other supplies to the two devices keep their guarantees. Run each priority to settlement twice. The recorded and reversed traversals agree. [Acquisition](reserve_settle.py) · [Reading](reserve.py) · [Book prefixes](reserve.json.gz) SHA-256 `1ff98433fcd23ff33c7dc311de7f87da362c66bb23c15fe52a08b867f8777cd6`.

At 567 the working contact 564 marks each intake. The first without 562 is intake 719. There are 54 losses through intake 988. In the 990 calls at 527 the left arm gives 543 complete trees and the right 526. Using the full-supply interval rule from call 103, 140 left readings disagree and no right reading does. These counts apply at each priority.

## 2b · Detect and correct the ambiguity

On joint reports at 441 through 940 keep the original four phases and the original lookup of positive answers through 940. The lookup returns 103 right answers. It has no entry in 48 cases. Three other answers are wrong, giving 605 for 712, 592 for 806 and 595 for 809. All three are inside even the narrower scoring window. A lack of agreement outside the full-supply domain does not refute the funded calculation.

Here is a different reader derived after seeing the failure. Let \(N\) count the intervening appointments and \(m\) count the missing payments from 562 to 567 between the selected ends of 567's book. Use the same [fractional balances](MEMORY.md) as before but take the probes at **273 and 516**. Read the initial charge minus the final charge on each probe and multiply by 144 and 321 respectively. The resulting integer residues obey
\[
  L=55N+m\bmod144,\qquad R=N\bmod321 .
\]
Indeed, the ordinary left advance is \(55/144\). Each missing exterior input at 567 reduces the final charge by \(1/144\), the entry at 567 of the column for 273. The right advance is \(1/321\) because the supply there is unchanged. The earlier pair of right probes had only denominator 107.

Assume \(338\le N\le837\) and \(0\le m\le56\). Try every integer in range congruent to \(R\) modulo 321 and keep it when the least nonnegative residue of \(L-55N\) is at most 56. This gives exactly one pair when the two bounds and the supply model hold. Two possible dates would differ by 321. The required change of losses is then \(-55\cdot321=57\bmod144\), impossible between counts at most 56 apart. The bound is sharp for this interval. At losses up to 57, \((338,0)\) and \((659,57)\) give the same residues. No choice of accuracy resolves that ambiguity from these two readings.

At each priority the two inferred numbers agree on all 154 joint comparisons, scoring only after decoding against 527's call count and 567's actual receipts at the matched ends. The loss cap is a premise checked on these books. It is not a forecast of the supply. Another failing input with the same weighted effect need not be distinguishable. This resolves a finite ambiguity in a driven apparatus. A duration in proper time remains open.

Run `python -IB reserve_settle.py` and `python -IBS reserve.py`.
