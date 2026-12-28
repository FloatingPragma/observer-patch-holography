# How a neighbour counts exits it never receives

**Station 21 can certify three exits from a covered station without seeing its book or knowing how many units anyone supplied.** On the first whole Level 0 bank, 21 received ticket 19 from station 32 at credit 76, entry 154. At credit 85, entry 172, it received ticket 22 from 32 on the same door. Station 32's collector had to be paid three times between the corresponding two issues. Unsealing its notebook confirmed exits at entries **114, 119 and 124**, between marker issues 110 and 125. On the second opening, 21 made the same three-exit prediction from tickets 20 and 23 at credits 81 and 90. Station 32's sealed entries were 117, 122 and 127. [Registered comparisons](PLAN.md) · [All measurements and masks](readings.json) · [Replay cuts](replay.json)

**2a · The measurement.** A working station cycles through three doors each time it pays. One door reaches the collector. If it issues twice on the same working door, with a difference of k in that door's ordinal, exactly 3k issues separate the two issue positions. Exactly k of the intervening issues use the collector door. The neighbour can count its own incoming occurrences from that sender and match their ordinals and masks. The theorem needs one collector door, an intact cyclic hand, complete in-order delivery to the named neighbour, and the identification of that working contact. No part of it uses the initial hand, the order of the two other doors, a unit budget, empty holdings, elapsed proper time or a cap on exits. The two **payer-side** issues bound the count. The observer identifies them from its local receipts. Events at unrelated stations can be unordered.

Across all six outlets, their two working neighbours and both preparations, this checked **140,684 pairs of marker receipts**. Of these, **138,135** bracketed at least two exits. The intervals overlap and share preparations. Each prediction was compared with the original hidden-book entries. Assigning one exit to every arbitrarily chosen archive window failed 720 of 1,344 times; substituting the number of receipts at the lower-numbered working neighbour failed 330 times. Those controls show why the choice of endpoints matters. [Published native journals, first opening](../../openwave/collection/phase-0-books.npz) · [Second opening](../../openwave/collection/phase-1-books.npz)

## Original exposures with several outlets covered

The same books answer a separate question. Keep the originally enrolled common exposures, and hide any subset of the six boundary stations 32–37, including all six. Each hidden station has two working neighbours outside this set. Its potential witnesses therefore stay visible even when every outlet book is hidden. The observers use the commissioned contact identities, their own local cut entries and the previous exposures. The common boundaries enclose both working endpoints of each enrolled payment. The verifier checks the boundary counts from each side after unsealing. An unmatched payment crossing a differently defined boundary would require its own in-flight term.

Let a and b be the counts that the two working neighbours receive from the hidden station in one exposure. Let x be its unknown collector count. In any contiguous stretch of the cyclic service the three door counts differ by at most one. Hence

    max(0, max(a,b) − 1) ≤ x ≤ min(a,b) + 1.

For each candidate x and each earlier compatible hand, the reader advances the hand through exactly a+b+x issues and keeps the alternatives whose two working-door counts equal a and b. The surviving hand positions are carried to the next exposure. Initially all three are admitted. The orientation-blind variant also retains both cyclic orientations of the three doors across the history. It discovers the two witnesses from the visible neighbours’ contact tables and computes this answer with the covered charts withheld.

Optionally use the neighbours’ issues into the hidden station. If their total is I and the station's holdings at the cuts agree, conservation and nonnegative local funding give **x ≥ I−a−b**. Its unknown external funding would be x+a+b−I. No per-exposure funding amount, location, or upper budget enters that test. For several covered stations the reader adds possible counts, then adds the observable exits from any uncovered outlets. The ranges are sharp for these per-station cyclic-word and optional balance constraints. Every retained combination has local word witnesses; it need not be simultaneously realizable on the whole network. A unique count remains valid under any further whole-network constraints satisfied by the actual records.

**Phase 1, exposure 64.** Hide 32 and 33. Each of the four outside neighbours, 20, 21, 24 and 25, sent one and received one across its own covered contact. With the prior records and the mounted cyclic order the two covered stations had to contribute two exits in total. There were three visible exits. Unsealing showed one exit at each covered site and one concealed grant at each. This count works without the equal-holdings test or a grant log.

**Phase 1, exposure 77.** Hide 32, 33, 35, 36 and 37. The sole uncovered collector station, 34, recorded zero exits. With both the mounted cyclic order and equal holdings at the cuts the outside stations nevertheless infer **two exits**. The sealed scoring record identifies **one hidden grant at 35 and the two exits at 36 and 37**. For example, 31 paid 36 during its local entries 703–705 and heard nothing back; 30 paid 37 during entries 691–693 and heard nothing back. The calculation also uses the other visible neighbours and their compatible earlier hand histories. The grant site and the exit sites were excluded from the inference.

| Covered books | Window/mask comparisons | Exact with prior cyclic order | Exact adding equal holdings | Exact with equal holdings and hidden orientation |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,344 | 195 | 398 | 204 |
| 2 | 3,360 | 46 | 262 | 70 |
| 3 | 4,480 | 0 | 93 | 16 |
| 4 | 3,360 | 0 | 19 | 2 |
| 5 | 1,344 | 0 | 2 | 0 |
| 6 | 224 | 0 | 0 | 0 |

The 224 original exposures and 63 possible nonempty masks give 14,112 comparisons. Resetting to an unknown hand at every exposure never fixed an exact total. Retaining earlier records with the mounted cyclic order did so 241 times, including 104 with a positive grant somewhere behind the mask. Adding the equal-holdings condition yielded 774 exact counts, including 322 with concealed funding. With the cyclic orientation also withheld, 292 cases remained exact, including 36 with concealed funding. Without either a calibrated orientation or the holdings constraint, the prior count histories alone fixed no common-window total on these two openings. [Masked reader, controls and exact alternatives](check.py)

## The exact obstruction remains

On a separately settled whole Level 0 bank, give 33 and 34 simultaneous grants. In the comparison arm also grant one unit at covered station 35. Its one extra issue goes straight to collection at its credit 54, entry 112. All other 37 original working notebooks were exactly equal across arms. The same two visible exits and 36 working transfers permit either two or three actual exits. We reacquired both arms using the public kernel and checked every visible book against the [deposited fingerprints](../../openwave/collection/unknown-grant.json). No additional marker from 35 reaches its working neighbours during this extra issue. The earlier self-gated theorem therefore receives no new endpoint from which to certify it. [Native reproduction](control.py)

These measurements address outlet coverage and unknown local funding in OW-08, 09, 18, 24 and 25. They certify terminal debits and establish when missing one can be impossible to detect. Identifying disappearance of a particular parent, the species and charges of its daughters, their energies and any polarization dependence requires other shared measurements.

From this directory run `python3 -I -B check.py` with the public candidate's Python dependencies and C compiler. It independently reads both original archives, restores the two-versus-three native controls, and checks the stored results and player cards. The funding mask and covered words are revealed only for scoring.

[Replay this comparison in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=outlet-gates)
