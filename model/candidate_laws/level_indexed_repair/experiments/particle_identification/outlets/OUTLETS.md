# Which event supplied station 21's three inferred exits?

[Two neighbours can also recover the outlet's funding](active/README.md) when they can probe matched copies. On the first bank, station 32 received no direct grant in the first of the three exposures and one in each of the other two. The comparison below asks which grant could pay each exit.

**Each exit belonged to a different, separately funded exposure.** On each of the two complete Level 0 openings, one of the three terminal debits at 32 can even be traced uniquely to that exposure's grant at 32. The others permit two or four different grant origins. The exposures were cleared separately. On these records the three debits cannot be three spendable descendants of one native grant.

**What 21 knows on its own clock.** On opening 0, it receives tickets 19 and 22 from 32 at credits 76 and 85, entries 154 and 172. On opening 1, the markers are tickets 20 and 23 at credits 81 and 90, entries 164 and 182. At 32, exactly one door leads to collection. Between consecutive payments to 21 there is exactly one collector payment, by cyclicity of its three doors. The count of three follows from the difference of the marker ordinals. It fixes a count between the two *issuing events at 32*, without a source log or synchronization. The [original outlet test](../../outlet_bounds/README.md) checked the hidden book after the forecast.

**New test with independent exposure boundaries.** We opened the grant register for scoring, matched all working issues and receipts in each relevant exposure across the 38 working stations, and reconstructed each possible individual funding origin. The window numbers below use the archive's zero-based indexing. Each named grant adds one unit. All working stations end each of these windows with zero spendable surplus, and no matched payment remains in flight. The collector exhausts the admitted units before the next grant window.

| Opening | 32 entry | 32 credit | Funded window | Number of grants / total collected | Which grants could have paid this exit? |
| --- | ---: | ---: | ---: | ---: | --- |
| 0 | 114 | 55 | 1 | 5 / 5 | 33, 34, 36 or 37 |
| 0 | 119 | 57 | 3 | 5 / 5 | 32, 35, 36 or 37 |
| 0 | 124 | 59 | 4 | 2 / 2 | **32 only**, with 33 independently funded |
| 1 | 117 | 56 | 3 | 5 / 5 | 32 or 37 |
| 1 | 122 | 58 | 4 | 2 / 2 | **32 only**, with 33 independently funded |
| 1 | 127 | 60 | 7 | 5 / 5 | 32 or 37 |

**Why the origin bounds are exact for these books.** Consider the route of one distinguished grant at a time. On a receipt its viable origin labels are added to those already possible in the pocket. On an issue any one available spendable unit may pay. Every possible origin at that pocket may therefore take the outgoing ticket. If a second unit is available, the distinguished unit can instead stay by spending another. When the holding is emptied, no prior label can remain. These rules propagate the exact *individual* possibilities by induction in paid causal order. We cross-checked every outlet in all six exposures by enumerating every joint assignment of the two or five grants throughout its complete set of tickets. Each individual possibility in the table occurs in a legal whole-exposure assignment. No individual unit ever branches.

In particular a shared source *address* in different exposures would mean distinct grants. Distinct named particle products would require a single identified parent event, a joint detector window associated with it, and independent daughter responses such as charge, energy, momentum or an energy deficit. The receipts at 21 alone do not record them. The covered-station test gives an exact exit count. To infer a product count, independently identify one parent and its coincidence window, establish complete coverage, and calibrate exactly one counted debit per product. These whole Level 0 source records supply no measurement of a Level 202 species.

Run `python3 -I -B outlets.py` with NumPy to verify the [two original NPZ files](../../../openwave/collection), their SHA-256 values, the matched tickets, the clearance conditions and the [six inferred ancestry sets](outlets.json). This comparison uses previously deposited data.
