# Two released units exchange places

Station 0 released one unit and station 8 released another. Sixteen payments later on each track, 0 received the unit from 8 and 8 received the unit from 0. Each receiver saw the same local ticket it saw when only its own unit was released. The intervening payers’ and receivers’ books establish which original arrived. The law attached no serial number to either unit. [Play both routes side by side · OW-04 and OW-07](https://ldc.floatingpragma.ai/?view=openwave&experiment=exchanged-pair)

## What the observers could check

**2a · Identify the moving bodies.** Settle the complete Level 0 sphere from the standard v0.1 opening, stock 4 and placement 1. All 38 working stations finish with one unit in reserve. Add one spendable unit at each of the two named homes. The two grants are the preparation. Ordinary service chooses every subsequent transfer. Every working recipient and payer can compare the side, absolute ticket ordinal and five-bit payload. Given their opening balances and local grants, they can tell how many spendable units each held. Trace a payment back through a payer only when it had exactly one possible funding unit. End a trace when an assignment becomes ambiguous. [Preparation and test fixed before enumeration](PLAN.md) · [Native law](../../RULE.md)

| Whole sphere | Source → receiver | Matched final payment | Receiver’s own reading | Identified payments |
|---|---|---|---|---:|
| Seed 1777 | 0 → 8 | 7 → 8, side 0, ticket 32 | credit 93, entry 189 | 16 |
| Seed 1777 | 8 → 0 | 5 → 0, side 0, ticket 34 | credit 101, entry 205 | 16 |
| Seed 1901 | 6 → 16 | 19 → 16, side 2, ticket 32 | credit 92, entry 187 | 20 |
| Seed 1901 | 16 → 6 | 3 → 6, side 0, ticket 34 | credit 93, entry 189 | 20 |

On seed 1777 with only 0 funded, 0's own unit returns on the same ticket from 5. With only 8 funded, 8's unit returns on the same ticket from 7. At **each** receiver the compact local book through that receipt matches its respective single-source control byte for byte, including side, mask and local credit. The installed clock reports add a measurable distinction. With 0 and 11 as the reporting stations, 8 already received their marks (100, 99) on its credit 91 in the two-source experiment and (99, 98) when funded alone. Station 25 independently received the same two different marks from 8 on its own credit 75, entry 152, ticket (8, 1, 32). All four sampled live entries at 0 agreed with its one-source control. These clock reports distinguish the two preparations at 8 and 25. Determining which original paid each endpoint uses the pooled intermediate receipts. A blank run has no new payments. [Local clock-report control](reports.py) · [Paired books, single-source controls and complete routes](witnesses.json.gz)

**2b · Can both receivers’ records belong to one causal history?** Take each selected receipt together with its local past and every issue required by that past, recursively. Combine the two sets. If the resulting book at either receiver extends beyond the stop it selected, those stops cannot describe the jointly held pair. Otherwise both lineages can be reconstructed backwards entirely within the combined past. For both examples in the table the pair also occurs at a committed pause when stepping ordinary service. The observers use their own credits and entries. No timing unit is assigned to a service call. [Executable causal and pause checks](check.py)

For a failing control on seed 1777, the original from 17 reached 4 on credit 97, entry 197. The original from 4 reached 17 on credit 93, entry 189. To explain the second receipt, station 4 must already have issued its entry **204**. Counting the two visits would have produced a false exchange. [Control and its two matched tickets](results.json)

## Same two grants, same final tickets, different origins

Give 0 its unit first. When 8 receives the original and forwards it to 5 on side 0, ticket 32 (credit 91, entry 185), release 8’s unit. The ordinary repair now lets **each original return to its own home**. At 0 the route has 20 payments and at 8 it has 12. The two receivers see precisely the same terminal tickets, credits, book entries, words and incoming clock marks (100, 99) as on the 16 + 16 exchange. Even 0’s entire exported journal through entry 205 agrees. Each arm has a joint causal past comprising 64 new entries at the same 17 stations. Backward tracing within those entries certifies both origins. The direct stops form a compatible history. Only the exchanged stops were also found at one pause of ordinary service. We tested every release just after the other unit’s eligible onward payment at the delayed home, four delays plus the original preparation. [Acquisition and direct control](direct.py) · [Both sets of traced routes](direct.json)

**Who could tell which experiment took place?** Two stations retain different compact payment histories. At 8, entry 184 was a debit in the exchange and a receipt in the direct arm. At 5, entry 196 received on two different incoming doors. Seven *additional* stations have identical compact prefixes but retain different native clock reports at their respective stops in the joint past: 4, 9, 16, 19, 24, 27 and 36. For example, station 4’s own entry 195, credit 96, retains (99, 98) in the exchange and (100, 99) in the direct arm. All seven distinguish the two preparations from the stored value at their last included local entry. Both reporters’ numbers refer to the last news that reached that station. [All 38 local comparisons](clock-witnesses.json) · [Native clock acquisition](witnesses.py)

This gives a conditional lower bound on the access needed for a quantum experiment. Suppose each station’s distinct, perfectly readable records occupy orthogonal subspaces of its local factor on the specified joint cut. If even one of the nine distinguishing station records is left untouched and unread, tracing it out makes the direct–exchange cross term zero. A downstream observable acting only on the remaining factors then gives the same answer for either relative sign. This follows from the zero overlap of the omitted record states. Nine local record factors therefore carry path information at these cuts. The information is redundant, and a later physical operation could act on several witnesses together. Ordinary service appends each paid word to the recipient’s or payer’s own journal. After the first differing entry at 5 or 8, extending either history by any number of ordinary payments preserves that entry. Waiting longer therefore cannot erase these two compact records. A complementary measurement on their coherent encoding would be a separate physical operation. [Native append rule](../../service.c)

Unexamined apparatus could retain further distinctions. The grants implement two classical preparations. Physically coherently preparing the alternatives, controlling their distinguishing records and reading the relative phase are still open. [Finite partial-trace proof in Lean](RecordPhase.lean) · [Earlier three-station experiment](../path_witness/README.md)

## How often the records certify an exchange

| Number of source pairs | Seed 1777 | Seed 1901 |
|---|---:|---:|
| All unordered pairs of working homes | 703 | 703 |
| Each original visits the opposite home before losing identity | 58 | 24 |
| At least one pair of opposite receipts has compatible local histories | 40 | 17 |
| Both visits occur, but every proposed pair of receipt stops conflicts | 18 | 7 |
| Both identified opposite receipts held at one ordinary native pause | 3 | 3 |
| Such a pause followed by both identified originals back at their own homes at a later pause | 0 | 0 |

Each entry counts preparations, even if several receipt pairs qualify. The last two rows require both selected endpoint receipts to remain the latest entries at their respective homes. A later merger or an uninspected preparation can defeat this reader. The two display cases are the first qualifying pairs in lexical order, one per opening. The censuses exhaust those two settled banks. They do not estimate a frequency for all openings or larger spheres. [Census totals and example events](results.json)

## What the exchange says about a particle description

The two recorded paths start and end with the same unordered pair of occupied homes. An observer who follows the payments obtains the transposition of their origins. There is an explicit collision-free description of both displayed exchanges in three spatial dimensions. Place station number v at (v, v², v³) for this construction and interpolate each pair of paid legs linearly. Each pair has four distinct endpoints. Four distinct points on this curve are affinely independent by the Vandermonde determinant, so the two segments cannot intersect. The checker also verifies that this ordering preserves every measured local entry of the two tracks. The parameter used to draw the legs has no clock calibration. Ranges, bearings and a common Lorentz metric remain to be measured.

If the two excitations are represented as identical point particles in this supplied space, an unordered pair of distinct points is specified by its center, positive separation and an unoriented separation direction. A loop exchanging the points reverses the lifted direction on the sphere. It represents the nontrivial loop in the real projective plane of unoriented directions. Traversing that class twice is trivial, so a flat scalar quantum exchange phase can give either +1 or −1. Both signs agree with every ticket in this experiment. To answer OW-07 the observer needs a relative-phase measurement comparing a direct and an exchanged alternative of the same two-unit preparation. The delayed two-source control supplies the direct route to the same matched endpoints. Its nine accessible distinguishing records specify what a proposed coherent analyzer must address. Equal mass, charge or a common particle species also require independent measurements. [Configuration-space derivation, §3.4.1](https://sites.krieger.jhu.edu/jared-kaplan/files/2016/05/QFTNotes.pdf#page=166) · [Which observers can retain the path](../path_witness/README.md)

## Reproduce

Run these commands here with the candidate’s Python, NumPy and native C compiler dependencies. The census resettles both full banks, runs every pair, and reruns the positive compatible cases a half-service at a time. The reports check separately reacquires the two-source and single-source controls.

```sh
python3 -B check.py
python3 -B reports.py
python3 -I -B direct.py
python3 -I -B witnesses.py
python3 -B cards.py
```

Check the conditional sign theorem from the repository’s Lean directory with `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/exchanged_pair/RecordPhase.lean`.
