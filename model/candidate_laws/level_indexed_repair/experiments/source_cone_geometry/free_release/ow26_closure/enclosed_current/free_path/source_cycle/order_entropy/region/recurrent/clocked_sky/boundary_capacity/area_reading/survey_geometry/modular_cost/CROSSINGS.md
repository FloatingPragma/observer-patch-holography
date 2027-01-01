# Two leaves can recover the hub's book from the parity of its dates

**2a and 2b · OPH-15 and OW-26.** Give 33 three grants and 0 two. The same three signed leaf books can arise whether or not 0 turned a payment from 33 forward to 7. Even the dates 0 sends to 33 agree. But 7 can settle this question on its first receipt by reading whether 0 has received an even or odd number of payments.

For arbitrary interleavings at these two buyers the leaves together can recover **every** entry at 0 from the signed books on their side, 0's first door and the parity of the dates delivered to 7 and 65. One registered leaf alone can fail even with exact dates. Without dates, one triple of leaf books can admit twelve new hub books every nine issues of 0.

[Exact replay](crossings.py) · [72 native registrations](crossings.json.gz) · [The case with one grant at 0](RECEIVERS.md)

## A five-grant test

Use the [reversed Level 2 aperture](PULSE.md#what-33-will-hear), seed 2026. Take a single initial label at $C$ and none elsewhere. Give cleared unit grants only to $C$ and 0, with no reset or new labels. In the cycle at 0 let $A$ follow $C$ and $B$ follow $A$. In this test $C=33,A=7,B=65$. Start at next doors 0022 in order $0,7,33,65$.

Each row gives the dates on **0's receipt clock** delivered with its payments, in each leaf's own receipt order. A date counts the receipts at 0 through that issue. All packets here carry the label.

| Buyers | At 33 | At 7 | At 65 | Forward turns at 0 |
|---|---|---:|---:|---:|
| 33,33,33,0,0 | 1,2 | 2 | 2 | 1 |
| 33,0,33,33,0 | 1,2 | 1 | 2 | 0 |
| 33,0,0,33,33 | 1,2 | 1 | 1 | 0 |

Observer 0 pays $C,A,B,C$ in every trial. The first grant travels through 0 back to $C$. The next two grants at $C$ pay collection and then 0. This last payment funds exactly one of the remaining three issues at 0. It funds the payment to $A$, $B$ or $C$ respectively, and each of these three recipients pays collection. Thus even the complete book of $C$ with the two additional dates misses the distinction. Five is the shortest length where all three choices of a single registered leaf can fail in one group. The finite reader also checks that through four grants the dates at $A$ suffice given the first door.

**Apparatus.** The [native registration](MONITORS.md) pairs 0 with **one** leaf. On every receipt that leaf reads the latest credit of 0 and the first gateway at 0. These are direct payments from 0. The date is current because 0 updates its credit report on every receipt. We register the three leaves successively on identical copies and verify all signed books match across registrations. Combining the reports requires repeatable copies or two reporting links. A leaf is never given the funding order. When a registered leaf receives nothing, even its first-door report is absent. For the two registrations at $A,B$ this creates no ambiguity. If neither hears anything, 0 either never issued or issued once to $C$.

## Exactly which books remain possible?

Fix the identity of $C$, 0's first door and an observed triple of signed leaf books. No budget is needed. The leaves count how often 0 paid each of them. Its cycle fixes all its recipients in order. Match its payments to leaf receipts by ordinal. Split this list just after every payment to $C$, keeping any final tail. Each piece contains at most three issues.

If the immediate response to a payment goes back to 0, the next issue at 0 is **forced** by that receipt. This rule crosses a split if necessary. Each remaining issue starts a new path through 0. It spends either 0's own grant or a payment by $C$ from a grant there. Call the position free. For each piece count the possible assignments by three tests.

1. Among its free positions choose exactly as many payments from $C$ as the directly funded issues to 0 in $C$'s corresponding interval. Use the issues before the first receipt, between the two receipts or after the last receipt as appropriate.
2. For a piece ending at $C$, if the last directly funded issue in that interval went to collection, the last free position must spend 0's own grant. Otherwise the last payment from $C$ to 0 would start a path continuing uninterrupted until $C$ receives. There would be no opportunity for the trailing grant. A closed piece with no free position permits no intervening grants at $C$.
3. Check the labels delivered by 0. They turn on at its first receipt from $C$, whether forced or free. An immediate return from either other leaf carries the label on 0's preceding issue.

These tests suffice. In order through each piece, give a grant at 0 at each assigned position of that kind. For a position assigned to $C$, run the next grants at $C$ up to and including its next direct payment to 0. Each earlier one collects immediately. Before the final free position in a closed piece, include any remaining collector-only grants if the position belongs to 0. Rule 2 ensures none are left if it belongs to $C$. At an open end finish any trailing collector payments. Forced issues follow without intervention. This realizes every choice and the given leaf books. Different choices give different receipt positions at 0. **Multiply the numbers of choices per piece** to count the distinct hub books. This counts records once, regardless of how many orders realize them.

The leaf-side crossing records suffice for these tests if they retain directions, labels and each leaf's own issue count at each crossing. Indeed a payment back immediately after a receipt has the next issue number. A direct payment back is any other one. The issue count at the next receipt tells whether the last such payment was followed by a collector issue. No collector ledger or cross-leaf order enters the test.

## Two copies suffice for every length

Each piece has a fixed credit increase at 0, the forced receipts plus the number from rule 1. Thus all dates at $C$ are already determined. To fill the remaining dates, start at credit zero. Each issue advances the associated date by zero or one relative to the preceding issue. The date parity at $A$ or $B$ decides which. At $C$ use the known end date of the piece. A date advance identifies a receipt. A forced sender is known, and any other sender is $C$. The payloads then follow. This reconstructs the full signed hub book. The argument also applies to a tail shorter than three issues.

## Sharp growth without a reset

Consider stretches of $9r$ issues of 0 beginning with a payment to $A$, grouped into $3r$ triples $A,B,C$. Hold fixed the preceding records. Take the maximum over the possible leaf books and reports after a common preparation, holding the first door fixed.

| Leaf books plus reports | Maximum number |
|---|---:|
| No dates, or the exact dates at $C$ | $12^r$ |
| Exact dates at $A$ alone, or at $B$ alone | $4^r$ |
| Parity at both $A$ and $B$ | 1 |

In each triple, with $h$ free positions and $d$ directly funded payments from $C$ to 0, there are at most $\binom hd$ choices. In three triples $A$ and $B$ each return once, forcing the following positions. If they return in different triples the free counts are at most $2,2,3$ in some order. The product is at most $2\cdot2\cdot3$. If together the bounds are $1,3,3$, giving at most nine. Registering $A$ fixes the first position in each triple. Registering $B$ fixes the last, by subtracting its date from the known end date. In either case at most two choices remain. In the triple where $A$ returns, the middle position is also forced. This gives at most $2\cdot2\cdot1$.

To attain the bounds use $C=33$ and the following ten-grant blocks. Start each trial with one common block of that kind, then concatenate $r$ freely chosen blocks. Each restores its doors and the first block delivers the source label everywhere. The books and clocks run continuously.

| Next doors | Triples with returns at $A,B$ | Free counts |
|---|---|---|
| 1212 | First, second | $2,2,3$ |
| 1210 | First, first | $1,3,3$ |

For a triple with $h$ free positions, put two consecutive grants at $C$ into any of the $h$ slots among $h-1$ grants to 0. The first grant at $C$ collects, the second pays 0. At the end of every triple $C$ receives and collects, restoring its door. All choices give the same leaf books. The first line realizes twelve possibilities. On the second line each of the two triples with three free positions allows two indistinguishable choices for a fixed report at $A$, or two for a fixed report at $B$. This realizes four. The two separate registrations can require different pairs of choices.

Even prescribing **all 51 numbered path counts** can leave exponentially many interiors. After the common first block at 1212, concatenate $q$ copies of each of its twelve choices in arbitrary order. Each block begins at the same doors with every label present, so even each labelled path count is fixed by addition. The work by buyer, [forward count and matched means](FORWARD.md) agree. There are $(12q)!/(q!)^{12}$ different hub books. This is at least $12^{12q}/(12q+1)^{12}$ because the equal-count multinomial coefficient is the largest. The leaf books and all dates sent to $C$ are identical.

In the [finite record bound](https://github.com/FloatingPragma/observer-patch-holography/blob/main/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex), one counts joint records of a region and its exterior. For one fixed exterior here, $12^r$ distinct interiors already give $12^r$ distinct joint records. Counting the exterior books alone would report one. This establishes which information a proposed boundary measurement discards on this preparation. It supplies neither the weights of the joint records nor a proper area per report.

Run `python3 -IBS crossings.py` to check the 72 registrations, the earlier 8,910 native trials and every order through six grants over all 54 recurrent openings for $C=33$. Use `python3 -IB crossings.py --acquire` to reproduce the 72 registrations. The replay keeps the prescribed first door when testing the earlier trials. The all-length bounds follow from the argument above.
