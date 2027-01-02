# When a silent buyer can leave permission with a neighbour

**2a and 2b · Seven observers, four openings, six panels.** When B wants to pay H but hears nothing at the last intake, H can release the payment on its own next signed entry. B never has to detect the end of a silence. A mounted instrument takes a standing permission from B and compares it with H’s readiness at their contact. This works for all 108 silent authorized replies. It also matters **which observers can compare**. Releasing H’s next payment too early changes V’s own record in 210 of 408 runs while U’s entire signed book stays the same in every run.

[Counter check](ticks.py) · [Native replay](release.py) · [Guarded contacts](release.json.gz) · [Early delivery at V](early.json.gz) · [Controller measurements](ENVELOPES.md)

## A clock at each buyer

Use the [four preparations and doors](ORDERS.md#what-is-retained), on the complete Level 5 sphere and both bounded Level 202 scans, with either receiver priority. Each buyer counts every issue and every receipt from enrollment. A refused request contributes nothing. Call an issue by its destination in lowercase and a receipt by its source in uppercase. The letter e means the buyer’s own exterior door. The requested command ends at U’s kth receipt from S, including the associated replies. The first command has k = 2. The laboratory announces the command and its ordinal in advance.

Under both caps, just before the replies, the length of book i in the [earlier experiment](MIX.md) is

$$
N_i(k)=6k+\delta_i .
$$

Each offset uses at most three local entries. A bracket is one if its condition holds and zero otherwise.

| Buyer | Offset | Independent contact at the predicted length or within that prefix |
|---|---:|---|
| U | −[second is c] | kth receipt from S |
| C | −2[first is U] | kth issue to W |
| B | −1−[first is c] | both kth exterior issue and kth receipt from C |
| H | −4+2[first is V] | kth exterior issue |
| V | −2, −1, +1 for first e, h, d respectively | kth exterior receipt and receipt k+[first is d] from D |
| D | 2[third is v] | first issue to V after the kth exterior issue |
| W | −[first is d] | both kth receipts from C and D |

All **5,376 lengths** agree on the 768 J, K and G occurrences in the two archives. The offsets were calibrated on those records. Counts from a shared enrollment can serve as local triggers. Equal counts at different buyers imply neither simultaneity nor equal elapsed time. Without an announced command a length alone need not identify the service.

## Why six, and how the answers change the counts

At a completed command let $(x,y)$ describe the retained answers in the convention of [ORDERS](ORDERS.md). Write the sites in U,C,B,H,V,D,W order. The measured lengths are
$$
N(k)+(x,2x,1-y,2(1-y),1-y,0,x).
$$
This also works at the initial S with k = 1. The [reader](ticks.py) checks the formula against all 912 initial cuts and all 1,848 completed commands, including commands with one cap or neither. These counts include repeated prefixes.

Here is the finite implication. At a fixed opening, assume the measured [four reports](ORDERS.md#what-is-retained) of prices and next doors, cyclic service, no new grants, and k exterior receipts per exterior door. U has two such doors and C has none. Compare first to the report $(0,1)$ immediately before the replies with both caps. To obtain the report $(x,y)$ advance W → C → U once if x = 1 and B → H → V once if y = 0. These differences give exactly the required changes of holdings and next doors. Each transfer adds one entry at either end. This proves the displayed correction if these differences are unique. The comparison concerns totals. The payments need not be adjacent in the actual run.

Between two occurrences of the same reference report an increase of one in k can be accounted for by one full turn at every site. Each site pays three times and receives once per door. The internal neighbours supply one each and the exterior receipts supply the balance. Holdings and doors return and the length grows by six. For a difference of several ordinals use that many turns. To see uniqueness, two accounts with the same changes of doors could differ only by whole turns $t_i$ at each site. The same changes of holdings then give $(3I-A)t=0$, with A the internal adjacency matrix. The [determinant of $3I-A$](ORDERS.md#why-the-trigger-matters) is 816. Thus $t=0$. Subtracting the report correction at k = 1 fixes the seven intercepts above. The argument gives no extension to an opening with different reports or an untested exterior drive.

## Payment on a standing permission

The [V and P placement](ENVELOPES.md) supplies the two permissions. The instrument reads the relayed mark at B’s kth issue to C and at W’s own predicted length. For G it now follows four local rules during the ordinary service.

* B offers at $N_B$ if authorized. Pay H when H reaches $N_H$, or immediately if H is already there.
* On that receipt H offers to V. Pay when V reaches $N_V$.
* W, when authorized, pays C at $N_W$. C has already issued its kth payment to W, since W just completed the two required receipts.
* On that receipt C offers to U. Pay when U reaches $N_U$, or immediately if U is already there.

The two routes are disjoint. The enabling event of each payment leaves both participants finished with their ordinary contacts in this command. Moving that payment forward from the old laboratory cut crosses only actions on other participants. These actions commute on the signed books. Repeat for each next payment, keeping the order on each route. The acquisition tests the final books, the ordinary prefixes at issue and receipt, and the later commands. The merged order need not pass through a single instant with all seven books at N.

The laboratory still mounts the permissions at the contacts, supplies the continuing drive, arranges ordinary service with its two caps, and schedules other commands as before. In [the service](../../service.c) the mounted operation takes a payer and issues through its next door. The added comparison is made by the instrument. There is no new signal that tells B what happened at H, and no claim that an unassisted buyer can perform this comparison.

## What a receiver sees

The release test keeps the [serial order](native_orders.py) of ordinary contacts. At every possible change of a relevant book it checks the outstanding offers. For each payment count how many further **receiver entries** occur between offer and acceptance, excluding the payment itself.

| Payment | Zero | One | Two |
|---|---:|---:|---:|
| B to H | 108 | 108 | 0 |
| H to V | 0 | 144 | 72 |
| W to C | 216 | 0 | 0 |
| C to U | 216 | 0 | 0 |

The guarded run reproduces all fourteen signed books in all 408 arms with 432 G commands. The 108 waits at H are exactly the authorized cases where B receives nothing in the final intake. H signs its exterior issue. Removing only U’s wait leaves the same records on this serial order. A different ordering of independent ordinary contacts could change who has to wait.

Remove only V’s wait. On **all 216 H payments**, H’s receipt at V moves ahead of one or two other receipts at V. V can distinguish the alternatives from its own book by asking whether H paid before the last required exterior or D receipt. There are 210 distinct affected arms because some use G twice. The other thirteen books agree in each arm. U’s two subsequent readings agree on all 408 arms, giving 816 matching answers. The records support equivalence for that question at U and exclude it for the larger comparison that includes V. Agreement on the length of V’s book would miss this difference as well.

## Replay

Run `python3 -IBS ticks.py` for the independent count and contact checks. The rows in each archive give the panel, opening, word, list of G commands and fourteen signed books. Each G lists the ordinal and payments. A payment lists payer, payer length before issue and receiver lengths at offer and before receipt. The guarded and early archives have 436,325 and 436,301 bytes after decompression. The reader checks both digests, derives the entire second set of books from the first by moving just the specified receipts, and reads the later answers from U.

Run `python3 -IB release.py` with NumPy and a C compiler for all three native acquisitions. The run without U’s wait compares against the same guarded file. Earlier commands and [the mark acquisition](stamps.py) remain separately reproducible.
