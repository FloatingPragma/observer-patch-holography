# Can the two signed readings move together?

**One observer can distinguish an early launch from a late one even when every contact carries the same total number of payments.** At 32676880, reversing the order of launch and drive reverses the first two payers. The two signed outputs alone are ambiguous. Even without a launch, the drive produces both output signs and both witness payments.

On the [original unassisted flight](README.md), the negative reading moves once from B to D. From D's first receipt onward the single surplus cannot leave exactly one +1 and one −1 at two new stations and clear every other signed change. This holds wherever the surplus ends. It leaves open an excitation spread over multiple records.

## 2a and 2b · What the witnesses receive

Use the ordinary [Level 202 law](../../../../../SPEC.md) and the [measured charge coefficients](../../../charge/README.md). Every change compares a site with its own opening. The signs add modulo three. The guides, initial residents, receiving priorities and subsequent grants are laboratory choices. The original optical release has no source marks. The two circulation senses and both physical collars agree.

First let the release from 1940 settle through T → B → D → N. Place separate neutral drives at A = 32676979 and N = 32676893. Each receives the stated number of new grants at clearance. The readout stations Y = 32676982 and Z = 32676882 start empty. Their stock coefficients are −1 and +1 respectively. Each has only neutral neighbours. Two receipts at Y therefore leave +1 and two at Z leave −1. At their own second receipts they can each pay one task without further funding. The two tasks go to vacant witnesses 32676981 and 32674317.

| Launch | Grants at A, N | Complete changes after settlement | Witnesses paid |
| --- | --- | --- | --- |
| 1940 | 0, 0 | T+, D− | Neither |
| 1940 | 4, 0 | Y+, D− | Left |
| 1940 | 0, 5 | T+, Z− | Right |
| 1940 | 4, 5 | Y+, Z− | Both |
| Off or stopped at 2011 | 4, 5 | Y+, Z− | Both |

The last two rows give byte-identical books at Y, Z and both witnesses. The reader reconstructs every bilateral payment, including door changes at the donors. It also checks holdings and next payees by spending to refusal and buying one more issue on copies. Thus even an apparent transfer that clears both earlier signs and delivers a spendable task at each new site admits a drive-only explanation. [Plan and sequence](TRANSFER.md) · [72 exposures including the clock tests](drive.json.gz) · [Native acquisition](drive.py) · [Independent reader](drive_read.py)

## A record that survives the dark control

Reduce A's dose to three and keep five at N. On the separate detectors the illuminated and dark preparations now both leave A+, T−, Y+, Z−. To compare arrivals, route Y through V = 32676977 and Z through C = 32676887 to empty M = 32676880. Give V priority there. M hears V then C on the optical flight and C then V on a blank or shuttered launch. With C priority it hears C then V throughout. A missing V resident suppresses that input. Removing C's resident suppresses its report on the original flight, but on a B replacement an extra payment from T can fund C anyway.

The B replacement copies the first two payers. It also causes Z to pay a second time. For a held test, route that issue through 32674317 and 32674318 to E = 32674313. E starts empty and receives M's first payout. With the other input E can return a payment to M. At clearance, three closing grants at V guarantee a payment to M on V's next turn. This gives every comparison an actual third receipt. Read the first three payers, ignoring issues in M's notebook.

| Source | V priority | Middle return relay empty | C priority |
| --- | --- | --- | --- |
| 1940 | V C V | V C V | C V V |
| Off or shuttered | C V V | C V V | C V V |
| B instead of 1940 | V C E | V C V | C V E |

The three-way distinction is conditional on the enrolled sources. Of five earlier guide replacements, 32676988 copies B's three payers. The other four copy 1940's. At 32676991 and 32676986 even the entire set of later drive and closing books agrees with 1940. The comparisons establish a route-dependent response on one observer's clock. They give no universal duration for a receipt. [54 tests](third.json.gz) · [Acquisition](third.py)

## Which payments did the optical admission add?

With all grant locations and totals fixed, [ordinary settlement fixes the directed payment counts](../../../charge/neighbourhood/panels/README.md) independently of grant order. A legal issue sequence stays legal with later grants available earlier. At the first issue beyond another completed sequence's total at that site, the payer has received at most the other sequence's final receipts and issued as much. It cannot pay. Exchanging the sequences proves equality. The ordered notebooks need not agree.

Subtract every dark directed count from its illuminated counterpart with the drive fixed. These differences must be the traffic produced by running the drive first, clearing it, then admitting the sole grant at 1940. Only one surplus can then travel, with each door determined by the settled drive. This predicts a real path on a separate preparation. It does not label individual payments in the original overlapping responses.

* With no drive, the flight ends at N. With only five grants at N it ends at 32676879.
* With three or four grants at A in the tested settings, it goes from 32676991 to 32676988, back to 32676991 and into 32676984. It reaches neither B nor the two reporters. Observer 32676984's next task price falls from two grants to one.
* With both relays and V priority, M hears C then V when the drive runs first. It heard V then C for launch first. All directed totals, final holdings and ready doors agree. C priority removes the order distinction.

All 18 reversed exposures reproduce the predicted tickets on both collars. [Records](reversed.json.gz) · [Acquisition](reversed_drive.py) · [Subtraction and route check](reversed_read.py)

## 1 · Why one surplus cannot move the complete pair

Start immediately after B pays D for the first time. The [prior measured cuts](books.json.gz) give changes T+, D− with the only available task at D. Fix only doors already used through that receipt. Allow arbitrary untouched doors, including D's, and any other quiet residents consistent with the flight. No new grants. The original question put the final task at one of the new signs. The following stronger test removes that restriction.

Suppose the complete pair first appears at two new sites. A payment to \(v\) transfers \(q_v\) between the signed accounts. Therefore this first occurrence must end at one of the 36 nonzero coefficients, even if that site has just been cleared. There are 85 possible signed reporters including neighbours, leaving 83 choices for the new positive and 82 for the new negative site.

Let \(a_{uw}\) count payments on a directed contact after the original cut, \(d_u\) issues and \(r_u\) receipts. For new locations \(p,m\) the necessary conditions are

\[
r_u=d_u+[u=v]-[u=D],\qquad
[u=T]-[u=D]+q_ur_u-\sum_w q_w a_{uw}
\equiv [u=p]-[u=m]\pmod 3.
\]

At D all neighbours are neutral, so clearing D requires \(r_D\equiv2\pmod 3\). For \(v\ne D\) this gives \(d_D=3n\). For \(v=D\) it gives \(d_D=3n-1\). D then still has its resident and the arriving surplus. One more legal payment to a neutral working neighbour completes the turn and preserves all signs. This extension bounds the preceding counts too.

By the [excursion bound](../../../charge/transfer/second/extension/MEETING.md), at most one payment per directed contact occurs before the third return to the starting point. Opposite counts differ by at most one. Counts out of a site differ by at most one by cyclic service. On a shortest seven-contact path from D to a collector, the forward count starts at \(n\), drops by at most two per step and ends at zero. Hence \(n\le12\), bounding every directed count over all excursions.

[The finite check](free_pair.py) enumerates these local possibilities on 148 registers including two layers outside the reporters. Traffic across the retained boundary is allowed. It matches both ends of every internal contact and branches over the two sign locations and any remaining local choices. **No assignment survives for any of the 36 × 83 × 82 cases.** As a positive control, fixing the actual T → B → D payments accepts movement of the negative reading while the positive stays at T. Dropping the last payment or reversing the two signs fails.

This rules out clean relocation of these two single-station changes on this preparation. It leaves other meters, multiple surpluses, moving regions and further signed residues open. It supplies neither electromagnetic identity for the launch nor electric charge, spin or rest mass for a lepton.

Run `python3 -IBS` on `free_pair.py`, `drive_read.py` and `reversed_read.py`. In the native environment run `python3 -IB` on `drive.py`, `third.py` and `reversed_drive.py` to repeat both collars.
