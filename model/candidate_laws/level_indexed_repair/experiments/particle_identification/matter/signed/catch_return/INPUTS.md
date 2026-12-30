# Which payments belong to the incoming signal?

Receiver W (32674310) signs the same job after a single launch,
after twenty-one launches **and with no launch at all**. Even the
two usual restoration outlets agree. One paid test at 32676874
distinguishes the last case. It also reveals where the missing
work must go.

This is a prepared Level 202 experiment on
[level-indexed repair v0.1](../../../../../SPEC.md). The final law
remains open. [Plan](INPUTS_PLAN.md) · [Test payments](input_words.json)
· [Acquisition and independent checks](inputs.py)

## 2a and 2b · An extra witness for the work measurement

Use the [original optical guide and work comparison](../../../energy/rest_pair/optical_x/README.md).
Keep the doors exactly as mounted before launch. Give 1940 one
unit or leave it alone. After settlement, make the same bid at
A and X, one grant each. Complete the other five grants of the
ordinary job. The last two pay for restoration.

| Observation | Launch from 1940 | No launch |
| --- | --- | --- |
| X receives from A | Before the bid | During the bid |
| W hears M, then K, then pays 32674305 | Yes | Yes |
| 32674317 and 32676871 confirm both payments | Yes | Yes |
| First payee on a fresh one-grant test at 32676874 | 32676965 | 32676891 |
| Payments possible at 32676879 with two fresh grants | Two | One |
| Grants needed to leave the same working meter | 7 | 8 |

Read each test on a separate copy. Both outcomes of the one-grant
test give a positive payment with a matching receipt. Without the
launch, A initially points at X. A's first bid supplies the very
receipt at X that the incoming signal would have supplied. In the
[earlier vacancy control](../../../energy/rest_pair/optical_x/capture.py)
the preparation instead sets the doors to their positions after
capture. Its price comparison still holds.

Here the first two stages differ between the runs. All payments
from the third stage through both restoration outlets agree. With
no launch, 32676879 still lacks one resident. Two doors differ too.
One further grant at 32676874 pays 32676891, which pays back. Then
32676874 pays 32676879. This restores all holdings and ready doors
on the 22 work stations and neighbour 32676884, with the same next
lane. The earlier records remain different.

The [reader](inputs.py) first checks that the last five optical
payments give the stated opening of the loaded meter. It then
replays both jobs from the grants and bilateral entries. Count the
residents in the final working meter. From the unloaded opening
the increase is eight. From the loaded opening it is seven. A
worker cannot export its last resident, so even drawing on the
exterior requires at least that many new units, counting every
grant. Both prices are attained. The comparison restores this
instrument. It need not restore the whole upstream guide.

We first tried putting the eighth grant at X in the bid, as on
the earlier preset control. One payment then went from 33358354
through door zero to the physical collector 33358365. That bid
failed. The position of the extra grant matters.

## 1 and 2a · Many simultaneous sources, the same work

Follow either [optical path](STARTS.md) from 1940. Among the
upstream workers, 39 have an actual collector next door. Twenty
would pay it on their second issue. Take 1940 and those twenty
in route order as the candidate sites. Choose any nonempty subset
and grant each member one unit at launch.

All $2^{21}-1=2{,}097{,}151$ such choices give the same receipt
at X and the same three work trials. This is a finite implication
on each guide. The following argument explains why.

1. For counting issues, postpone every selected site except the
   first along the route. Starting there, one unit pays along the
   remaining route to X. The other grants can wait while this
   happens. Extra funding never disables a permitted payment.
2. Each later selected site has now paid once. Its extra unit goes
   to its collector. This finishes a legal sequence at settlement.
   By [least action](../../../photon/static_response/target_work/paired_releases/LeastAction.lean),
   every settling sequence has the same issue counts. Indeed,
   before a first excess over a settled count, each neighbour has
   paid at most its settled number of times through each door.
   The would-be extra sender would have at most one unit left.
   Interchange the two sequences for equality.
3. This argument fixes counts and final doors. A later source may
   issue before its first receipt. At the entrance to the meter
   only a single payment crosses, with no other input. The quiet
   last five payments therefore reproduce their order as well.
   The meter starts the bid with the same holdings and doors and
   no incoming traffic. Until the first issue of a funded stage a
   different starting lane can add only a quiet visit when all
   grants are at one site. Before the final two-site restoration,
   K has paid W and W has paid its target. That fixes the next
   lane as well. All three trials give the original payment words.

A separate paid test at each candidate recovers the choice. Compare
its first issue after settlement to the opening door, counting
forward modulo three. Before the first selected site the advance is
zero. At that site it is one. Thereafter one means unselected and
two means selected. The sites are pairwise nonadjacent, with no
shared neighbours. Pay each once on a separate copy of the settled
run with ordinary background service paused. The decoder uses only
the positive issue at each site. A physical collector has no paired
receipt. Every working recipient confirms the corresponding issue.

Within this fixed list of tests no site can be omitted. To see why
the first is needed, compare a launch at the first site alone with
one at the second alone. To see why any later site is needed, compare
the first site alone with that same launch plus the site in question.
Only the omitted test changes in each pair.

## 1 · What extra funding cannot erase

Keep the grant at 1940. Allow any further positive grants without
changing the opening doors or the payment rule. At settlement let
$D$ count the 39 workers above whose next door differs from the
original and $C$ count their payments to physical collectors. Then

$$D+C\ge39.$$

The ordinary flight remains a legal prefix for counting purposes.
All extra grants can be available from the beginning. Least action
therefore forces each of the 39 to pay at least once. To show its
original door again, that worker must have made at least one full
turn, paying its collector. With $k$ further units at most $k$ can
be lost because X still fills and all original residents remain.
Hence $D\ge39-k$. Without loss all 39 changes persist. This limits
attempts to hide the original flight with extra funding. A collective
excitation could still leave a measurable trail.

## Scope and replay

We tested 46 preparations on each circulation and each of two
collars, 184 settlements before the bids. These include all
single launches, every pair involving 1940, both alternating sets,
the full set, all except 1940 and the empty opening. The second
collar checks boundary sensitivity. The two-million count above
comes from the proof. Neither the number of inputs nor the price
establishes binding, electric charge, electron identity or rest mass.

Run `python -IBS inputs.py` for the recorded comparison. Run
`python -IB inputs.py --native` in the scientific environment to
reacquire both collars, all bids and the independent door tests.
