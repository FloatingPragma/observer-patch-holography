# How long can P wait for one signal?

**2a and 2b · [The eight enrolled preparations](README.md) · [Replay](gap.py)**

P can tell a delayed payment from a decision to wait using **one new difference of two delivered dates**. H's first units can arrive separately at any whole contact from 64 through **85**. The decision is ready on P's 87th direct receipt. If the laboratory can hold all first units until 86, even P's whole available record cannot guarantee a minimum-cost turn by the same deadline.

This is a different timing question from the [window for delivering a known correction](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/DELIVERY.md). Here P needs the early payment to find out **which** correction to buy. We keep the final funding contact at 96.

## The four readings

On the first block H uses [the six replies at 1, 3 and 5](../../../switch/ARMS.md#an-earlier-reading-at-h-alone) to identify the opening. H instructs the laboratory at contact 64. Only the payments in the table are released early. All come from the minimum bill for H's own turn.

P reads A's reply in group 3 and B's in group 7, one bit each. From the dates $r_j$ on the direct receipts from H, P computes $s_j=r_{j+1}-r_j-1$ at $j=19,86$. Each is the sum of H's two branch replies. Read the following codes in order $A_3,B_7,s_{19},s_{86}$. The columns describe the two door orientations. P can look up the code without knowing the orientation.

| Opening | Early payment at H | First orientation | Second orientation |
|---|---|---|---|
| X+ | One near C | 1120 | 0111 |
| Y− | Wait | 1121 | 0112 |
| X− | Two outer D | 1101 | 0101 |
| Y+ | Wait | 1100 | 0100 |
| Z++ | Wait | 1000 | 0000 |
| Z+− | Wait | 1020 | 0022 |
| Z−+ | One near C | 1111 | 0012 |
| Z−− | Wait | 1110 | 0011 |

After reading the code, P pays the registered minimum for A and B at 96. H pays the balance for C and D. Each buyer can infer the next ordered pair from its own earlier pair, as in the [cost proof](README.md). This test requests just the first turn.

The number of readings is sharp for one restricted menu. Keep $s_{86}$, the signal policy above and fixed choices among $A_j,B_j,s_j$ at $1\le j\le63$. On the two orientations together, all 17,766 choices of two earlier readings still confuse two different preparations. The three in the table suffice. No claim about adaptive choices or larger reports is needed.

## The deadline

With H's clock alignment the near service just after contact $j$ gives group $j$. The [arm calculation](check.py) therefore reads element 22 of the replies starting at contact 64. The [replay](gap.py) enumerates all 22 arrival contacts for each near payment and all 253 unordered pairs including coincidences for the two outer payments. In each case the entry at group 86 has the value used above. By 96 each arm has the same surplus and next doors it would have at its shifted periodic position. The [word calculation](README.md#which-information-reaches-each-buyer) now gives all 43 required replies.

For failure at 86 compare X− and Y+. The same A and B reply in both. The other pair is exchanged, so H delivers identical dates to P before a distinguishing payment. On X− both required corrections at H are purely outer. None can affect a near reply at 86 when released at 86. On Y+ only D must move, by four. Its one near unit cannot reach the return door on this service, even with the outer unit also admitted. The replay checks every subset of both minimum bills. P's entire local prefix through direct receipt 87 stays identical, even if P makes its own earlier payments based on the common prefix. P needs different targets in the two cases. This rules out any guaranteed minimum in this apparatus if all early delivery can be postponed to 86.

## Native controls

Run `python3 -IBS gap.py` for the finite checks and `python3 -IB gap.py --native` for the full detector. The latter also checks a digest covering all ten books and both streams of received dates. On the two placements, both orientations and both intake priorities, delivery at 85 gives all 64 correct turns. Splitting the X− payments between 64 and 85 gives another eight. At 86 the eight late X− cases give P the Y+ code. Both A and B miss the target while C and D meet it. The eight Y+ controls still agree. Changing the delivery time can change the books even within the successful interval.

The controller, training table, funded contacts and counted origin remain supplied. These records predict a driven response. An unprompted period and a physical conversion from contacts to seconds remain open.
