# Can one clock predict the other stations' intervals?

## How much can near reciprocity miss?

On one mounting suppose instead that $|d_{uv}-d_{vu}|\le\eta$ on every selected contact. Measure the combined spread at a station by its last working issue less its first, plus its last receipt less its first. These are the exact largest spreads in units of $\eta$, maximizing **separately** for each station.

| Level | Mounting | At station 0 | Worst over all stations |
|---|---|---:|---:|
| 0 | A | 24 | 28 |
| 0 | B | 10 | 22 |
| 1 | A | 14 | 84 |
| 1 | B | 6 | 38 |

The [calculation](limits.py) uses a vertex for each contact end with value $S+R$. Moving back one place on a local list can increase this value by at most zero. Crossing a contact can increase it by at most $\eta$ in either direction. Starting at the first contact of the chosen station, find the least number of crossings needed to reach its last, allowing any such backward moves. The path bounds the spread.

For attainment set every vertex value to its minimum crossing count from that start times $\eta$. The checker verifies all local and cross-contact inequalities. Use half these values as centres in the date construction above, separating issue and intake windows by choosing $\epsilon$ larger than the entire range of the centres. All trips are positive and the differences obey the bound. Repeat with a sufficiently large shift between groups. This calibration permits ties at one station. It requires no fixed handling cost. The factors show why even a small error in reciprocity can matter.

A [different door setting](ORDER.md) allows strict dates even at zero error. The [instrument count](ANCHORS.md) gives the minimum number of additional local intervals that would determine all midpoint gaps even with no reciprocity error.
**2b · level-indexed repair v0.1 · complete Levels 0 and 1.** With reciprocal transfer times, one station's measured midpoint interval would predict the corresponding interval at every working station. The [books](README.md) identify the two ends of each comparison. The spacing between successive midpoints can still follow **any** strictly increasing sequence. The final law remains open.

[Preparations and readings](README.md) · [Exact witnesses](timing.py) · [Earlier reversal test](../../../experiments/collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/outside/arms/REVERSALS.md)

## A test on the first K exchanges

Give each local book nondecreasing dates in compatible units. Each directed transfer takes positive time. Allow ties between entries at one station. For contact $e=uv$ in one group, call the issue and receipt dates at $u$ by $S_{u,e}, R_{u,e}$. Put
$$
 m_{u,e}=(S_{u,e}+R_{u,e})/2,\qquad
 d_{uv}=R_{v,e}-S_{u,e}.
$$

These $d$ include any work between writing the issue and booking the receipt. Then
$$
 d_{uv}-d_{vu}=2(m_{v,e}-m_{u,e}).
$$

Orient each contact once as in the [plan](PLAN.md). Payments still go both ways. At every station in mounting A the contacts pointing in come before those pointing out in **both** local lists. B exchanges the groups. An oriented walk can reach every station from every other. The [checker](verify.py) verifies this from the working contacts and checks both local orders in every selected group.

On any directed closed walk sum $d_{uv}-d_{vu}$ along the arrows of A. Each visit contributes twice the mean on the entering contact less twice the mean on the leaving contact. This is nonpositive in A and nonnegative in B. Either of the following suffices to force zero.

* On one mounting require reciprocal durations. More generally the directional difference may be a difference of station offsets. That difference sums to zero.
* On two mountings require that the walk sum keep its sign, including zero, between A and B. Use the same walk and group number in both. The sizes may change.

For the second test it suffices to use the walks below. Each contribution must vanish separately. To compare the first and last working contacts at a station, enter through the first and leave through the last in A. Take any directed route back to the starting neighbour. The longest of the chosen closed walks takes 28 contacts on Level 0 and 98 on Level 1. Visits may repeat. The two means agree, so the two nonnegative differences of issue dates and receipt dates vanish separately. Every intervening working contact ties too. B gives the same conclusion with the two sets exchanged.

## What one calibrated interval would buy

Now write $S_{u,k}, R_{u,k}, m_{u,k}$ for the common issue, receipt and midpoint at station $u$ in group $k$. With reciprocity the midpoint agrees across every edge. More generally suppose $d_{uv}-d_{vu}$ stays fixed between groups $i$ and $j$ at each edge, with the ties proved above. Subtraction gives
$$
 m_{v,j}-m_{v,i}=m_{u,j}-m_{u,i}.
$$
Connectedness carries the interval everywhere. This prediction uses no synchronization of starts. A fixed dispatch cost per sender and intake cost per receiver on top of reciprocal flight satisfy both conditions. Arbitrary waiting specific to an incoming door can violate them.

Write $w_u=(R_{u,k}-S_{u,k})/2$ for one group. It can be negative at a station that receives before issuing. Then
$$
 (d_{uv}+d_{vu})/2=w_u+w_v.
$$
Every alternating sum of half round trips on an even circuit vanishes. Removing a common dispatch and intake cost at each station preserves that zero. Thus a nonzero independent alternating flight sum would reject this interpretation of these exchanges. A common time for each issue group and receipt group is already restrictive for geometry.

## Why the readings still leave the rate free

Choose arbitrary strictly increasing centres $t_k$. Choose $\epsilon>0$ with $4\epsilon$ less than the smallest gap. Set $S=t_k-w_u$ and $R=t_k+w_u$ with $w_u=2\epsilon$ at even stations and $w_u=-\epsilon$ at odd ones. All working transfers take $\epsilon$ and orders hold. Sink issues share the issue date. These selected dates extend through settlement. In each remaining half-service use one common issue date later than every preceding entry and put all its receipts $\epsilon$ later. This constructs possible dates. It assigns no measured time to service order.

Even fixing the round trips and all closed walk sums is insufficient if the directional differences can drift. Shift both dates of station 0 in the second group by a small positive amount less than $\epsilon$ and the slack to the next group. Every affected duration stays positive. The two directions on each affected contact change oppositely. Every walk still has zero sum, yet the first midpoint interval differs at 0. Both examples preserve the five measured first deliveries.

## How large must a change of apparatus be?

Here require at least $a$ units between successive issues and $b$ between successive receipts in their respective groups. Use common units, with $a,b\ge0$. This is a separate test. For each of the first K groups, **some directed duration changes by at least $3(a+b)/2$** between A and B. This bound is sharp over the selected groups. Even allowing any change of symmetric flight times per contact and of additive dispatch and intake terms per station leaves the same lower bound on the largest absolute residual.

Use these oriented circuits, closing back to the first station.

| Level | Circuit |
|---|---|
| 0 | 1 → 2 → 7 → 8 → 5 → 16 → 19 → 10 → 1 |
| 1 | 0 → 7 → 2 → 13 → 14 → 9 → 0 |

All these stations have three working contacts. At each visit the entering and leaving positions have spans one and two in the two mountings, in some order. Their sum is three because the orders exchange two consecutive blocks by rotation. Thus the closed walk sum increases by at least $3n(a+b)$ on a circuit of $n$ edges. Symmetric changes cancel between directions. Station terms telescope. The remaining $2n$ directed changes must include one of the stated size.

For attainment consider a local list of length $g$ with spacing $h$, including the sink for issues. Suppose B moves the first $p$ entries of A to the end. Use zero-based rank $j$ within each list. Give A the offsets $h(j+g/2-p)$ and B the offsets $hj$. Each entry moves by exactly $gh/2$ in absolute value. Apply this to both lists with the appropriate spacings. All issue lists have length three. All intakes have length two or three. Hence each directed duration changes by at most $3(a+b)/2$.

Space the even launches, odd intakes, odd launches and even intakes far enough apart to accommodate every offset. All legs can have **one fixed positive flight time** shorter than the least transfer, with the remaining wait before booking at the receiver. This allows the receiver to select waiting items by door. Later entries can be placed after these groups. The bound concerns the selected groups alone. A changed recorded delay therefore gives no evidence by itself for a changed physical path.

### Intake alone through settlement

For $a=0$ the same sharp value $3b/2$ holds **through the entire settled books** when comparing the same directed contact on the two mountings. The first group proves the lower bound. To attain it, keep the full intake list at every station and reserve its slots even when some payers are absent. In each remaining half-service issue simultaneously and use the same receipt offsets as above. Every actual intake is an ordered subsequence of the installed slots. Choose the spacing between successive services large enough for the positive flight and all waits. Thus all payments on a given arm retain its own duration, even when total payment counts differ between runs. On each working contact compare only ordinals present in both.

In local terms the two extreme working arms on a three-contact circuit exchange their order. The change in their **signed** receipt difference alone has magnitude at least $3b$. That is the sum of the two rank separations times the minimum step. One receiver can see this ordering effect. The circuit shows how much must survive after subtracting common endpoint costs. Allowing a different intake cost for each arm can absorb the effect completely. The [serial example at 38](../SERIAL.md) uses other preparations and separately supplied intervals.
