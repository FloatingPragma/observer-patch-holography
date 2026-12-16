# A colour reply on all sixteen survey paths

**A first reply counts the route through the contacts.** At 2, a reply from 1 takes the same time as one from Y. Observer 5 also gets equal times for those two turns. The proposed straight distances disagree with the second equality even after allowing for different clock rates and endpoint delays.

[Simulation](tree_reply.py) · [All 32 directions](tree_reply.json) · [Independent checks](test_tree_reply.py) · [The proposed survey](../row_26/survey_rank.md)

## 2a · What the holders record

Use [the six holders and X](../row_26/charge_profile.md) at 1235, Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. This is a simulated follow-up. Park the [balancing companions](visitor_balance.md) of X. Start a single +1/3 colour there in the positive port 0 ray, put a vacancy at Y (1370901771) and set all active fluxes to zero. On the six main holders use three uppers and three vacancies. Use both signs of F,R,V₀ at I/20 ± D/4096 and of the complement U at I/20 ± U/40 as in the exchange experiment. The new contact at Y changes the experiment. The three repeating sets are (45,3X,2Y), (56,23), (34,12). The rest of the network stays parked.

1. For each directed pair in the survey count six continuing writes and then wait until just before the next outward visit. Count every wait on each holder's record. Require a positive charge at the sender.
2. At the first possible arrival require that charge at the respondent. On success apply six booked π/6 pulses at port 1 there. Account for those operations separately from the guide visits. Interpose no detector along either leg.
3. At the earliest possible return require the sender to see the charge in the colour subspace orthogonal to its launch. Failures at **any** step count against the joint rate. Repeating the turn on port 0 gives zero. The schedule, copies, colour reference, cuts and pulse slots are supplied.

| From, to | First outward visit | Return | Difference on sender's clock | Lowest joint rate over eight arms |
|---|---:|---:|---:|---:|
| 2, 1 | 9 | 12 | 3 | .03214 |
| 2, Y | 7 | 10 | 3 | .02106 |
| 5, 1 or Y | 7 | 19 | 12 | .00003045 |
| 6, 1 or Y | 8 | 23 | 15 | .00000761 |

These are predicted rates. A total absolute error below .0000038 per arm still separates every listed response from the ideal null. Resolving a visit requires matching the sender's two local records. Including the layer that first sends the visitor adds one count to every difference.

## 1 · Why the preparation affects the launch rate

In the tree each edge has one visit per three writes. Forward and backward gaps between consecutive edges add to three. At the turnaround the next visit on the same edge costs three. Hence a route of length l gives a gap of 3l. A missed visit delays the next possible crossing by a whole period. A detour would have to go out and back through an edge, which also costs at least one period. Neither can occur on a first arrival. This applies separately on the two legs with the required turnaround.

With a single colour, crossing an occupied or vacant neutral neighbour has the same transfer probability p = (g sin w / w)², with g = π/4 and w² = g² + (1/216)². Active encounters at which the visitor must stay contribute 1−p. Conditional on this unique route, the remaining neutral changes are unitary. Thus for s active stays the return effect before the colour test equals the launch effect times p^(2l)(1−p)^s. The final colour test retains .9977708764. The full 280-word calculation checks the effect identity on the entire 20-dimensional input, including coherence. Preparing a different neutral arm can change the probability of being ready. Neither the time nor the first reply per ready trial distinguishes these arms.

## 2b · An endpoint control

Allow positive sender gains aᵢ and independent sender and turn offsets bᵢ,cⱼ. If aᵢ Tᵢⱼ = dᵢⱼ + bᵢ + cⱼ, the two equalities in the first four paths force

    d₅₁ − d₅Y − d₂₁ + d₂Y = 0.

The [shared colour slots](../row_26/survey_marks.md) give √(6+6h) − √(2+2h) > 1.24 for h=1/√5. The planar field choice h=1/2 fails too. Even giving each edge its own fixed additive travel cost cancels at the same fork. This excludes using this first reply as the straight ruler under the stated calibrations. It leaves other propagation phases and path-dependent delays open. No change of geodesic range, common physical clock or gravity follows from these counts.
