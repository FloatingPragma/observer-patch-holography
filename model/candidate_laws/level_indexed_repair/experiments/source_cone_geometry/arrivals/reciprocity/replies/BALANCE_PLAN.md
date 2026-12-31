# Can the same opening budget keep the replies apart?

**Why try this?** On [ordinary Level 3](PLAN.md) we saw replies written three responder credits apart arrive together on one payment. In the first such case 1838 replies to 492. The route crosses stations near collectors. A missing payment can leave a later reply riding on the first report of an earlier one.

## 1 · What is the least opening stock for a prescribed train?

Use level-indexed repair v0.1. The final law remains open. Change the initial stock alone. Require every working register to issue on all three sides at each of its first r opportunities, including the sides leading to collectors. No further grant is allowed.

Let c be the number of collector sides at a register. Each full issue costs three. The most it can collect between consecutive issues is 3 − c. A register in lane zero must start with at least four and cover r − 1 deficits of c. A register in lane one can already collect 3 − c before paying and needs at least 1 + rc. These lower bounds are attained simultaneously. If every earlier visit paid all three, each working neighbour supplied its maximum. The next register therefore has at least four. Induction uses the service order only to prove the prediction.

For the reference Level 3 mesh the two lanes have 1,275 working registers and 15 collector sides each. Four units at every working register give 10,200 units. The lower bounds sum to 6,375 + 15(2r − 1). The largest r is 128, with no stock left over. Give each register exactly its lower bound. Predict that all working registers pay the full 128 turns. As a control move one unit from 1310 to 492 before launch. The first loss of a full turn should be at 1310 on turn 128. This control tests the guarantee. The early replies should be unaffected.

## 2a · What should arrive?

Repeat all 24 four-reply experiments on the balanced opening with the same instruments, plus the single displaced unit control on the ordinary seed 1477 with 492 calling 1838. Preserve both service orders and the writer-off comparison. For a test beyond the three stations keep every working receiver's first credit for every bit. Before inspecting them predict the following.

For a source in lane zero use the number d of working contacts in a shortest route to a receiver. Its first report reaches that receiver in intake ceiling(d/2). On the source itself use the first return, with d = 2. At that intake the first carrier is the first payer in local priority among neighbours one contact nearer the source. Use all working neighbours for a return to the source. With b working neighbours and one-based carrier position j the receipt credit is b times the number of preceding intakes plus j. A full transmission through each side makes one such shortest path available. No mark can travel ahead of these payments.

## 2b · What defines a tick?

For each listener count the payments from one fixed working contact. Verify its exchanges with the opposite book. Cross-check with a second contact. Dates of individual receipts within an intake use their actual incoming priority. The clocks can have different origins.

Each pair of stations is 28 working contacts apart. Predict the question at the responder's intake 14. For reply waits of 0, 3, 9 and 21 further credits, the responder first sends at its next opportunity after intake 14, 15, 17 or 21. Predict all four arrivals at both the caller and the outside witness at intakes 28, 29, 31 and 35. At any receiver add 14, 15, 17 or 21 to the direct intake prediction from the responder. Two marks should transfer the next two gaps between the named clocks exactly. This is a prediction for local counts. It supplies no duration per payment in physical time.
