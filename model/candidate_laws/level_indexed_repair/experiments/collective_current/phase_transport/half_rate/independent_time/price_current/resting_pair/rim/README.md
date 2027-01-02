# When does a change at the rim reach U's current measurement?

**2a and 2b · OW-02 and OW-03.** The [plan](../RIM_PLAN.md) kept opening 54, the first bounded Level 202 mounting and ordinary receipt priority. On four paid preparations at A (64784) and B (65248), add three grants to one rim worker when releasing the system. Try every rim worker once. The 120 runs are variations on a [selected apparatus](../SECOND_PLAN.md). No further commands occur in the free books.

**79 of 120 runs passed the joint test.** The [clock and return check](TIMING.md) certifies all 21 gaps and the route on every run. The resting bill predicts the return intake in 115. Of the five return misses, only the blank with the extra grant at 64844 gives the full predicted current sequence. U receives the return at intake 15 instead of 17 there.

## What survives the change

All four preparation and bid records match the [original trials](../second.json.gz) before release. At clearance each of the 30 rim observers counts receipts from the 136 enclosed workers minus payments back to them. Their sum gives **the predicted net in all 120 runs**, even with the extra three units. The extra funding is on their own side of the boundary. This measures a balance of work in the declared grant unit. Identifying that balance with rest energy remains an assumption.

U (65180) marks each alternating receipt group from P (65157) and S (65171). Use the [same two oriented currents](../../../joint_current.py) at each of the twelve marks P5, S5, …, P10, S10. Exact agreement requires both signed integers at every mark. The original blank alternates (1,1) and (−1,−1). Both single captures start at (−1,0) and turn a quarter turn counterclockwise per mark. The double starts there and turns half a turn.

| Prepared | Resting bill | Rim net | Exact currents | Predicted return | Joint passes out of 30 |
|---|---:|---:|---:|---:|---:|
| Neither | 4 | 88 | 24 | 27 | 23 |
| A | 3 | 89 | 20 | 29 | 20 |
| B | 3 | 89 | 16 | 29 | 16 |
| Both | 2 | 90 | 20 | 30 | 20 |

The **40 misses** rule out using the resting bill alone to predict the two currents on this domain. With extra funding at 64842, A and B have the same bill and rim net. At P6, A gives the predicted (1,0) and B gives (1,−1). In 32 of the 40 misses even U's own book through S10 is unchanged from the corresponding unperturbed launch.

## Which records changed?

Stop at the end of S10 in U's book. For every receipt from a member of the 24-reader panel include that payer's book through the matching directed issue, counting from release. Repeat for the new prefixes until all such receipts are matched. Keep outside receipts without tracing their issuers. Repeating the current measurement on these prefixes gives the same values as reading the full books. A change later in a book cannot earn credit here.

On 53 trials all 24 prefixes match those of the corresponding control and the joint test passes. In the **67 trials with a changed panel, 27 still give the full sequence and 26 pass jointly**. Those 26 all retain U's own prefix. These are the rim sites and arms where another reader's prefix changed while all predictions held.

| Extra grant at | Successful arms with a changed panel |
|---|---|
| 64776, 64870 | All four |
| 64890, 65212 | Neither, A, both |
| 62102, 64888, 65208 | Neither, both |
| 64842 | Neither, A |
| 64844 | A, both |
| 62106, 63116 | Neither |

## Replay

Run `python3 -IBS read.py` here. The [reader](read.py) verifies hashes, internal directed counts and cyclic issues. Its `joined()` result maps (rim worker, arm index) to the rim net, twelve pairs, changed panel addresses and timing result. Arms 0 to 3 follow the table. [All 166 free books through clearance](runs.json.gz) are retained in each arm. Each archive row holds the grant site, ordered station addresses and four lists of hexadecimal books in that order.

With the project's Python and native controller run `python -IB acquire.py` to repeat [acquisition](acquire.py) and require byte equality after decompression. Preparation copies, price probes and post-clearance restoration are separate from the measured free release.

[Can another phase reading recover the misses?](PHASE.md) The local payer bits survive more of the budget changes. Two identical five-mark histories nevertheless require opposite phases on the same release.
