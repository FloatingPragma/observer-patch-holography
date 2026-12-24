# Hinge with local service and delayed deliveries

[Hinge](README.md) · [Protocol](local_protocol.py) · [Tests](test_local_protocol.py) · [Packet detector](REVERSALS.md) · [OPH-01](../../candidate_laws/REQUIREMENTS.md#L35)

**A cell can start sending while distant corners await repair.** Once its three corners have decided, no later decision can change its signs or its count. It may have to wait for a neighbour before sending again.

Fix a screen, a feasible vote target, an opening, a rooted corner tree and a finite number $H$ of triplets per cell. **Every fair execution gives each cell the same signs, count and sequence of words from each neighbour as [the array calculation](law.py).** This includes any root and any neighbour ranking used to build the tree, held fixed across the executions being compared. The observer counts arrivals separately on each side. The order in which different sides deliver can vary.

## What runs locally

The setup takes the screen and initial signs as inputs. It builds the tree with `law.tree` and checks the inputs across the screen. Services use the resulting local incidence lists. Each call below is atomic. A call that cannot proceed leaves the registers unchanged.

| Service | Reads and writes |
|---|---|
| `commit(c)` | Wait for all children of corner $c$. Read the five or six signs in its ring and multiply them. If the product misses the target, reverse the link to the parent at both cells and add one to both counts. Record the vote read, including a vote that needs no change. |
| `send(h)` | Wait for the three corners of cell $h$. Start with three copies of its count. For each later send consume the oldest delivered word from each neighbour together. Return the signed response to each neighbour and stop after $H$ sends. |
| `deliver(h,k)` | After the same local release, deliver the oldest unseen word on incoming side $k$ to $h$. Record it on that side's journal. |

Each direction has a first-in, first-out queue. Delays and choices between queues are free. Loss, duplication and overtaking within a queue are excluded. The packet calculation uses integer arithmetic. It never reads the journal to generate a reply. Two queue slots suffice per direction. The journals and integer sizes have separate storage costs.

## 1 · Settlement and agreement

Let $v_c$ and $g_c$ be the opening vote and target at corner $c$. Each link contributes two opposite signs to the ring products. Thus the product of all targets must equal $(-1)^E$, where $E$ is the number of links. This condition also suffices. For a nonroot corner $c$ the bit recording whether its parent link reverses is

$$
b_c=\bigoplus_{a\text{ in the subtree of }c}[v_a\ne g_a].
$$

Indeed, the children pass their reversals to $c$ by switching one of its signs each. Their votes stay fixed after they decide. Induction from the leaves gives the formula and leaves the root correct by the product condition. This explains the [array implementation](law.py). The local protocol reads each current ring directly.

Here are the [four repair premises](../../../paper/reality_as_consensus_protocol.tex#L218-L243) on reachable settlement registers. The registers hold the paired signs, counts and the decision at each corner. A pending decision is distinct from confirmation. The scheduler's trace is outside these registers.

* **R1.** The number of pending corners drops by one at every commit.
* **R2.** Distinct ready corners are incomparable in the tree. Neither changes the other's vote. Their writable links differ, and increments at a shared cell add in either order. Each stays ready and the two orders join in one step from either successor.
* **R3.** For each link compare the two signs in one orientation. For each cell incident to a corner compare the supplied target with the ring's confirmed product, using a separate pending symbol before confirmation. Every commit makes its comparison final. If a comparison is pending, a deepest pending corner can commit. Thus no commit is possible exactly when every such page agrees.
* **R4.** Tree, targets and signs outside the tree are preserved. Both ends keep their common orientation convention. Committed decisions and any earlier journal entries stay fixed.

There is also a statement about votes alone. Hide confirmations and take a step to be the next reversal, after any needed confirmations. If any votes miss, some deepest missed corner is a nonroot. Its descendants can confirm without changes, then it can reverse. If all votes match, confirmations alone finish. Thus agreement of **votes** is equivalent to the absence of a possible reversal. The sum of depths of missed corners decreases strictly at each reversal, even when the parent becomes wrong. Confirmation work can be pending on an opening with perfect votes.

## 2a · Why a late neighbour gives the same words

Write $s_i$ for the number of sends at cell $i$. A cell about to send word $t+1$ has received word $t$ from every neighbour, with the first send using only its own count. Hence each neighbour has sent at least $t$ times and consumed at least $\max(0,t-1)$ words from this cell. Just after this send at most two words on that direction await consumption, including words in transit. The test delays both deliveries until both slots are occupied.

For the first send the settled count and signs fix every response. If the first $t$ sends match the array calculation, queue order supplies the identical $t$th inputs for send $t+1$. Thus the same [single-word reversal detector](REVERSALS.md) works at arrivals 4 and 8 regardless of delay.

This also gives confluence when the two phases overlap. A commit cannot change any released cell's count or signs. A delivery exposes the next unseen word. A send consumes only delivered heads and appends only at tails. If two distinct services are enabled together, each can therefore run after the other with the same result. This includes consuming a delivered head while its neighbour appends the next word. The two-slot bound holds in both orders. A completed run keeps the final delivered triplet at each cell when $H>0$.

**Progress and fairness.** A finite run is complete when no call can change a register. For an unbounded sequence of attempts assume [weak fairness](../../../paper/reality_as_consensus_protocol.tex#L426-L445) for every individual service, including each delivery direction. Any service that stays enabled must be attempted. If $C$ corners are pending, $N$ is the number of cells and $a_{ik}$ counts deliveries, the remaining work is

$$
C + \sum_i (H-s_i) + \sum_{i,k}(H-a_{ik}).
$$

Every successful call lowers this by one. Once the corners have committed, any unseen queued word can be delivered. Otherwise, if some cell has fewer than $H$ sends, a cell with minimum send count can send. All its neighbours have supplied the required words. At $H$ sends everywhere, any missing delivery is enabled. Thus a constant unfinished tail contradicts fairness. The driver `run()` visits every service once per sweep and stops after an idle sweep. Its stop check covers the whole screen. Offering only the root can stall forever.

## 2b · Which comparisons are shared

Match a delivery by sender, receiver and positive ordinal on that direction. Each has one send and one value. Keep child before parent, a cell's three commits before its packet services, successive sends at that cell in order, send before delivery, deliveries in order per direction and all three deliveries at $t$ before send $t+1$. Every actual trace respects these dependencies. This rules out cycles. Their transitive closure gives the least shared order. Raw arrival order between different neighbours is extra information in a particular execution.

Holding settled signs fixed, a word at ordinal $t$ depends on starting counts within at most $t$ contacts by induction. The tests change one opening sign pair, settle to identical signs and check that all packet differences lie within that reach. Settlement itself can gather information from a whole subtree. The bound concerns word values at a given ordinal. A scheduler using remote information to choose service times can reveal it through delays. No physical duration is inferred.

## Proof links and checks

These are mathematical applications of the stated Lean hypotheses. The implementation and tests are in Python.

* [Termination and local joining](../../../Lean/ObserverPatchHolography/AbstractRewriting.lean#L33-L56) give [unique normal forms](../../../Lean/ObserverPatchHolography/AbstractRewriting.lean#L97-L100) on the committed settlement registers by R1 and R2.
* [Ranked attempts](../../../Lean/ObserverPatchHolography/Execution/RankedAttemptCapacity.lean#L15-L20) use the displayed rank and the three kinds of attempts. A sweep has $M$ services, one per corner plus $4N$. From an unsettled configuration any $M$ consecutive attempts of this cyclic driver include a change. This supplies [bounded waste](../../../Lean/ObserverPatchHolography/Execution/RankedAttemptCapacity.lean#L70-L96) with bound $M-1$. General weak fairness gives no delay bound. The [carrier theorem](../../../Lean/ObserverPatchHolography/Execution/AdaptiveRunStratification.lean#L218-L248) uses [single-site repair](../../../Lean/ObserverPatchHolography/Primitives.lean#L310-L318). The proof above handles the two-end write directly.
* Each send projects to [a legal version increment](../../../Lean/Geometry/RepairEventJournal.lean#L408-L416) since every neighbour has sent at least as often as the sender before the increment. [Version uniqueness](../../../Lean/Geometry/RepairEventJournal.lean#L445-L450) and [the horizon criterion](../../../Lean/Geometry/RepairEventJournal.lean#L472-L487) concern the version vector. The delivery argument excludes a queue deadlock and the word induction fixes the contents. [Least shared order](../../../Lean/EventAlgebra/ObserverProtocol.lean#L111-L132) applies to the stated dependencies. Copying all first readings into [pooled journals](../../../Lean/Geometry/PatchObserver.lean#L58-L65) requires a further delivery rule.

The [tests](test_local_protocol.py) compare two shuffled schedules with the array rule for eight triplets on Levels 0 through 3. They cover the literal target, the flat control and a mixed feasible target with a different root and ranking. Changing the tree can change the result. On Level 0 with opening seed 321, cell 0 receives fourth word −147 on side 0 with root 0, 45 with root 1 and −429 with root 0 and reversed ranking.

```sh
python -m pytest -q model/archived_laws/hinge/test_local_protocol.py
```
