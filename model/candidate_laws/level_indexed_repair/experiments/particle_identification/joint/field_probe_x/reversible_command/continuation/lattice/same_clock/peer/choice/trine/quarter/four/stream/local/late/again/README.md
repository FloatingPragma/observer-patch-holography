# Ask both questions in one continuing history

**2a and 2b · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=repeat-replies) · [Plan](PLAN.md) · [Books](records.json.gz) · [Check](check.py)**

The [late grant](../README.md) at 8 or 10 produced the same reference response at 0. A second question on a separate copy revealed its site. Here 0 keeps its whole book and asks again. There are two ways to proceed.

## Three extra units at 0

On B and C take the seven entries of the reference question, two units then one. Immediately after entry seven add three units at 0. Read entry twelve. The answer is the **opposite direction** to entry five of the other question on a separate copy.

| Preparation | Late site | Entry twelve here | Entry five on one then two |
|---|---:|---|---|
| B | 8 | Receive | Pay |
| B | 10 | Pay | Receive |
| C | 8 | Pay | Receive |
| C | 10 | Receive | Pay |

Both priorities and both traversals agree. This lets 0 reconstruct the alternative direction from a single experiment. On C, one extra unit gives just one issue. Supplying two together or the second right after that issue gives the same complete reply and peer reports across sites. Those are all policies for two extra units started immediately and triggered only by subsequent entries at 0. Three suffice on both preparations. On A, four extra at entry twenty similarly predict the opposite of entry sixteen of the five-then-three question. There is no signal of clearance between these grants.

The same entry-twelve test works if the original last unit follows entry two. [Silent delays](../WAITS.md#a-late-choice-that-survives-the-same-challenge) can make different histories agree at seven on this earlier cut. The later reading survives every tested wait.

## The full alternative reply

To read **all** the alternative entries, use a laboratory supplying grants at other stations and waiting for clearance between them. Ask the first question, pay 22 more units, ask the second, pay 22 more and repeat the first. Also start with the second. Keep all original records. On both orders the new signed payment words at all 22 workers agree exactly with their separate trials. Every intervening block advances the receipt clocks as follows.

| Preparation | Question cost | Additional units | Receipts at 0 | Receipts at 5 |
|---|---:|---:|---:|---:|
| B or C | 3 | 22 | 5 | 5 |
| A | 8 | 22 | 9 | 8 |

On this tree each question starts with the same routing and balances. The dates that 0 hears from 5 advance by the listed amount, including old reports carried forward before the next direct reply. The four active direct and acknowledgment registers at the new start translate by the same two advances. The snapshots already frozen at 200 stay fixed.

**Control.** The [schedule](turns.py) pays 5 first. It pays 0 next on C or last on A and B. Interchange these positions for 0. All payment words of the next question still agree but the acknowledgment of 0’s earlier credit at the new start misses by one. It is one higher on C and one lower on A and B. Equal payment words alone do not guarantee identical interpretations of old dates.

## Why the routing returns

Consider any finite connected working graph with three doors per worker, reciprocal internal contacts, access to collection and one resident at each worker after clearance. Assume every worker has issued. The last issue from each worker either exits or points to a worker that must have paid later. The arrows therefore have no internal cycle.

Let $A$ count working contacts, $L=3I-A$, and let $x$ assign nonnegative integer turns to each worker. If $g=Lx$ is nonnegative, supply $g_i$ units to worker $i$ in any order and clear. **Each worker makes exactly $3x_i$ issues.** A first worker exceeding that number would have received at most its budget plus the planned payments from all neighbours. It cannot have the surplus to make the extra issue. If some issues remain missing at clearance, each worker’s missing issues equal its missing incoming payments by balance. Summing shows no missing payment exits. At each worker with a missing suffix, that suffix includes the last door of its planned complete turns, which is its original last door. That arrow leads to another worker missing issues. Finiteness forces a cycle, a contradiction.

Thus the original routing is restored while the histories grow. If the question has spent $b$ at 0, choose $g\ge b e_0$ and supply the difference afterwards. Starting at zero, iterate

$$x_i\leftarrow\left\lceil\frac{b[i=0]+\sum_j A_{ij}x_j}{3}\right\rceil.$$

Each iterate is bounded above by every feasible integer vector. The increasing sequence stops since the measured graph has the explicit upper bound below. Its final vector minimizes the total units since $\sum g_i$ counts exit doors weighted by $x_i$. Conversely, restoring all cyclic doors requires full turns and the same balance equation. This proves that **22 additional units are minimal for full restoration** for each tested budget. It says nothing about the least price of a single inferred answer.

**Funding only at 0.** Give 7 weight 3,482,985 instead of zero in the [stream weights](../../../read.py). The [certificate](turns.py) checks $Lh=19{,}061{,}399e_0$ and $h_0=10{,}448{,}955$ is coprime to 19,061,399. The grounded matrix is invertible since the sum of squared differences on interior edges plus squares at exits vanishes only at zero. A grant at 0 restoring all doors therefore has to be a multiple of 19,061,399. The first multiple works. This large cost is proved and checked with grouped counts. Only the smaller distributed and local comparisons above were replayed entry by entry.

For any **finite menu** of fixed-budget questions at 0 that start from such a cleared bank, the same origin-only construction can restore the doors before the next question. With supplied clearance and blank labels it jointly realizes the ordinary signed replies when the question depends only on its own new payment word. It does not erase previous histories, restore arbitrary peer reports or cover a question requiring fresh unrecoverable memory. The tested registration result above uses the specific order of the distributed grants.

Run `python3 -IB check.py` to verify the archive and `python3 -IB acquire.py` to regenerate both traversals. The [four-preparation comparison](../pair/README.md) shows how much information can be read without restoring the routing.
