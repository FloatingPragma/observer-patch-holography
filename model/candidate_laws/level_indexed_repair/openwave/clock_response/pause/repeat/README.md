# How much does it cost to read a response and keep it?

**2a and 2b · 1 January 2027 · bounded Level 202.** On each of two placements P can tell which of eight responses was prepared and leave it available for a second reading. A fixed sequence needs **eight** grants in the worst case. Choosing the recipient after each answer lowers this to **six**. If the next reading need not be preserved, **five** suffice with feedback. These are minima for one specified detector and one-unit commands, measured in grants to the branch.

[Plan and decision table](PLAN.md) · [Measured records](repeat.json.gz) · [Exact check](check.py) · [Native acquisition](acquire.py)

## What P actually sees

Start on copies at the [same identified X return](../README.md) in each of the 32 histories. Keep the nine preparations with zero to two grants each at S and X. Pause for zero or seven receipts from H. P knows the placement. The reader receives no earlier entries, price, command history from preparation or private record at S or X. P stays closed as a payer.

For one query give a single unit to S or X. Let X and S spend any excess, then allow H to pay its usual three doors. P records a **one** if S paid before this new receipt from H and a **zero** otherwise. No other station can pay P on this apparatus. The interval begins after the previous delimiter or at the start of the test. The controller chooses which station gets the next grant using only these delivered bits. It supplies the permissions and waits for clearance, with no elapsed duration assigned to controller visits. H pays its own three issues per delimiter separately. Six branch grants therefore use eighteen further H issues. No common cost in physical energy is assumed.

Compare three first readings and then use the **same eight further S grants** on the continuing copy in every case. Between queries the pair spends all its excess. This differs from sending a train with a deposit still pending. The held comparison is the response to the eight further grants.

| First reader | Trials | Grants in the first reading | Second reading |
|---|---:|---:|---|
| Uses earlier P bits | 160 | 4 | Same position |
| Uses earlier P bits | 416 | 6 | Same position |
| Fixed S sequence | 576 | 8 | Same position |
| Short S control | 576 | 7 | One position earlier, modulo eight |

For example both placements start by querying S twice. If both answers are zero, send the next two grants to X. A last pair of 01 and a last pair of 10 identify different starting positions. At placement A the complete answers 0001 and 0010 identify positions zero and three. At B they identify seven and two. The [table](PLAN.md) specifies every decision. Both frontier orders reproduce the same 1,728 interventions. The nine preparations represent eight positions with one duplication. Counts in the table are exact totals on that panel.

## Why the minima hold

At this cut S next faces X, and X next faces its door 2. Number S's doors relative to its X door. In that order S pays X, collector, P on A and X, P, collector on B. X pays collector, S, collector in printed order on both. A single new unit follows these doors until paid to P or collected. The longest such trip needs no more than the four X and S opportunities in each query.

After zero through seven S grants, with settlement after each, the ready pairs in order are

```text
(0,2) (1,0) (2,0) (0,0) (1,1) (2,1) (0,1) (2,2)
```

A grant to S advances one position. A grant to X advances three. The [checker](check.py) follows both choices at every position. It also checks the full records from preparation, including grants given together. The eight-S responses distinguish all eight positions. Thus the positions have different observable futures. Restoring the position restores the response for **every** subsequent string of settled queries, by induction. The actual books have grown. No erasure of those books or conservation of other untested readings is claimed.

A word with $s$ S grants and $x$ X grants restores a position precisely when $s+3x=0$ modulo eight. For positive lengths at most eight only 4, 6 and 8 can do this. Among all fixed words of each length that restore, the largest numbers of distinct answers are respectively 4, 6 and 8. A fixed word of six cannot identify every position.

For feedback, at each decision keep the set of possible initial positions and the accumulated shift. A command splits the set according to P's bit at the shifted positions. Every nonempty child must be solvable with one fewer grant. Stopping requires a single remaining candidate and, for return, shift zero. This recursion is necessary by inspection of the first command of any strategy and sufficient by joining the two child strategies. It includes early stopping. It gives five without return and six with return, independently on each placement. A random strategy cannot improve a guaranteed worst-case limit on this finite panel, since any strategy certain to pass for every position has a common choice of randomness that passes all eight.

## What this means for a clock

The receipt record can preserve information that costs work to recover even though the undisturbed pair has no spare grant for P. Feedback makes the measurement cheaper. The measured phase does not advance while these stations have no input. The query supplies work and changes the response along the way. A self-starting oscillation, rest energy and a proper duration remain open.

Run `python3 -IBS check.py` here to reconstruct the purchase-free queries, every reply and the minima. With Python 3.10 or later, NumPy and a C11 compiler available as `cc`, run `python3 -IBu acquire.py` to replay the [mounted cuts](../acquire.py) in both orders and compare the new pages byte for byte.
