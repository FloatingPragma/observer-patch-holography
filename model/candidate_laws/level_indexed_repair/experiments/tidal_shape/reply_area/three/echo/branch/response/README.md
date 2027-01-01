# Observer 7 predicts the work survey

**2a and 2b · OPH-09 and OW-27.** Four different preparations give the same four free journals. After a series of single-unit grants, Y can predict how many turns all four observers will record in a later survey on fresh copies. Y needs only its own added entries, the fixed part of the instrument and an upper bound on the size of the variable branch. A single four-unit grant does not suffice.

[A later signal from the payer](signal/README.md) distinguishes openings that give equal work. The order of 18’s probe replies predicts changes at mark 64 or 137 on 8’s clock.

## The observers and the control

Start with the [matched 300-extra trial](../README.md) on the bounded Level 202 patch. P, A, X and Y are 8, 3, 0 and 7. Observer 18 has one door to Y, one to 9 and one towards the variable branch. That last door leads to the collector or to a chain of one, two or three workers, adding 35, then 56, then 83. Give each worker one resident. Only payer 19 or 21 starts with 300 extra units. Keep seed 1477 and both intake priorities. No grants until clearance.

For each payer and priority all four expanded journals agree across the four layouts. On a copy, give Y four units together. This [previous discriminator](../distinguish.py) separates the empty branch from the other three. On those three all four observers still see identical added payment words. Their work readings below differ.

## Two ways to predict the same response

On a fresh copy fund **Y alone**, one unit at a time. Let each grant clear before the next. On another copy do the same at **18 alone**. The laboratory supplies this separation. No elapsed time or common clock enters. One surplus unit can be followed until exit. After an issue down a branch with just one connection to the reader, the next receipt on that grant, if any, tells the reader whether the unit returned.

* Observer 18 records one bit per payment down its variable door. Call the eventual return fraction $t$.
* Y records payments to 18. Count $g$ payments to 18 from just after one return through the next. In between, 18 makes one full turn, paying once through each door. Two payments go out the side doors. Each side reply saves one new payment from Y, so **$3-g$ is the sum of the two side reply bits**.
* The fixed side at 9 feeds two leaves, 20 and 2. The first return from 9 takes at most three inputs. Between successive returns, 9 visits each leaf once. Every three such visits to a leaf give exactly one reply. Thus the next three return gaps repeat with sum $9-1-1=7$. Skip the first three complete gaps measured at Y. From then on the fixed side contributes a repeating seven-bit word with three ones. Y tries all 35 placements of those ones, subtracts each from its sums and keeps all binary remainders.

Beyond the variable door there are at most three passive workers, each with three possible next doors. Between serial entries their choices determine the next reply and subsequent choices. Each trip terminates since a worker issuing forever would eventually send to every neighbour and hence back to 18 or to an exit. Among the first 28 successive configurations two coincide. The reply word therefore has an initial part of length $u$ and a cycle of length $v>0$ with $u+v\le27$.

[The reader](protocol.py) considers every such pair reproducing the observed prefix, for every surviving subtraction at Y. Starting at 27 symbols, stop when **all** fits give the same cycle mean. Keep their separate future predictions. No list of branch lengths, starting doors or candidate response fractions enters this step. In the longest example, one symbol before the stopping point at each reader, both $3/8$ and $8/21$ still fit this word test. These are alternatives under the period bound, without claiming both represent the tested physical openings.

| Added workers | Y gaps used after skip | Grants at Y | Bits used at 18 | Grants at 18 | Both infer $t$ |
|---|---:|---:|---:|---:|---:|
| None | 27 | 137 | 27 | 56 | 0 |
| 35 | 28 | 119 | 28 | 49 | 1/3 |
| 35, 56 | 32 | 132 | 30 | 52 | 3/8 |
| 35, 56, 83 | 42 | 168 | 45 | 77 | 8/21 |

Continue to 256 grants at Y and 128 at 18. Every surviving explanation at the cut predicts each remaining measured symbol. All 464 withheld Y gaps and 608 withheld bits at 18 agree. These are deterministic comparisons on related copies.

## Why this predicts all four purchases

For a passive branch returning its door positions, let $n$ be the number of units sent into it and $q_i$ the complete turns at worker $i$. With one link to the parent at worker $b$, conservation gives $3q_i-\sum_{j\sim i}q_j=n\,1_{i=b}$, summing only inside the branch. This system is invertible. Its quadratic form sums squared differences on internal links and squares at every missing link, including the parent connection. The parent receives $q_b$. Thus $q_b/n$ is independent of starting doors. The actual periodic part of the serial experiment returns all those doors, so its fraction $t$ transfers to any restoring purchase. The empty branch returns zero.

At any passive worker with child return fractions $r_i$, one turn costs $3-\sum_i r_i$ inputs from its parent and returns one. Eliminate off-route workers in that order.

* P’s side at the payer returns $1/3$. A has an exit.
* X’s side at 5 and the fixed side at 9 each have two leaves, giving $1/(3-2/3)=3/7$.
* Y’s side at 16 has one leaf, giving $3/8$. Its other side at 18 gives $1/(3-3/7-t)$.

For P, A, X, Y the four turn counts solve a tridiagonal system with adjacent entries $-1$ and diagonal

$$
\left(8/3,\quad 3,\quad 18/7,\quad 21/8-1/(18/7-t)\right).
$$

Use a unit input at each station in turn. Y derives the common denominator of the sixteen answers and predicts all counts at that purchase size. This amount is necessary for four restoring purchases at one shared size. Restoration is checked separately on every copy. Each purchase starts from the original cleared opening, before the serial grants.

| Added workers | Purchase | Squared work numerators on P–A, A–X, X–Y |
|---|---:|---|
| None | 5,894 | 3,279 · 3,541 · 3,669 |
| 35 | 29,778 | 16,573 · 17,935 · 18,703 |
| 35, 56 | 77,546 | 43,161 · 46,723 · 48,771 |
| 35, 56, 83 | 14,490 | 8,065 · 8,731 · 9,115 |

All 256 turn counts match. Each numerator is the sum of two self responses less twice their common response. Divide by the purchase to obtain squared work length. This predicts a **paid** response from serial probe records. It leaves the transfer to free flight, handling delay and physical time open.

Run `python3 -IBS read.py` to [replay](read.py) the [books](books.json.gz). Run `python3 -IB acquire.py` with NumPy and a C compiler to [repeat the acquisitions](acquire.py) under both service traversals.
