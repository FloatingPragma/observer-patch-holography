# The next answer after a best first tick

**2a · PC-005056 and OW-03 calibration · Level 202, seed 1486.** Observer 19 records two consecutive 1s. An autonomous two-state device optimized for the entire record through the first 1 assigns the next 1 a probability of **at most one tenth**. A choice that attains the maximum for that next bit gives zero probability to the observed third tick. This is a consequence of equality in the [two-state theorem](EQUALITY.md).

## The record

On the [same 704 settings](../first_tick/BOOK.md) use the first 101 receipts from 8. On 19's own book write one bit per intervening gap. One outgoing triple gives 1, two give 0. For shift s put $i=20+2s$. The only ones occur at
$$
 i,\quad i+1,\quad i+19,\quad d,\quad e.
$$
Here i is even, $20\le i\le42$ and d is odd. Of 704 settings, e is even on 128 and odd on 576. The [reader](clock.py) checks all 14 distinct words. These deterministic settings do not supply independent repetitions or an outcome distribution.

## Fix the predictor through the first 1

Provide the shift and allow the device to maximize the probability of $0^{i-1}1$. After starting it receives just one identical request at each use. By [the tick equality argument](EQUALITY.md#extensions-that-cost-nothing), start in H. Write $p=2/i$ and $q=1-p$. H emits 0 and moves to L. L emits 0 and goes to H with probability q. It emits 1 with probability p, going to H with conditional probability t and otherwise returning to L. The choice of t is the only remaining freedom, and it must stay fixed. The first tick has probability $p q^{i/2-1}$ at the requested position.

After any tick the next one at an **even** distance $2a$ requires the H reset and has probability $t p q^{a-1}$ including all intervening zeros. At an **odd** distance $2a+1$ the corresponding probability is $(1-t)p q^a$. Thus the next bit is 1 with probability $(1-t)p\le1/10$. The observed distances 1 and 18 together cost $t(1-t)p^2 q^8$. They preclude either certain reset. The best choice for those two distances is $t=1/2$. Including the distance to the fourth tick changes the best choice to $2/3$ because $t^2(1-t)$ replaces $t(1-t)$.

## Keep the entire book

The exact probability for a specified 100-bit word in this archive is
$$
 p^5 q^{45}
 \begin{cases}
 q t^2(1-t)^2,&e\text{ even},\\
 t^3(1-t)(q+pt),&e\text{ odd}.
 \end{cases}
$$
Indeed after the last tick, $2a$ more zeros cost $q^a$ from either state, while $2a+1$ cost $q^a(q+pt)$. Multiply by the five tick factors. For even e the unique maximum uses $t=1/2$. For odd e it uses the unique root in $(3/4,1)$ of $3q+4(p-q)t-5pt^2=0$, by differentiation and $q>p$.

Two pairs show what a common transition rule cannot do. Keep p fixed by the first tick. Each row below has **64 settings on each side**. On the left, t must exceed $3/4$ to be optimal. On the right it must equal $1/2$.

| First tick i | Fourth and fifth, odd finish | Fourth and fifth, even finish |
|---:|---|---|
| 26 | 49, 61 | 55, 62 |
| 42 | 65, 77 | 71, 78 |

Allowing different initial distributions cannot restore simultaneous optimality. The required initial state H for the even first tick is unique. Even across the two rows, the common device would need two different values of p to optimize the two initial ticks.

These maxima require a device already optimal through the first tick. A predictor chosen for the whole record can trade away some initial success, and an observer receiving actual payments can use their contents. The calculation tests a restriction on the predictor and supplies no independent period or energy for the repair process. Run **python3 -IBS clock.py** here.
