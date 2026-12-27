# How many units keep a nine-door wave exact?

**Universes · nine-door bench · 1 and 2a.** The [door experiment](https://github.com/muellerberndt/universes/commit/467e4ef29cc1f87fed406d5a6e632fd80ba9ee0d) balances signed offers. A local divisibility condition becomes more restrictive at each exchange on the two small graphs. The original nine-unit pulse balances exactly once. An explicit local refinement works for any finite horizon. This is a calculation on the bench, with no evidence attributed to the settled observers of a repair law. The final law remains open.

[Arithmetic and transfers](nine_doors.py) · [Independent checks](test_nine_doors.py) · [Whole units and the return detector](PULSE_RETURN.md)

## 1 · What a home can settle

Let $x_i$ be the nine incoming signed amounts and $X$ their sum. Each outgoing offer $y_i$ starts at $x_i$. Transfer one unit from the larger combined amount $x_i+y_i$ to the smaller whenever they differ by at least two. The sum of combined amounts is $2X$. The sum of their squares strictly decreases at every move. If $9$ divides $X$, every order terminates at the same answer,

$$
y_i=2X/9-x_i.
$$

This reflection preserves both the sum and the sum of squares. Otherwise equal integer combined amounts are impossible. With initial input $(9,0,\ldots,0)$ the offers become $(-7,2,\ldots,2)$. Send three doors to each of three neighbours. The three totals received are $-3,6,6$. None allows the same exact repair in the original units.

**Local repair for a finite window.** Express the nine inputs with least common denominator $D$. Multiply the integer amounts by $9/\gcd(9,DX)$ and refine the unit by the same factor. Execute the same individual transfers. This is the least refinement keeping all these inputs and outputs integral, since the incoming sum in the new unit must be divisible by nine. The choice uses only the amounts that reached this home. The price is variable precision.

### Can a random order remove the need for smaller units?

With one incoming unit at door 0 exactly one legal move is possible once its destination is chosen. It leaves outgoing amount zero at door 0. The reflection requires $-7/9$. Randomizing the legal order cannot give even the right mean there.

There is a sharp cost for a broader rule. For integer inputs put $r=2X\bmod 9$ in the range 0 to 8. Any integer output having the correct mean in every component increases the expected sum of squares by at least $r(9-r)/9$. Indeed a random integer with mean of fractional part $f$ has variance at least $f(1-f)$. Apply nonnegativity of the product of its differences from the two adjacent integers. Here every component has $f=r/9$. Sum the variances and use the exact reflection's norm. Equality is possible if an additional operation distributes the $r$ larger combined amounts uniformly among all doors. It preserves the sum on each trial. For one unit the excess is $14/9$, even at the optimum. This excludes simultaneous unbiasedness and exact square conservation at fixed resolution for that input.

## 2a · What the next received totals must satisfy

Use an undirected trivalent graph with adjacency $A$. Each neighbour receives three doors. Routing permutes the packets and sends each triple back along the same side on the next exchange. Each home keeps the sum of its own arrivals. Let $X_t$ list these sums after $t$ exchanges. The index here counts completed exchanges in the prescribed bench. It carries no duration.

The outgoing sum toward one neighbour is $2X_t/3$ at that home minus the triple it received from that neighbour. Adding over neighbours gives

$$
X_{t+1}=2AX_t/3-X_{t-1}.
$$

With one incoming pulse at $j$ from $i$, take $X_{-1}=e_i$, $X_0=e_j$. The earlier entry just specifies the incoming side. Let $P_t=3^t X_t$ for $t\ge0$. Then

$$
P_0=e_j,\quad P_1=2Ae_j-3e_i,\quad P_{t+1}=2AP_t-9P_{t-1}\quad(t\ge1).
$$

Thus $P_t\equiv 2^tA^te_j\pmod3$. For an $n$ by $n$ matrix the kernels of consecutive powers over the field of three elements stabilize by $n$. Therefore one nonzero entry in column $j$ of $A^n$ modulo three proves that the reduced common denominator of the totals is **exactly** $3^t$ for every $t$. This argument works for every incoming side and door.

The [check](test_nine_doors.py) computes every column twice, by walk counts and repeated squaring on the complete [contact graphs](../../candidate_laws/janus/network.py). It borrows only the adjacency from the public atlas.

| Homes | Nonzero entries per column of $A^n$ modulo 3 | Number of origins |
| ---: | ---: | ---: |
| 20 | 6 | 20 |
| 80 | 46 | 60 |
| 80 | 54 | 20 |

In fixed units let the pulse amount be the positive integer $k$. For $T\ge1$ exact exchanges all incoming totals at $t=T-1$ must be multiples of nine. Hence **$3^{T+1}$ divides $k$**. Conversely this suffices at all earlier stages by the recurrence and the local divisibility condition. The smallest amounts for one to five exchanges are 9, 27, 81, 243 and 729. For a physical input normalized to one, the same count is the least common denominator needed across the packets through the last exchange. The number of digits grows linearly with the number of exchanges. The [test](test_nine_doors.py) follows the actual unit moves for five exchanges on both graphs, changes the tie order, and checks every home against the separate recurrence.

### A limit independent of sphere size

On any finite undirected trivalent graph, suppose all signed packets stay on one fixed grid and follow the exact reflection forever. The norm is fixed and the grid gives finitely many configurations. Reflection and routing are invertible, so the orbit is periodic. Each nonzero temporal Fourier component of the totals with root of unity $\zeta$ then lies in a spatial eigenspace with adjacency eigenvalue $\lambda=3(\zeta+\zeta^{-1})/2$.

Both $\lambda$ and $2\lambda/3$ are algebraic integers. The first is an eigenvalue of an integer matrix and the second is a sum of roots of unity. Thus $\lambda/3=2(2\lambda/3)-\lambda$ is also an algebraic integer. All its conjugates have magnitude at most one since every conjugate of $\lambda$ is an adjacency eigenvalue. If nonzero, its norm is a nonzero integer. Every conjugate must then have magnitude one. Reality gives $\lambda=\pm3$. Including zero leaves just $3,0,-3$ and the totals have period dividing four.

If each individual door is wired back to its partner, even the full packets have period dividing four on such an orbit. Subtract the packets at exchanges $t$ and $t+4$. The differences have zero totals for all $t$, and therefore evolve by negating and swapping partners. This returns the differences after two steps. A nonzero difference would then accumulate linearly at every fourth step and violate boundedness. The extra conclusion uses reciprocal wiring of individual doors.

The bound also leaves finite observation windows, changing the update, different wiring and variable precision open. No wave of the reference repair, clock calibration or gravitational inference follows from the bench.

~~~sh
python -B -m model.evaluation.universes.nine_doors
python -B -m pytest -q -W error model/evaluation/universes/test_nine_doors.py
~~~
