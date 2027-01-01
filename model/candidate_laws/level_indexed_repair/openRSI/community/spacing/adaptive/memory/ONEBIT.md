# One retained bit without a round number

**2a · [Source and sign rule](../../README.md) · [Feedback comparison](../README.md) · [Exhaustive check](onebit.cpp)**

Can the laboratory produce the independent positive-L Z signs at observer 0 with a fixed controller? Give it one bit of memory before each reading. When the live sign arrives, the old bit and that sign determine both a positive wait in receipts from 7 and the next bit. The transition and wait tables stay the same at every use. No round number, past wait, new draw, starting mark or elapsed total is available. A countdown delivers the next reading and is then empty. Every starting mark is counted.

**Three signs are possible. Four are impossible.** Toggle the bit after every sign and wait 303 and then 305 receipts. The [fixed comparison](../../README.md) already verifies the exact three-sign table on all four original books. If the controller can use only the current sign and no retained bit, two signs are possible by waiting one. Three fail by the repeated negative test below.

This bound allows redesign of every wait and arbitrarily long waits in the counter model. Giving the controller the round number changes the question. The [34-value bound](README.md) supplies that number and freezes the first seven measurements.

## Counting without testing each start separately

Only the phase modulo $M=131072$ matters. The phase increment per receipt is odd, so the controller may choose any increment, including zero by waiting a full period. Write $P(x),T(x,y),Q(x,y,z)$ for the numbers of phase starts with all positive signs after the indicated successive increments, including the initial reading. Thus $P$ counts two signs. Counts for the full 524,288-start experiment are four times the numbers used here.

For starting phase $2i+p$, with parity $p$, a reading at cumulative increment $u$ is positive if

$$
 (i+\lfloor(u+p)/2\rfloor)\bmod m \in[m/4,m/2),
 \qquad
 m=\begin{cases}128 & u+p\text{ even},\\65536 & u+p\text{ odd}.\end{cases}
$$

Intersect all arcs on each period. Since these are quarter arcs, a nonempty intersection is one arc. Count copies of the short arc inside the long one by subtracting two prefix sums. The reader adds the counts from the two starting parities.

For odd $x$, $P(x)=8192$. For any $x,y$ with $x$ odd there is exactly one pair of like parity among the three tests. Its increment is $v=y$ for even $y$ and $v=x+y$ for odd $y$. Then

$$
 |T(x,y)-P(v)/4|\le24.
$$

When the repeated parity tests the short interval, the other test covers exactly 128 full short periods. When it tests the long interval, the other test occupies 32 of 128 residues. A remainder arc of length $r<128$ intersects the 32 in between $\max(0,r-96)$ and $\min(32,r)$ points. Its discrepancy from $r/4$ is at most 24. This accounts for carries at both ends.

## All controllers that might work

Name the initial memory value 0. A first gap $x$ after either sign must have $P(x)=8192$. The program tries all 131,072 increments. None satisfying this equation give the count 18,432 for the word `--+` with the same two gaps. Of those giving 2,048 for `+++`, none give 512 for `++++` with the same third gap.

Consequently a successful four-sign controller would have to move to memory 1 after either first sign. Otherwise repeated occurrences of that sign keep using the same gap. This accounts for every possibility at memory 0. Denote the wait table in phase increments by

| Old bit | Live positive | Live negative |
|---|---:|---:|
| 0 | $a$ | $d$ |
| 1 | $b$ | $c$ |

At memory 1 let the next bit be $k$ after a positive and $l$ after a negative. Two short lists suffice.

* Keep $(a,b,k)$ when `+++` and `++++` both have their target counts. For odd $a$, the like-parity pair must have $|P(v)-8192|\le96$ by the discrepancy bound. For even $a$, try every $b$.
* Keep $(d,c,l)$ when `--+` and `---+` both have their target counts. For odd $d$ the first of these counts equals $32768-8192-P(v)+T(d,c)$. The bound therefore gives $|P(v)-8192|\le32$. For even $d$, try every $c$.

There are 444,812 positive records and 12,068 negative records. The program verifies that every surviving $a$ is odd and that even $c$ always has odd $d$.

## Joining the lists

For odd $c$, the word `+-+` requires $P(a+c)-T(a,c)=6144$. Thus $|P(a+c)-8192|\le32$. For even $c$ and odd $b$, the word `-++` requires $P(b)-T(d,b)=6144$. Thus $|P(d+b)-8192|\le96$. For even $c,b$ try all combinations. These filters exclude no successful controller.

On every remaining combination apply inclusion and exclusion to the words `-++`, `-+++`, `+-+`, `++-+`, `-+-+`, `+-++` in order. For a word with $r$ negatives and length $j$ the required phase count is $M\cdot 3^r/4^j$. Use the gaps prescribed by that word throughout each count, even when dropping a sign constraint during inclusion and exclusion. After the first five comparisons 9,344 candidates remain. The sixth leaves none.

Run `c++ -O3 -std=c++17 onebit.cpp -o onebit && ./onebit` with assertions enabled. The exclusion is an integer calculation on the published counter. It makes no assumption about a physical channel delivering the live sign in time.
