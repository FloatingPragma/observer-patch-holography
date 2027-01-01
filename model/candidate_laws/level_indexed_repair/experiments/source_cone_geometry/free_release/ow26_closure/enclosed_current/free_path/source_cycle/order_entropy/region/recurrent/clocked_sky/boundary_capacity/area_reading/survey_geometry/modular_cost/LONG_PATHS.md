# What the longest payment adds to the price

**2a and 2b.** Pool the 51 numbered paths on the reversed four-home aperture. Hold the work matrix by buyer, the count of each buyer at each numbered outlet and even the count of **every path of length at most two**. A change in the number of eight-issue paths still gives a first-order entropy signal. In one test the only change to the four cyclic books is a shift of 65's own origin. In another, the complete distributions of the individual books stay fixed with known origins.

The missing price is $\ln 2$ per unit of probability on the eight-issue paths. It follows from the [reference path counts](PATHS.md). If work by outlet is held as well as work by buyer, the longest-path frequency is already fixed. Changing only the remaining buyer and outlet associations cannot give the same effect.

[Exact proof checks and replay](long_paths.py) · [Seven native banks](long_paths.json.gz)

## One scalar left after the short paths

Use Level 2, seed 2026, reversed priority and the warm-up and single cleared grants of [the path experiment](PATHS.md). The balanced frequency of path $p$ on the combined list is $q_p=m_p/216$. Use Shannon entropy $H$ in nats. Compare distributions normalized over the whole list. Write $x,y$ for the fractions of paths with at most two and exactly eight issues respectively. At balance $x=135/216$ and $y=3/216$. Let $s_p$ be the signed turn count on a path.

Keep the following readings at their balanced values per grant.

* The numbers of issues at each home for each buyer, divided by the total number of grants.
* The numbers of singleton grants at the first and second collector outlets, separately. A leaf reads an issue to collection without a preceding receipt.
* At 0, the number of receipts followed by an issue back to that same leaf.

Then for any new distribution $p$ on the 51 paths, using $\Delta$ for change from balance,
$$
 \Delta H+\ln(3/2)\left(\Delta x+\tfrac12\Delta\langle s\rangle\right)
 +\ln2\,\Delta y=-D(p\Vert q).
$$
The signed-turn term is the earlier $3\sqrt3\ln(3/2)$ times the change of mean signed sweep. The other terms are frequencies of path lengths. They have no assigned interpretation as a physical area.

**Proof.** On an individual path use $X,Y$ for the two length indicators. Let $a,z$ mark singleton first and second outlets, $b$ a grant at 0, $n$ the number of issues at 0, $k=bn$ and $r$ the number of issues at the buyer if that buyer is a leaf, zero otherwise. Let $u$ count immediate returns through 0 to the leaf that just paid it. With $s$ the signed turn count, the reference multiplicity satisfies
$$
\begin{aligned}
 m^2&=2^i3^j7^{2z},\\
 i&=6a+2z+5b-2X-s+n+u-2k+2Y,\\
 j&=2-4a-4z-b+2X+s-3n-u+2k+2r .
\end{aligned}
$$
The reader verifies this integer identity on all 51 paths. Alternating centre and leaf issues gives $b=1+2n-W$ for length $W$. Thus the work table fixes the means of $b,n,k,r$. Take logs and sum against $p-q$. The held readings remove all terms except $X,s,Y$. The identity follows from $\Delta H+D=-\sum (p-q)\ln q$.

For the reverse test, let $v$ be the number of issues by the terminal leaf on the path. On the same 51 paths
$$
 Y=v-r-b.
$$
For a leaf grant the terminal and buyer counts agree. For a grant at 0 the terminal leaf issues once, except on the eight-issue tour when it issues twice. Thus the diagonal terminal contributions in work by outlet, summed across the two outlets of each leaf, fix $\langle v\rangle$. Together with work by buyer they fix $y$. In particular at held $x$ and mean sweep the entropy can only fall by the relative entropy, regardless of buyer by outlet.

## Six changed paths and a minimal test

In the following change the common buyer is 0. The last issue goes to collection. The count change is per 216 grants, with amplitude $d$.

| Issuing homes | Outlet | Turns | Balanced count | Change |
|---|---|---:|---:|---:|
| 0,33,0,7,0,65 | second at 65 | 2 | 1 | $+d$ |
| 0,7,0,65,0,33 | second at 33 | 2 | 1 | $+d$ |
| 0,65,0,33 | first at 33 | 1 | 2 | $+d$ |
| 0,65,0,33 | second at 33 | 1 | 2 | $-d$ |
| 0,7,0,65 | second at 65 | 1 | 2 | $-d$ |
| 0,33,0,7,0,65,0,33 | first at 33 | 3 | 1 | $-d$ |

The buyer totals at each outlet and the issues per home and buyer agree. The mean signed sweep agrees on the pooled list. Individual outlet sweeps can move. Every path of length at most two and every path starting at a leaf stays fixed separately. Only work by numbered outlet changes among the three tables of [the path law](PATHS.md). Here $\Delta y=-d/216$, so $\Delta H+D=d\ln2/216$.

**Why six bins are necessary.** Only paths from 0 can change $y$. At fixed singleton counts and $x$, the number of two-issue paths from 0 is fixed. If only two numbered outlets changed for that buyer, there would be six candidate bins, three at each outlet. On each of the 15 outlet pairs the reader checks that the eight-issue indicator lies in the rational span of the two outlet indicators, four issue counts and two-issue indicator restricted to the six bins. Therefore at least three numbered outlets must change for this buyer. Each needs at least two changed bins because the buyer count there stays fixed.

## How the leaves read the amplitude

Use the following four triples of grants.

| Bits | Buyers |
|---|---|
| 00 | 0,7,65 |
| 01 | 65,0,7 |
| 10 | 7,0,65 |
| 11 | 7,65,0 |

At either opening $T=0222$ or $S=1212$ in home order 0,7,33,65 the end opening is independent of the two bits. In the first case it is 1111 and in the second 1121. Use four triples, at $T,S,T,S$. Given bits $a,b$, choose their indices in order
$$
 (a,1-b),\quad (a,b),\quad (1-a,b),\quad (1-a,1-b).
$$
Reach the first opening from 0000 by $0,0,7,33,65$. Connect the triples with $7,65$ then $0,0$ then $65,7$. Complete the 23-grant prefix for $a=b=0$ to a balanced Euler tour and keep the same suffix for every choice. Write $B_{ab}$ for these four 216-grant blocks. Both diagonal blocks are balanced and either off-diagonal block gives the displayed change with $d=1$.

Only $a$ affects the books of 0 and 7, only $b$ affects 65's book and neither affects 33. In the block's third issue at 7, a directly funded payment gives $a=1$. In the third issue at 65, a payment following a receipt gives $b=1$. The leaves need a common block index. After that they use only local issue ordinals. The frequency of unequal bits gives $d$.

**A single cyclic history.** Compare $B_{11}$ followed by twelve copies of $B_{00}$ with the same sequence after changing the first two blocks to $B_{10},B_{01}$. At 65 alone the book rotates by 108 issues or 54 receipts. Every other book agrees entry by entry. The changed fraction $d=2/13$ raises the entropy strictly. The two products in the derivative
$$
 H'(d)=\frac1{216}\ln\frac{(2-d)^2(1-d)}{(1+d)^2(2+d)}
$$
still satisfy $24^2\cdot11>15^2\cdot28$ after clearing denominators there. The reader checks the finite increase independently by comparing the products of $n^n$ over all observed counts.

**Both signs with fixed origins.** Use two prefixes, joining the last triple to the next $T$ by $0,0$ instead of repeating the five-grant lead. Complete the 43-grant prefix for indices 00 then 01 to a balanced 648-grant tour. For each prefix draw $a$ independently and fairly. At balance set $b=a$ for the first prefix and $b=1-a$ for the second. The positive control uses $b=1-a$ in both, the negative uses $b=a$ in both. Use a common suffix throughout. Each of the four equally weighted branches for each control has the indicated signed change once in 648 grants.

The vector of both $a$ bits stays uniform, as does the vector of both $b$ bits. Hence the complete book distribution seen by 0,7,33 jointly is identical in all three preparations, as is the distribution seen by 33,65 jointly. These are comparisons on separate copies with matched branch starts. The laboratory retains the schedule. Mix the balanced preparation with fraction $|t|$ of the corresponding signed control and pool the observations. The entropy derivative at $t=0$ is **$\ln2/648$**, while all those book distributions and both buyer tables stay fixed.

Run `python3 -IBS long_paths.py`. The seven native banks contain four blocks, the two 13-block words, and all twelve branches of the two-sided control. Each schedule runs twice after warm-up. The reader recovers signed paths by matching tickets, then checks the assigned orders, grants and laboratory cuts. Run `python3 -IB long_paths.py --acquire` to repeat the acquisition. The test concerns an entropy and a signed work calibration of measured paths. It leaves open how the law selects a physical volume constraint or gravitational response.
