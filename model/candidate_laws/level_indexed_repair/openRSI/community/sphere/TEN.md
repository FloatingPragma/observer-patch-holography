# Which purchases give every pattern equal weight?

**2a and 2b · Complete Level 0 · [Finite certificate](registers.py) · [Measured last issues](schedule.json.gz) · [One-grant responses](README.md)**

From **any cleared start after the ordinary stock-four release**, ten fixed buyers can visit every one of the $92\,876\,046\,336\,000$ possible last-door patterns exactly once, one unit at a time. No nine fixed buyers suffice. Each pattern has its own ordinal, recoverable from the starting and current reports of the 38 workers. There is also a route to the same final pattern using at most 828 units on a copy. That route preserves the last doors. Its intervening reports, issue counts and elapsed times need not agree with the long route.

Give equal weight to the positions of one complete tour. This discharges the uniform-table premise of the [joint frequency calculation](README.md#what-makes-the-uniform-calculation-work) by construction. For instance 32 and 33 must have covariance $-(133/1620)^2$. The ordinary cold panel has **positive** covariance. The difference concerns a physical choice of which records enter the comparison. The operator supplies the funding schedule, the cleared cuts and the sampling rule. No change to the repair rule is needed for this experiment.

## A bit the original five sites cannot change

Ignore all but the following last issues. Each listed worker contributes one if its last door is among the indicated doors. Add the contributions modulo two.

| Last door | Workers |
|---|---|
| 1 | 1, 6, 7, 15, 28, 35 |
| 0 | 2, 3, 9, 12, 13, 23, 33 |
| 0 or 1 | 4, 10, 20, 21, 22, 24 |

Any further purchases restricted to the original marked sites 16, 0, 26, 36 and 14 leave this bit unchanged at clearance. Funding worker 1 once flips it. Marker propagation has no role in this test. The restriction here concerns **where grants are admitted**, which the experimenter controls.

The [reader](registers.py) checks all 32,768 cold starts. At each worker use the door preceding its first issue as the initial last door. The bit at clearance always equals the initial bit and is odd on 16,512 starts. For the separate *ideal* preparation with independent uniform first hands, the even probability exceeds the odd probability by exactly $3^{-19}$. Each one-door question gives expected sign $1/3$ and each two-door question $-1/3$. Six have the latter form. This small bias follows by multiplication under the stated independence premise. The finite seed panel has frequency increments $1/32768$ and cannot resolve it. Uniform rooted patterns have no such bias since one grant at 1 pairs the two parities.

## How a payment changes a shared reading

Assign integers $h_i$ modulo $m$ to the workers and zero to the collector. Require $3h_i$ to equal the sum of its three payees’ values modulo $m$. At a worker with payees $u,v,w$ on doors 0,1,2, report $h_i-h_u$, $h_w-h_i$ or zero respectively for its last door. Add these reports modulo $m$. Each payment from $i$ to $j$ changes the sum by $h_i-h_j$, since the doors are cyclic. The condition on $3h_i$ checks the middle step. From clearance to clearance one extra unit at $s$ therefore adds exactly $h_s$. All internal payments cancel in the sum. The same proof for the stock-four release gives an increment $3\sum_i h_i$.

With modulus two, one solution is one on workers 1,2,6,9,12,15,20,22,33,35 and zero elsewhere. This gives the bit above, with even increment on the stock-four release. There are $2^{10}$ solutions by elimination on the 38 contact rows. Requiring zero at nine selected buyers gives at most nine linear restrictions. Some nonzero solution remains. Its bit is nonconstant on accessible patterns since a purchase at any worker with value one flips it. Hence at most nine fixed buyers cannot visit every pattern starting from a single one, even if their order or the amount depends on earlier reports.

## Ten readings and a finite schedule

Use ten such sums modulo 6480, one per column in the following table.

| Index $j$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Buyer $s_j$ | 0 | 1 | 2 | 3 | 5 | 7 | 14 | 16 | 26 | 36 |
| Number $b_j$ of choices | 162 | 6 | 240 | 12 | 240 | 120 | 48 | 2 | 6 | 2 |
| Increment at $s_j$ | 40 | 1080 | 27 | 540 | 27 | 54 | 135 | 3240 | 1080 | 3240 |

Reading $j$ has zero increment at all earlier buyers, and its own increment is $6480/b_j$. The [certificate](registers.py) computes the ten lists from the rows of $6480L^{-1}$ by integer row combinations. It then checks every contact sum, every local door change, all earlier zeros and the ten increments separately. Only those finite checks are used below.

First allow $0$ through $b_j-1$ units at each $s_j$. Two different lists of grants give different reports. At the largest index where they differ, the corresponding reading sees no lower differences. Its own change cannot vanish. The product of the ten lengths equals the independently counted [number of rooted patterns](README.md#what-makes-the-uniform-calculation-work). Thus these ten readings separate all of them, and every final pattern occurs once. The largest total is $\sum_j(b_j-1)=828$. To choose a list for a specified target, solve the ten reading differences from index nine down to zero, subtracting the already known contributions.

For a **single uninterrupted tour**, let $P_0=1$ and $P_{j+1}=b_jP_j$. Start at position zero. To advance to position $t$, $1\le t<P_{10}$, give one unit to the buyer of largest index $j$ with $P_j$ dividing $t$, then clear. The first 161 grants go to 0, grant 162 to 1 and grant 972 to 2. These are funding ordinals. No duration is attached to a step.

Through position $t$, the number paid to buyer $j$ is
$$
c_j(t)=\lfloor t/P_j\rfloor-\lfloor t/P_{j+1}\rfloor .
$$
Write $t=\sum_j d_jP_j$ with $0\le d_j<b_j$. Then $c_j(t)=d_j+(b_j-1)\lfloor t/P_{j+1}\rfloor$. At the largest differing digit of two positions the higher grant counts agree and this count differs by just the digit difference. The same reading separates the two. Thus the tour visits every pattern once. The formula also decodes the ordinal from the ten sums, solving the digits in descending order. Taking the ten increments for $c(t)$ and solving the bounded purchase problem above reaches its final reports directly.

A table preserved by each of these ten single grants must be uniform. Every buyer permutes the rooted patterns, so equal weights propagate along the tour. With any nine fixed buyers there is a different invariant table, uniform on one of the two parity classes. A single predetermined schedule applied to every member of a nonuniform panel also only permutes that panel’s weights. Coverage by a tour and the weighting of a further experiment must be specified separately.

## What was run?

On three cold starts, seeds 2027010100, 2027010101 and 2027042867, the [native trains](schedule.py) take the first 973 steps without a reset. Each starting and subsequent report is read from the workers’ last ordinary issues. All 2,919 changes of position decode correctly. On separate copies jump to just before each of the nine higher buyers’ first grants and the last step of the tour. Admit the next unit. All 30 outcomes agree with the direct bounded route to the resulting position. The two service traversals give the same last doors.

The proof supplies the full tour. No journal of that length was allocated. On 256 pairs of cold and walk records the independent reader also finds and replays purchases between the two patterns in both directions. These are calculated checks of reachability. A grant chosen to reproduce a known report does not count as an independent prediction of that report.

Run `python3 -IBS registers.py` and, with NumPy and a C compiler, `python3 -IB schedule.py`. The full-coverage prediction concerns last-door frequencies and observables determined by those patterns on the stated experiment. It leaves spontaneous sampling, the survival of other records, proper clocks and gravitational dynamics open.
