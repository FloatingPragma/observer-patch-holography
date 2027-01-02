# Two routes predict one intake at S

**2a/2b · OW-27 · Retrospective.** Under [door-dependent timing](../DOORS.md), thirty-one observers fix the midpoint at U and predict which two messages S will receive together. All 30 comparisons on the two Level 202 patches agree. The angle at U stays free even when every recorded contact has the same reciprocal flight time.

[Matched books](../passive.json.gz) · [Preparation](../PASSIVE.md) · [Earlier angular fits](../flight/JOBS.md) · [Exact replay](read.py)

## How S checks the prediction

Use free openings 1, 12, 54, 71 and 84, counted from zero. Fit each opening and mounting separately. Follow [the midpoint names](../MIDPOINT.md). At Level 202 these are D = 65178, A = 65173, B = 65174, S = 65171, C = 65183, U = 65180 and P = 65157.

D issues two payments after intake 82. Each payment reaches a neighbour who issues another payment in the ensuing burst. Follow the actual issues on D → A → B → S and D → C → U → S. Repeat at D85 and D88. Each step matches sender, recipient, link ordinal and payload. A path follows causal responses. Each link has its own ticket.

Use the first 80 intakes per observer to calibrate. Given the later paths, the sets of payers along them and the two final issues at B and U, **both messages must reach S in one intake**. The reader predicts this before opening S’s later book. The observed intake numbers below are checks. Their numerical values were not predicted.

| Panel | Calibration payments | Equal gaps at U | S’s recorded pairs after D82, D85, D88 |
|---|---:|---:|---|
| Level 202, collar 28 | 14,093 | 58 | 95, 99, 103 |
| Level 202, collar 32 | 14,099 | 60 | 99, 104, 109 |
| Complete Level 5 | 12,620 | 26 | Timing and angle checks only |

Each line pools five openings. Both priorities give the same comparisons and count once. All six payments per test lie beyond intake 80 at both ends. Pairing B’s issue with the *next* U issue misses every coincidence. The paths were found on the archive. This is a conditional check on a withheld destination book, with repeated histories and no claim of 30 independent trials.

## What fixes the comparison

Take the 31 observers within four links of U. Assume ordered local intakes with one arrival date per intake, a positive wait $h_u(I)$ depending on the station and its unordered set of payers (including outside payers), then a common burst. A payment from intake $i$ at $u$ to intake $j$ at $v$ gives

$$
t_v(j)-t_u(i)=h_u(I)+f_{uv}.
$$

Here $f_{uv}$ is a positive fixed directed flight. Dates are comparison variables. No simulator clock enters. Use only payments with both indices from 1 through 80. The [door reader](../doors.py) sums these equations around closed walks and eliminates the dates. The replay checks each claimed equality by exact integer elimination.

* At U, P, S, C, D, B, 65169 and 65158, every payer set entering these equations gives the same wait *within that station*. At C this covers all seven nonempty sets. Thus the three waits left free in the 15-observer test give $R-L=0$.
* The same out-and-back time including both waits holds on US, UP, UC, SB, CD, B–65169 and P–65158. The reader matches each alternating USU and UPU return. The equivalent Level 5 names for the last two stations are 1939 and 2046.
* For each later pair of paths the difference of the two three-link sums reduces to zero. This tests A’s actual wait separately. Strict local ordering forces equal dates at S into one intake.
* Adding 65271 (1583 on Level 5) makes the flight totals along U–S–B–A–D–C–U agree in opposite directions. This check uses 43,072 calibration payments across the fifteen cases.

The absolute scale and the split between wait and flight remain free. Payload-sensitive waits, memory beyond the intake, or unequal arrival dates within an intake would require another test.

## What all 166 books leave free

For existence, use unit wait and unit flight. The replay traces all 708,370 matched internal payments, including opening issues, on 225 reciprocal contacts of the retained panel. It solves for dates up to one offset per connected component of the intake graph, then finds offsets leaving at least two units between successive intakes at each observer. Each opening burst can have its own local origin. Outside payments are boundary data. Reversing priority preserves outgoing issues and reverses each intake. This verifies a consistent timing account at both priorities.

Now *supply* a flat comparison chart with stations at rest, direct unit-speed links and no range reading on unconnected pairs. Assign integer triples $(a,b,d)$ from U by cycling through the three doors. Each contact changes one coordinate by one. The reader checks all cycles. Start with positions $aX+bY+dZ$ where $X,Y,Z$ are planar unit vectors at 120° toward P, C, S.

Translate all 75 observers with $a>0$ by $V-X$, for a unit vector $V$. Only nine links cross this cut. Each changes from $X$ to $V$ and keeps unit length. Among the original fifteen, only P moves. The original plane and $V$ perpendicular to it reproduce the 120° and 90° examples exactly.

Choose $V=cZ+\sqrt{1-c^2}\,N$ for unit normal $N$. The angle at U has cosine $c$. Each squared separation is affine in $c$, so endpoint checks suffice. Every $-1\le c<1$ gives distinct stations and preserves all link times. Even adding “no pair closer than one link” permits **every angle from 60° through 180°**, allowing ties. This bound is sharp since $PS^2=2(1-c)$. If every non-contact must be strictly farther, all angles strictly between those bounds still work. The inequalities for non-contacts hold strictly at $c=0$, so interpolation towards each endpoint gives strict inequalities in the interior. An independent straight P–S range would distinguish $\sqrt3$ from $\sqrt2$ in the two original fits. A relay via U gives two unit flights in both.

This leaves OW-27 conditional. A calibrated bearing and its change on the same weighed source are still missing. The chart covers these observers and their tested contacts only.

Run `python3 -IBS read.py` here.
