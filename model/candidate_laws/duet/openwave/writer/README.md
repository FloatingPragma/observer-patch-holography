# One pulse rule for all 380 dipoles

21 December 2026 · 1, 2a, conditional 2b · OW-20

**The neutral pulse selects a route mixture whose mean signed work gives
the graph Green potential for every ordered pair.** Measure after the
writer cancels and before the first face repair. Once the faces settle,
only antipodal poles admit that mean at the same single dipole divergence.
Even allowing every mixture of stable integer fields cannot recover it
at the other four separations.

[Path weights](paths.py) · [Exact checker](check.py) · [Receipt](result.json).
Run `python -m model.candidate_laws.duet.openwave.writer.check`
at the repository root. This finite calculation uses all 30 contacts and 12 faces from
[Duet’s delivered journal](../row_04/pulse.json).
The 250,740 simple paths are enumerated possibilities. The
[separate survey](SURVEY.md) tests work on actual selected preparations.

## 2a · From a first arrival to a work prediction

Start a [free reserve half](../GREEN.md)
at $u$ among singles, all other reserves at floor, blank links and upper
hands. Match each payment with the holder’s next departure on its local
clock. Stop at the first hit of $v$. Append each arrival to the list,
deleting everything after its earlier occurrence if already present.
Include any number of failed proposals. A fixed deadline would bias the
result if misses were discarded. Each of the three neighbours has the
same positive chance of receiving the half per proposal, even after
conditioning on the earlier hand turns. Hence the next payment is uniform
among them, and a first hit occurs almost surely.

On a **fresh guided preparation** give $u$ a double, $v$ a vacancy, every
other writer site a single, prices 19 and upper hands. Follow the resulting
simple list with load choices that move the double. Repeat through waits.
Each of at most 18 ordinary blank crossings costs half a unit per hand.
The final strict comparison cancels the signs. On an edge $i<j$ call
the lower home’s signed gain $e_{ij}$. A double going from $i$ to $j$
writes $-1$. Test with [opposite probe signs](../DIPOLE.md)
using the summed price loss $W_t=1-2t e_{ij}$ for a move from $i$ to $j$.
Use $(W_- - W_+)/4$ on the same writing. The writer schedule, funding,
probe preparation and hold before face repair are supplied. Earlier work
records remain comparable after delivery.

## 1 · Why the list weights are exact

Let $D$ have $+1$ at each lower endpoint and $-1$ at the other, and
$L=DD^T$. For a simple list $\gamma$ the weight is

$$
\Pr(\gamma)=\frac{\det L_{V\setminus\gamma}}{\det L_{V\setminus\{v\}}}.
$$

Subscripts retain those rows and columns, including the original
diagonals. To see this, decompose the payment walk at the last departure
from each successive list vertex $i$. Before the chosen step $i\to j$ it
can make any sequence of excursions returning to $i$ inside $S$, the
remaining vertices excluding the earlier list and $v$. Their summed
weight including the empty excursion is $[(I-P_S)^{-1}]_{ii}$, for
transition matrix $P$. This converges because the finite connected walk
escapes $S$ almost surely. Multiplying by $P_{ij}=1/3$ gives
$(L_S^{-1})_{ii}=\det L_{S\setminus\{i\}}/\det L_S$.
The successive ratios telescope. The checker uses integer elimination
and verifies total weight one for each pair.

The denominator counts 5,184,000 spanning trees. The numerator counts
trees containing that path by contracting it to a root, retaining edge
multiplicities. Indeed each rooted Laplacian determinant sums squared
incidence minors. Cyclic or disconnected edge sets give zero and a tree
gives one by deleting its leaves. Thus the pulse list has the uniform
spanning tree path law.

Let $f(i)$ be the number of spanning two-component forests separating
$u,v$ with $i$ on the $u$ side, divided by the tree count. Removing edge
$ij$ from a tree whose $u$ to $v$ path uses it, or adding it between
components, shows $f(i)-f(j)$ is the mean traversal from $i$ to $j$
minus the reverse. Duet records the opposite gain. Its divergence is
$\delta_v-\delta_u$. Consequently

$$
\bar e=D^T L^+(\delta_v-\delta_u).
$$

This predicts all 11,400 edge means. Restricting to equal-weight
shortest paths gives maximum absolute mean pentagon sums of 1, 2, 2, 1,
0 in order of increasing contact distance. The full path law gives zero
on every pentagon.

## 2b · Two increments with the same source

Use $u=2$, $v=0$, with 589 possible lists. Calibrate bearings from the
[recorded graph](../../geometry/ball.py). An independent neutral comparison
at 0 gives probability $H_j$ of reaching $j$ before returning.
The unit-voltage hitting function is harmonic away from the two ends.
Its current at 0 is $3H_j$, so $G_{00}-G_{0j}=1/(6H_j)$ for $G=L^+$.
The probabilities for $j=18,9,2$ are $5/17,5/16,10/27$.
These finite forecasts have no sampling error. The old archive has only
nine stopped excursions.

| Edge | Steps from 0 | Steps from 2 | Predicted signed work contrast |
| --- | --- | --- | ---: |
| 8–18 | 3, 4 | 2, 2 | 1/30 |
| 5–19 | 2, 3 | 2, 2 | 1/12 |
| 7–17 | 2, 3 | 3, 3 | 1/12 |

Each difference cancels the contribution of 2. Edge 1–5 has zero mean.
The first two contrasts give ratio $5/2$ for the second over the first.
Independent physical range and strength remain open.

## Why the measurement window matters

On the 2 to 0 preparation allow just face 1 through acceptance. The
5–19 mean becomes $11119/864000$, while the two other means in the table
stay fixed. The divergence is unchanged. For complete face relaxation the
checker follows **every** descent from every simple list for one pair at
each separation. With face vector $c$ and $d=c^Te$, an accepted release
subtracts $\mathrm{sign}(d)c$ and decreases squared field cost by
$2|d|-5>0$. In the all-single writer with free proposals, only faces can
change the field. Bounded prices on this finite energy level give a
uniform positive chance of accepting an unstable face, so stability is
eventual almost surely.

Independently enumerate all stable integer fields. Orient the 12 faces
consistently as columns of $C$. Every field of this divergence has form
$e_*+Cz$ for any fixed shortest writer $e_*$. Indeed $DC=0$, and the
connected dual graph gives rank 11, the full cycle dimension. Adjacent
face differences of $z$ are integers from the edge equations, so set
the minimum to zero. Write $M=C^TC$, $s=C^Te$, $b=C^Te_*$. For each
row difference $a=M^+_{i,:}-M^+_{j,:}$,

$$
z_i-z_j=a(s-b)\le 2\sum_k |a_k|-ab
$$

because stability means $|s_k|\le2$. The dual inverse has entries
$(35,2,-7,-10)/180$ by dual distance. The maximum bound over the five
representatives is $5/2$. Integer heights need only 0, 1, 2. Testing
all 527,345 normalized words reproduces the sets reached by descent.
Explicit distance and face preserving permutations cover every pair.

| Writer to 0 | Stable fields | Witness edge | Immediate mean | All stable values |
| --- | ---: | --- | ---: | --- |
| 1 | 5 | 8–18 | 1/30 | −1, 0 |
| 2 | 3 | 8–18 | 1/30 | −1, 0 |
| 9 | 2 | 8–18 | 1/6 | 0 |
| 18 | 4 | 5–19 | 1/6 | 0 |
| 13 | 6 | — | Six shortest paths | Equal mixture works |

In the antipodal case each route has an edge exclusive to it, forcing
equal weights for the Green mean. Elsewhere the displayed witness rules
out every stable mixture. The bound requires **exactly the original
dipole divergence**. Closing auxiliary signs along another path can
change that divergence. This exclusion concerns a static reading of the
stable field. The delivered record can still describe the earlier work.
