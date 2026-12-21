# How local is the settled work comparison?

22 December 2026 · 1 and 2a · L0 Duet · OW-20

**A distant pair can recover a settled potential difference by averaging
guided work over different paths. For an adjacent probe, a detector that
works on every disjoint source must sometimes travel four contacts away.**
Subtract the final price from the departure price. A path can give a
nonzero contrast only by reaching the writing.
The tests below concern this specific instrument. They do not exclude
independently transmitted signals on other instruments.

[Releasing faces during the probe](INTERLEAVED.md) reverses the sign of
both nonzero mean contrasts and gives an example where the moving sign
avoids the writer's entire face. Face comparisons do reach that face.

[Exact calculation](response.py) · [Results](response.json) ·
[Duet](../../SPEC.md) · [Earlier writing and stability proof](../writer/README.md).

Three comparisons separate the claims. Here the probe moves during a
pause in face repair. The [phase comparison](PHASE.md) uses different
preparations to read the same kind of signed work, with [controls for
identical prices](PRICE.md). On a separate low reserve preparation
[observer 7](FREE.md) tests the effect under completely free offers
after arrival. A [four-offer test](BLIND.md) asks when a phase
changes an actual transfer. A [comparison of clocks at 4 and 7](FREE.md#2b--what-can-4-and-7-date-together)
uses the same free histories as the payment test. None of these
comparisons supplies an independent physical ruler.

## The direct readings

Observers 8 and 18 compare [20 guided histories](terminal.json.gz).
The [generator](terminal.py) takes a shortest path for every predicted
contrast, five for the detour writer, three for the remote writer and
two paths with writing omitted, each with both signs. The [reader](receivers.py)
checks local time stamps in reverse file order and reads the two prices
before computing a forecast. Every pair of successive guided questions
has an observer in common. A full quiet sweep precedes the launch and
another follows the last strict comparison. All 20 homes receive the
records. The [receipts](receivers.json) contain 144,663 questions,
143,659 waits and 257,704 ready marks across all local clocks. They
recover all five integer contrasts from −2 through 2, including zero
on the direct contact. Both blank comparisons give zero. The examples
were selected to test the bills. The means below use exact route weights.

From the repository root, regenerate both archives and compare their
uncompressed bytes, or run the last line alone to check the archived
records and predictions. Use the repository Python environment.

~~~sh
python -m model.candidate_laws.duet.openwave.settled.terminal --generate
python -m model.candidate_laws.duet.openwave.settled.free --generate
python -c 'from model.candidate_laws.duet.openwave import settled; settled.verify()'
~~~

## 1 · Which preparations can be completed?

Take any distinct ordered $u,v,x,y$. A double travels from $u$ to the
vacancy at $v$. At $x,y$ put $1+t,1-t$ with $t=+1$ or $-1$. All other
homes start single. At every home set the reserve to 38 half units
and start with a blank writing. Two matched arms reverse the probes
alone. Distinct sites allow both signs at fixed writer loads. A probe
overlay on one writer pole would violate the load range for one arm.

Choose a shortest writing path avoiding both probe homes. Checking all
deletions gives a connected graph of diameter at most six. Counts by
length one through six are 18,360, 32,640, 32,400, 24,000, 8,160, 720.
Move the writer along the path. Repeat each question including all waits
through approval and cancel on the last step. Face repair alone then
relaxes the writing. A walk of overlapping faces can start at a face of
$v$ and end on a face of $x$. The measured dual adjacency is connected.
Repeat complete passes until one has no release, including the links
between passes. This gives a chain of shared stamps from $v$ to the probe
launch. All local ready marks count, including those of waiting contacts.
There is no need to read an elapsed duration from a scheduler.

Count signed gain at the lower home on each edge. The written vector
$e$ has divergence $\delta_v-\delta_u$. A face update has zero divergence
and strictly lowers squared cost. Since the writer crossed each edge at
most once, after any number of releases

$$
\sum |e_i|\le\sum e_i^2\le 6.
$$

The first inequality uses integrality. Hold face questions during the
probe itself. The probe travels from $x$ to $y$ on any simple path.
It crosses only single loads before the last step. For each crossing,
let $g_i$ be the lower home's gain if the travelling sign is positive.
Each partner pays $1+2t e_i g_i$ half units, with two half units refunded
per partner at final strict cancellation. The moving price follows the
traveller, including through the last exchange. Its cumulative debit is
bounded by $18+2\cdot6=30$ before that step and $19+12-2=29$ through it.
The nontravelling partner has not been touched by the earlier probe
steps. It retains at least $38-6=32$ half units from the writing, and
its debit is at most 13. The reserve floor is six. The alternate odd
branch makes no move. Either strict choice closes with the same bill.
Thus the two-branch affordability check holds throughout. Work tags,
turns and phase replies change neither the bill nor the availability of
eventual approval. Finite total price bounds readiness away from zero.
After the probe all loads are single and the remaining faces can settle
by the same descent. The final records can be disseminated on the
connected graph.

## 2a · What the two clocks can compare

Let $Q_2$ be reserve measured in half units. Use $x$'s departing and
$y$'s final strict stamps, linked by transfers. Record the travelling
debit

$$
B_t=Q_2(x,\mathrm{start})-Q_2(y,\mathrm{after})
   =\ell-2+2t\langle e,g\rangle.
$$

Here $\ell$ counts path edges, not elapsed time. Each edge is fresh to
this probe. The value of $B_t$ also equals the total reserve loss of
all partners measured in whole units. Subtracting the two arms and
dividing by four recovers $\langle e,g\rangle$. The comparison can use
unequal departure prices if they are each subtracted. Use the same
earlier face schedule in both arms and keep the probe route lottery
independent of the settled writing. Conditioning on rapid success or
holding the moving loads informally while allowing other free proposals
would change this experiment.

Select the guided route by erasing loops on the first hit of $y$ by a
separate uniform neutral pulse from $x$, without a time limit. In this
particular calibration all visits use upper hands, with one half above
the floor among single loads. Holding times may vary. The next recipient
is equally likely to be any neighbour. For a simple path $P$, its
probability is the determinant of the principal contact Laplacian on
the complement of $P$ divided by the corresponding minor deleting $y$.
This follows by factoring the last departures along $P$, as in the
[earlier proof](../writer/README.md). [Exact elimination](../writer/paths.py)
computes these determinants over the integers.

Let $D$ orient each contact positive at the lower home. With $L=DD^T$,
set $60G_{ij}$ to the negative of entry $d(i,j)$ of $(0,19,27,32,34,35)$
using the [neutral calibration](../GREEN.md) and contact count $d$.
The verifier checks $L(60G)=60I-3\mathbf1\mathbf1^T$ directly. Thus $G$
inverts $L$ on differences up to an additive constant.
The checker enumerates 250,740 simple paths over all 380 ordered probe
pairs and tests all 30 entries of

$$
\mathbb E[g]=D^TG(\delta_y-\delta_x).
$$

Consequently the mean debit contrast is

$$
\mathbb E[(B_+-B_-)/4]=(\delta_y-\delta_x)^TG(\delta_v-\delta_u).
$$

Each face has zero pairing with the expected probe, so face descent
before probing cannot change this result. There are 116,280 ordered
choices of distinct sites, 108,120 with nonzero prediction, 55 distinct
values, and maximum absolute contrast $8/15$. Each setting uses
its own preparation. The shortest writer
may depend on which sites are reserved for the probes. For any fixed
disjoint writing of length at most six the same bound applies.

This differs from averaging a writer over paths and using a single
local probe. That previous comparison fails after relaxation away
from antipodal poles. Here the probe's own travel averages out the
circulation. One cannot attribute this work to a force acting locally
at the launch edge before travel.

## The smallest contact test

The stable writer $2\to1\to0$ leaves unit gains at 0–1 and 1–2.
The separate detour $2\to3\to4\to0$ initially gives face 0 curl of
magnitude three. All other faces start stable. Its first release on
face 0 gives the same writing, with a one-unit payout to the chosen
participant. Subtracting the initial probe price isolates the writing.
For $8\to18$ the target is $-1/30$. Every path avoiding those edges
gives zero. In particular a path avoiding both writer poles gives zero.
Only $2261/27000$ of the pulse path mass touches a written edge.
Paths of at most six edges all miss. On
$8,3,4,0,1,2,9,18$ the contrast is −2. A lottery with probability
$1/60$ on that path and the rest on the direct contact attains the
target for this one writer. Since the maximum magnitude is two this
contact probability is sharp for the single comparison.

An even more remote control has writer $6\to15$. The same adjacent
probe has target $+1/30$. Both homes 6 and 15 lie four contacts from
the nearer probe endpoint. Every probe route missing the edge gives
zero. At least nine steps are needed, attained by
$8,3,4,0,6,15,5,19,9,18$. The exact first-hit lottery gives counts
26,888, 4,957,424 and 199,688 for contrasts −1, 0 and +1 respectively
over 5,184,000 equally weighted trees. This contrast requires contact
with probability at least $1/30$ in any lottery.

## What every universal path lottery must do

Fix $x,y$ and use the same simple path lottery for every disjoint
writer. Each one-edge writer away from $x,y$ is stable. Its contrast
fixes the mean signed traversal of that edge. The unresolved edges
incident to $x$ or $y$ form a forest. A cycle would be a triangle or
would require two common neighbours. Both possibilities are absent
on this graph, as also checked by removing leaves. The path divergence
fixes each remaining edge at a leaf. Thus the mean is forced uniquely.

Every edge must be traversed with probability at least the absolute
value of its signed mean. The lower bounds can be attained together.
Direct the mean flow in the direction of travel, towards increasing
$G(\delta_y-\delta_x)$. No directed cycle can exist. Multiply by 60 to
obtain integral flows. Starting at $x$, subtract a path to $y$ and
repeat until the 60 units are used. This is a supplied minimal
apparatus comparison. It uses the known target contact currents and
is unsuitable as an independent calibration of them.

| Probe contact distance | Required edges | Minimum mean moves | Minimum maximum distance from nearer endpoint |
| ---: | ---: | ---: | ---: |
| 1 | 26 | 38/15 | 4 |
| 2 | 28 | 11/3 | 4 |
| 3 | 30 | 14/3 | 3 |
| 4 | 28 | 74/15 | 3 |
| 5 | 24 | 5 | 2 |

The [seven-path example](response.json) for $8\to18$ touches 0–1
and 6–15 with probability $1/30$ each and never uses 1–2. The stronger
bound for $2\to1\to0$ applies because the same lottery must work for
the separate writer $1\to0$. All distances above are contact counts.
Independent physical range, the same mean for a free probe and
absolute electric strength remain open.
