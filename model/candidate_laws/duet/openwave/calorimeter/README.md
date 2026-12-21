# What do two free cancellations cost?

**The net reserve payment is the same on all 24 releases. Observers
who also compare twelve signed face readings can distinguish all eight
preparations.** The work they recover agrees exactly with an independent
prediction from the first arrival of a neutral payment. No charge
trajectory, launch label or identification of partners at cancellation
enters the terminal detector.

The recovered quantity measures displacement **from the opening**.
The [first-arrival test](CHART.md) puts a limit on its interpretation
as a potential in space. A held ratio of two work differences is $5/2$.
A common inverse geodesic distance law needs more than $2.5741$ on
the homogeneous three-dimensional charts tested there. The clock
calibration needed to interpret the chart is a hypothesis.

[Experiment](release.py) · [Free histories](runs.json.gz) ·
[Work calculation](meter.py) · [Readings](meter.json) ·
[Independent reconstruction](AUDIT.md) · [Duet rule](../../SPEC.md)

## 2a · The prediction and the observations

Start the 20 observers with ordinary hands, price 19 at each home and
blank signed edges. Give 2 a double and 0 a vacancy. On the directed
pair $i,j$ give $i$ a double and $j$ a vacancy for the plus preparation.
Reverse those two for the minus preparation. All other homes are
single. Allow every proposal from the start, including failed contacts,
payments, exchanges and changes of route. Either double can cancel
with either vacancy. [Eventual settlement](../CUT.md#1--why-every-standard-balanced-opening-settles)
holds for this budget.

For the clock forecast, use a **different** preparation with one extra
reserve half, upper hands and singles. Each holder counts its own ready
marks through payment to the next holder. The expected discount of the
time to first receipt determines the matrix $G$ used below, up to
constants. This follows from the [first-step equations](CHART.md#a-prediction-before-choosing-a-distance).
Use the predicted expectations, independently verified against the
delivered contacts. The nine short timing archives alone cannot
estimate that inverse precisely. Write $x=\delta_0-\delta_2$ and
$y=\delta_j-\delta_i$. Before reading the paired bills the prediction is

$$
W_\pm=(x\pm y)^T G(x\pm y),\qquad
\frac{W_+-W_-}{4}=y^TGx.
$$

| Probe $i\to j$ | $W_+$ | $W_-$ | Signed difference divided by four |
|---|---:|---:|---:|
| 6→15 | 19/15 | 9/5 | −8/60 |
| 5→19 | 41/30 | 17/10 | −5/60 |
| 8→18 | 22/15 | 8/5 | −2/60 |
| 14→13 | 3/2 | 47/30 | −1/60 |

All three independent releases at each setting returned the listed
value. Here the sign denotes the work of displacing the positive probe
towards $j$. The [chart table](CHART.md#held-work-away-from-either-centre)
reports the potential drop in the other direction. These are rational
results in Duet units. The equality below is pointwise on completed
histories, so there is no sampling error on this equality. The runs
do not estimate the probability of a particular path.

### What each observer supplies

1. At each offered comparison record the total price debit of the
   participants once, counting a refund as negative. Report the sum
   $H$ in whole units. Both strict stops together release four units of
   load cost. Across the trials $H=-1$ in every case.
2. For each face take the last local question. Combine its five
   outgoing signed readings around the pentagon into $f_i$. Adjacent
   faces traverse their common edge in opposite directions. The
   instrument needs the **outgoing** readings, including on a wait.
   The generator requires both strict receipts to reach all members of
   each surveyed face via approved comparisons. It restarts the survey
   after a release. Collection ends with all twelve faces at
   $|f_i|\le2$. On all-single loads, subsequent approvals cannot change
   these readings. Each home has a local question number and counts only
   its own ready marks as ticks. Matching a shared entry uses its
   participants and their local order. No common time origin is used.
3. For each face let $g_i$ be the sum of the reports on its five
   neighbouring faces. Pool three numbers $a=\sum f_i^2$,
   $b=\sum f_i g_i$, $c=\sum g_i^2$. The final calculation uses just
   these and the price debit. In particular, the 8→18 and 14→13 plus
   trials have the same $H,a,b$. Their $c$ values are 20 and 16.

The measured work after removing circulation is

$$
W=H+4-J,\qquad
J=\frac{25a+6b+c}{120}
 =\frac{16\|f\|^2+\|3f+g\|^2}{120}.
$$

[Reconstruction from the raw tapes](AUDIT.md) found 285 waits among
the 288 final questions. Selecting only approvals loses necessary
readings in every trial. The 24 trials contain 524,531 proposals,
477,745 waits, 495,487 local ready marks, 726 moves, 48 strict
cancellations and 78 paid face repairs. All twenty homes receive the
journals in the delivery check.

## 1 · Calibrating the subtraction

In [three separate guided runs](loops.json) one double leaves 0
and returns to it. All other homes begin single. Use no intervening
face offers. After return, walk the reserve contacts from 0 and
back, reversing each payment on the way out of its branch. This
leaves the prices unchanged and reads every seam in both directions.
The [code](loops.py) repeats each question through all refusals and
keeps the ready marks. The tours share no bills with the free panel.

| Closed trip | $a$ | $b$ | $c$ | Whole reserve debit |
|---|---:|---:|---:|---:|
| 0–1–2–3–4–0 | 30 | −40 | 90 | 5 |
| 0–1–5–19–9–2–3–4–0 | 44 | −44 | 124 | 8 |
| 0–1–5–19–9–2–3–4–7–16–6–0 | 62 | −72 | 202 | 11 |

Within the linear combination of these three quadratic readings the
determinant 9,600 fixes all coefficients. The following argument
explains why the combination works on other trips. The absolute
scale of a seam bill remains declared in the law.

Let $D$ be the incidence matrix with positive sign at the lower
numbered end, $C$ the consistently oriented pentagons, $A$ the
adjacency of the faces, and $e$ the signed edge reports. Then
$DC=0$, $f=C^Te$, $g=Af$ and $C^TC=5I-A$. The exact finite checks give

$$
K=(25I+6A+A^2)/120,\quad
(C^TC)K=I-\mathbf1\mathbf1^T/12,\quad
(DD^T)G=I-\mathbf1\mathbf1^T/20.
$$

The face and vertex ranks are 11 and 19. Their orthogonal edge spaces
fill 30 dimensions. The checker verifies the resulting identity directly,

$$
D^TGD+CKC^T=I_{30}.
$$

Thus $J=f^TKf$ is precisely the work in closed turns. If
$q=De$ is the change in loads since opening, the remaining part of
$\|e\|^2$ is $q^TGq$. A load transfer adds its signed gain to one
edge. A face release adds a cycle and hence leaves $q$ unchanged.
Reserve-only offers change neither. The price conservation rule
gives $\|e\|^2=H+4$ at the two strict stops followed by settlement.
At that point $q=x\pm y$ irrespective of who met whom. This proves
the claimed terminal reading on every completed history with those
openings. An interrupted survey or changed initial writing needs
its own accounting.

This is the finite flow decomposition underlying
[the one-cell argument](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1473)
and [the minimum-flow theorem](../../../../../Lean/Screen/DiscreteCoulombGreen.lean#L619).
Their hypotheses about a real comparison flow are realized by the
orthogonal projection here. The 20-home graph and the subtraction
above are checked directly. Individual transfers still carry integral
amounts. No fractional charge is prepared.

## 2a and 2b · Predicting individual bills

Before consulting the debit at a transfer, recover its orientation
from the booked or freely proposed setting and the fact that a receiving
detector operated. Use the previous transfers, face approvals and opening
to compute $q,f$. For the signed unit edge change $v$ set
$u=Dv$ and $h=C^Tv$. The predicted whole debit is

$$
(2q+u)^TGu+(2f+h)^TKh-2\,\mathbf1_{\rm strict}.
$$

This predicts the amount **conditional on transfer**. The three
controls change just one term at a time. Counting the current excess
over singles in place of the change from opening misses 717 of 726
bills. Omitting the circuit term misses 723. Omitting the displacement
term misses 698. The full expression misses none. The native local
squared-edge rule predicts exactly the same bills and is a surviving
description of the mechanism.

Only the total charge to a moving contact is local. Two disjoint offers
in [trial 5](AUDIT.md) can be exchanged without changing any observer's
tape. The part of the 6–15 bill assigned to displacement changes from
$-19/15$ to $-23/15$ with the ordering. The cycle term compensates.
The terminal work uses a shared boundary of the records and survives
this ambiguity.

## Limits and additional controls

* [What 7 can identify](origin/README.md) depends on which other
  sources are allowed. With extra pairs, even matching every labelled
  face contrast and total work can leave a different answer to the
  next approved move. The two sources have different initial charges.
* [The phase comparison](PHASE_CREDIT.md) recovers the same directed
  work from a terminal phase, releases and final face reports on
  guided trips. It also resolves a credit hidden by identical endpoint
  prices. This addresses the [schedule reversal](../settled/INTERLEAVED.md)
  for a different, pooled observable. The raw price reversal stands.
* [Two closed trips in opposite order](ORDER.md) leave even the signed
  edges, local prices and tick totals unchanged. Three matched refusals
  reverse the predicted difference in the next free move. A detector
  that erases coherence between scores gives the opposite sign there.
  An ordered classical memory remains possible.
* For OW-20 the signal is reproducible after cancellation. No surviving
  isolated source or force on a distant free charge follows. OW-23
  needs independently ranged probes of the same interaction. This
  calculation supplies neither a physical coupling nor a distance
  standard. Clock and work readings alone also leave the gravitational
  source and its fixed-volume area response open.

## Reproduction

Run from the repository root in the project environment. The first
command checks the receipts. The second independently re-reads all
bills. The third regenerates the free histories and compares uncompressed
bytes. It uses seeds `[202612220027, probe, direction, repetition]` in
table order, with direction zero for plus and repetitions 0 through 2.

~~~sh
python -B -c 'from model.candidate_laws.duet.openwave import calorimeter as c; c.verify()'
python -B -m model.candidate_laws.duet.openwave.calorimeter.audit
python -B -m model.candidate_laws.duet.openwave.calorimeter.release --generate
~~~

## What survives a closed trip?

The [admission comparison](ORDER.md) and [receiver 5](ARRIVAL.md)
separate two consequences of changing the order of visits. The second
test keeps every admission probability matched. The receiving answer
still carries information when the signs cancel.
