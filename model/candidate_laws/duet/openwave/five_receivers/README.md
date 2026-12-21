# Five receivers reconstruct the work of a journey

Duet L0 · 22 December 2026 · 1 and 2a · OW-03, OW-20 and OW-30

**A phase read at 9 gives three work units after nine moves.** With
that cost and a calibration on individual edges, observer 2 can
predict its chance of ticking on the next question. Price alone
misses a smaller effect. Two trips that repay everything can give
different clock rates when taken in the opposite order.

[Executable](measure.py) · [Receipts](receipt.json) ·
[Recover all three rates without the route](CLOCK.md) ·
[Earlier single-edge test](../WORK_PHASE.md) ·
[Three exits without route selection after launch](../collective_modes/README.md).
Run from the repository root

~~~sh
python -B -m model.candidate_laws.duet.openwave.five_receivers.measure
~~~

These are finite instrument probabilities. Every trial contributes
to the joint answer for its specified offers. Even the rarest free
matches are calculated. No observations of those frequencies by
sampling are claimed.

## 1 · Follow the same signed load

Use the [original rule](../../SPEC.md), all reserves 8.5, blank edges
and a ring of five homes. Put one load deviation $s$ at the start,
the opposite deviation at **each** external receiver and singles
elsewhere. Test both $s=+1$ (double) and $s=-1$ (vacancy).
Use the upper ray $e_4$ everywhere except on the travelling sign.

| Ring home | 0 | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| External receiver | 6 | 5 | 9 | 8 | 7 |

On each move require both ready and the fair setting that moves the
sign. The new single at departure reports work label 3 and phase 4.
The latter restores the spectator ray. The moving sign has yet to
meet a sharp analyser. It passes through every indicated contact.
Adjacent reports share the transfer. Each home matches its own
ordered questions through its last specified one.

At the destination compare six local analyses. Use no hold, or
holds in the orders `--`, `-+-`, `-++`, `++-`, `+++`.
Here $+$ and $-$ mean the next and previous ring neighbour. A hold
uses the other fair setting with both ready. Finish with both ready
on the external edge at setting 0 for the double or 1 for the vacancy.
The signs cancel. Read the external receiver's phase, summing **both**
work labels and the other output phase. An upper spectator on an
earlier hold stays upper, so its later admission probability depends
only on its price. There are no more moves after detector holds start.

For a free match the probability of each specified next offer is
$(13/1200)/P(\mathrm{touch}\ S)$ where $S$ is the set of homes
with pending questions. Unrelated offers sum out, as in the
[return test](../impulse/WORD.md). Every adjacent contact shares
a home, which fixes the order. The product multiplies a whole detector
row by a known positive number. The tables below remove this lottery
factor. They retain failures of the required answers. On the nine-move
route, the free probabilities of satisfying the prefix through the
strict comparison, summed over the final readings, range from
$7.2\times10^{-26}$ to $2.81\times10^{-20}$ across settings and inputs.

Only the opposite sign type remains after cancellation. On prescribed
records the replay releases any still profitable faces, checks the
stopping flag and propagates journals across the complete neighbour
graph. This verifies a settled continuation. The free probabilities
refer to the local prefixes and impose no later face or delivery
filter. No step in delivery is used as a duration.

## 2a · A phase observable from real counts

Prepare $(e_a+i^k e_b)/\sqrt2$ on the sign, for $a=0,1,2$,
$b=3,4$ and $k=0,1,2,3$. These axes and relative phases are
supplied. For a fixed analysis and input let $f_k$ be the joint
probability of the indicated history ending with tag 0, less the
corresponding probability for tag 3. Do **not** normalize by the
probability of reaching the detector on each input. Form

$$
Z_{\ell,ab}=\tfrac12[f_0-f_2+i(f_1-f_3)] .
$$

This extracts the response to $|a\rangle\langle b|$ by linearity.
The six analyses give six rows. Calibrate a table $Z_j$ with local
launches at ring home $j$ on blank edges. All ten local tables
(five sites, two signs) have least singular value above .009 after
normalizing every row to unit length. The six settings were chosen
for independence on local launches.

### What the determinant reads

Write $n$ for ready answers of the **current holder** up to the
start of analysis. A ready mark counts even if the partner waits.
Let $H$ count approved holds, $M$ moves and $W$ the sum of crossing
costs, each measured by the combined debit to the two prices in
whole work units. Across the matched events the sign carries a
triplet action $T$ and a doublet action $D$. The six complex
components transform by $T\otimes\overline D$. Its determinant is
$(\det T)^2\overline{\det D}^{\,3}$. Therefore, modulo $2\pi$,

$$
\arg\det Z_{\rm path}-\arg\det Z_j
 = \beta(6\gamma-4)n + \frac{5s\pi}{6}(H-M)
   +\frac{5s}{6}(M-W).
$$

* A ready filter has triplet scores $0,1,1$ and doublet scores
  $\gamma,\gamma$. The common price phase cancels. Wait factors
  are positive.
* A port turn by $\theta$ has block determinants $e^{i\theta}$
  and $e^{-i\theta}$. A hold gives $\theta=s\pi/6$ and a move the
  opposite angle, independent of which port was used.
* For travel sense $\sigma=+1$ from lower to higher address and
  $-1$ otherwise, the incoming edge $e$ gives cost
  $C=1-2s\sigma e$. Its phase on **one** cross component is
  $5\sigma e/18=5s(1-C)/36$. There are six components.
* The terminal link is blank in both arms. The strict sign, receiver
  parity and last turn are identical in the local calibration. A
  changed price during analysis contributes only positive row factors.

This argument applies to each resolved history on this instrument,
including waits and bent routes. Averaging matrices over unreported
routes before taking a determinant has no such guarantee. Comparison
between different launch sites requires matching phase conventions.
Two routes with the same start and end cancel that convention.

For a double, the two ways around the pentagon give the same
3.135215 radians. At 2 after 0–1–2 the angle is 2.510723.
Adding a holder wait leaves it unchanged. Adding a ready answer
while the partner waits gives −3.040700. Both orders of the two
refunded trips below give 2.071594. All 44 signed histories agree
with the formula within $2\times10^{-11}$ radians in numerical replay.
A supplied extra triplet phase of $\pi/12$ shifts the determinant
angle by $\pi/2$. An extra $\pi/3$ leaves the determinant unchanged
and rotates **every** complex entry. The full table detects both.

## A second work reading with prices withheld

Measure one blank move on each oriented ring edge $i\to j$. In its
analysis the two homes have each lost half a unit. Relative to
local analysis at $j$ the gain on row $\ell$ is

$$
L_{\ell}=\exp[\beta(1+\#\text{holds}+
                 \#\text{holds against }i)/2] .
$$

The carrier pays this factor on every analysis contact, the departure
peer only on holds against it. Use the diagonal matrix $L$ to form
$R_{ij}=Z_j^{-1}L^{-1}Z_{ij}$. For an ordered list of moves multiply
these maps in application order, last on the left, to obtain $R$.

On another move-only path with the same launch conventions, new
prices change ready amplitudes by common scalars. Spectator outcomes
also give scalar weights. The nonblank link adds the common relative
phase derived above. With $N$ denoting unit normalization of each
row, the held prediction is

$$
N(Z_{\rm path})=e^{i\phi}N(Z_jR),\qquad
\phi=\frac{5s}{36}(M-W).
$$

Read $\phi$ from the complex inner product of the predicted and
observed arrays, conjugating the prediction. Calibrate the slope
on 0–1–0, where $M-W=2$. Use the measured slope, the move count and
the phase, with subsequent prices and edge readings withheld.
On the prescribed move-only words the blank start and the floor
give $0\le W\le11$ and $W\equiv M\bmod 2$. The candidates are
separated by $5/18$ radian, so total angle error below $5/36$
permits unique nearest decoding on this range.

**Nine-move check.** On 0–4–3–2–1–0–4–0–1–2 the two signs give
$\phi=\pm5/6$. Receiver 9 infers $W=3$ in either case. The payment
receipts read $1,1,1,1,1,3,-3,-1,-1$. The route on a blank opening
and the rule also determine this answer. Phase supplies a second
reading. This comparison does not identify an unknown spatial field.

## Predict the next tick before selecting any detector answers

On independent repetitions of the same route, stop selection at
arrival. Count the very next ready answer at the destination on
**every** question, including refusals. The predicted price is
$Q=8.5-W/2$. The orientation and amplitude ratios come from the
blank calibrations. In the doublet, every successful filter is a
scalar and every turn unitary. Divide out the doublet amplitude
scale. The resulting triplet determinant has magnitude
$\exp[\beta(2-3\gamma)M/2]$. Thus put

$$
R'=R\left(\frac{\exp[\beta(2-3\gamma)M]}{|\det R|}\right)^{1/6},
\qquad w_i=\sum_{d=3,4}|R'_{id,ab}|^2 .
$$

The sum removes the normalized doublet rotation. The three $w_i$
give the arriving triplet weights relative to one unit of doublet
weight. With $g_i=0,1,1$ the predicted next-tick probability is

$$
p=\frac{e^{\beta(\gamma-Q)}+\sum_i w_i e^{\beta(g_i-Q)}}
         {1+\sum_i w_i}.
$$

| Route | Arrival | Work | Double | Vacancy |
| --- | ---: | ---: | ---: | ---: |
| 0–1–2–3–4–0–1 | 1 | 8 | .854824 | .856924 |
| 0–4–3–2–1–2–1 | 1 | 4 | .761008 | .757485 |
| Nine moves | 2 | 3 | .742016 | .741500 |
| 0–1–0–4–0 | 0 | 0 | .659735 | .659756 |
| 0–4–0–1–0 | 0 | 0 | .659358 | .659377 |

The table uses $a=0$, either doublet arm and any launch quarter.
The [replay](measure.py) checks all 24 inputs on each of 36 signed
move-only paths against the native next-question probabilities to
$10^{-11}$. It uses the same local prefix and no terminal filter on
this branch. The next question's type cannot change the pre-action
ready probability. The price effect is large on the two six-move
journeys. The two closed orders leave a smaller difference at fixed
price, up to .001470 for the vacancy at $a=1$.

### Why order survives full repayment

Let $A$ be 0–1–0 and $B$ be 0–4–0. Each restores all prices, loads,
edges and spectator rays. The travelling response can still differ.
The two shorter measurements predict both longer tables, with
**no fitted turns**,

$$
Z_{AB}=Z_B Z_0^{-1} Z_A,\qquad Z_{BA}=Z_A Z_0^{-1} Z_B .
$$

The determinant agrees across orders. The two complete predictions
differ and each matches all 36 entries. For a vacancy prepared as
$(e_1+i e_4)/\sqrt2$, immediate cancellation at 6 gives joint
probability .00077485 for the prescribed answers and final tag 0 in
order $AB$, against .000070605 in order $BA$. This example was chosen
for large contrast after comparing entries. An additive scalar phase
alone cannot give this order effect. The noncommuting turns and
score filters of the travelling hand suffice.

## 2b · What remains to calibrate

The five receivers compare alternative trials. The shared events
order contacts within each trial. An edge count has no calibrated
length here. The signed payment and the travelling response explain
the measured tables without a further spatial phase. In particular,
a phase common to all five components is invisible. No wavelength,
inertial mass, inverse-distance law or gravitational redshift follows.
The [shared-launch control](../phase_control/README.md) shows a
different way in which several receivers can agree on phase data
without observing propagation of a matter wave.

The tolerances above check arithmetic. For measured tables a spectral
error $\epsilon<\sigma_{\min}$ bounds each determinant angle error
by $6\arcsin(\epsilon/\sigma_{\min})$, since the eigenvalues of the
relative perturbation have modulus at most $\epsilon/\sigma_{\min}$.
Add the two bounds in a phase difference. The least singular value
after row normalization exceeds .006 on the route tables. Normalizing
a rare row amplifies counting noise. No sample size or physical clock
accuracy is inferred from the arithmetic checks.
