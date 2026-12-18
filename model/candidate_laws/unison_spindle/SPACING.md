# Can one write carry both reports?

**2a · Measurements and 2b · shared comparisons.** In 226 active writes
on four settled 320-home spheres, two home records each identify the
same odd split. Allow both detectors their entire triangles. In a
particular flat reading of the gauge action, even the closest allowed
points are too far apart for one fresh source to reach both in time.
The [round shell test](SHELL.md) drops that flat reading.

Observers 0 and 319 obtained the same active packet after settlement.
The [manifest](manifest.json) also names the smaller controls, with
receivers 0 and 79. They compare the settings, three local codes per
write, noisy loop reports and hand signs at their **origin labels**.
Neither receiver needs the initial random seed or the simulator's
links. Arrival at the receiver is a different event. These are
retrospective tests of one interpretation of [Spindle](README.md).
The repair, memory and eight settlements are unchanged.

## What supplies a length?

Suppose a single isotropic gauge action on a piecewise flat surface
supplies the optical distance travelled in one active write, $P$.
Identify this period across the compared homes. Assume fresh localized
inputs, recording within that period, and no faster path between the
two reports. None of these identifications follows from journal order.

Use the [gauge paper](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L840)
and the [Loom action](../unison_loom/ACTION.md) with its gain and detector
units. The paper allows independent strengths. Here we try one common
positive weight $m$ and the diagonal circumcentric discretization of
the Maxwell term. See the [circumcentric volumes](https://arxiv.org/abs/1204.0747)
and the related [cotangent rigidity problem](https://arxiv.org/abs/1010.4070).
The short argument below uses a closed mesh and uniform coefficients.

For primal edge length $l_e$, dual length $L_e$ and opposite angles
$\alpha,\beta$, write $R_e=L_e/l_e=(\cot\alpha+\cot\beta)/2$.
Let $A$ be the dual area at degree six. Use $A_v=A\deg(v)/6$ at a
corner. The kinetic coefficient of a squared integrated link increment
is $m l_e/(2P L_e)=1/(2d)$. The magnetic term gives coefficient $b$
on the area-normalized loop gradient. Thus

$$
dm=P R_e,\qquad b A=mP,\qquad p=bd .
$$

All $R_e$ must be equal. For a triangle with squared sides $x,y,z$,
sum $S$ and area $\Delta$, Heron's formula gives

$$
S^2-48\Delta^2=2((x-y)^2+(y-z)^2+(z-x)^2).
$$

Its three cotangents sum to $S/(4\Delta)\ge\sqrt{3}$. Weighted by the
opposite squared sides they sum to $4\Delta\le S/\sqrt{3}$. Summing
over the triangles, the unweighted edge average of $R_e$ is at least
$1/\sqrt{3}$, while the average weighted by squared lengths is at most
$1/\sqrt{3}$. Equality forces every triangle equilateral, with common
side $l$ by connectivity. Hence $L=l/\sqrt{3}$ and $A=\sqrt{3}l^2/2$.
Eliminating $m$ gives

$$
(L/P)^2=2/(9p).
$$

The nominal $b=d=1/3$ gives $L/P=\sqrt{2}$. The
[layout check](spacing.py) recovers the 20 parent faces from distances
to the twelve degree-five vertices. Each L2 face contains 16 homes
and 18 internal comparisons. L1 gives four and three. We assume the
flat distance inside one such face is a lower bound on travel.
A folded embedding or an interior signal can invalidate this step.

## 2a · Can a receiver check the calibration?

Use the [product test](../unison_loom/PRODUCT_CLOCK.md) on the first
two writes only. On each seam form the first pulse $U$ from its port
and $(\mathrm{lo}-\mathrm{hi})/\sqrt{12}$. Compute the normalized
loop gradient $G$ on this opening. Read the lower numbered home's
gain $J$ from its first write at that seam. With zero initial electric
term, the link used for the second forecast is

$$
U'=U\exp(-pG)\exp(dJY),\qquad
Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2).
$$

The central factor leaves just two harmonics $h=2w,-3w$ of the free
angle $a=d/6$ in the ordered block traces, where $w$ is signed
circulation of $J$. Profile the whole circle, including repeated turns.
The measured real and imaginary quadratures on each block have
independent Gaussian errors of variance three, conditional on this
preparation. The log score up to a constant is
$-\sum|\mu(p,a)-y|^2/6$. This detector model and the pulse preparation
are supplied. No hand sign enters this fit.

[Profiles](spacing.json) give the outer envelope of cells within
$\log 20$ of the fixed reference $(1/9,1/18)$. The last columns give
lower bounds on the reference log advantage over each indicated range
up to $p=2/3$. Intervals are rounded outwards.

| History | Envelope for p | Lower L/P | p ≥ 1/6 | p ≥ 2/9 |
|---|---:|---:|---:|---:|
| L2-6093 | 0.07716–0.15047 | 1.215 | 6.03 | 21.75 |
| L2-7093 | 0.05555–0.14584 | 1.234 | 7.01 | 21.04 |
| L2-8093 | 0.07175–0.15355 | 1.203 | 5.34 | 19.40 |
| L2-9093 | 0.06944–0.15587 | 1.194 | 5.10 | 20.14 |

Even keeping only rings with $w=0$, the respective log advantages
against $p\ge 2/9$ exceed 4.11, 7.01, 7.30 and 7.76. L1-9092
gives only 0.56 with **all** rings. That smaller realization leaves
a one-period adjacent spacing possible.

[The calculation](spacing.py) uses 864 intervals in $p$ on $[0,2/3]$
and 1,536 in $a$, with an inverse Fourier transform in $a$. For block
size $B$ and sum $H$ of the operator norms of its gradients around
a ring, the first two trace derivatives in $p$ have bounds $BH,BH^2$
by unitarity. Bounds on the absolute second derivatives of the log
score are

$$
C_p=\sum(B|y|+2B^2)H^2/3,\qquad C_a=\sum B|y|h^2/3 .
$$

The bilinear interpolant lies below its largest corner. Allow
$(C_p\delta p^2+C_a\delta a^2)/8+10^{-5}$ above that corner for
interpolation and numerical margin. This is a numerical envelope
under a specified noise law. It carries no simultaneous coverage
claim over histories, alternative readers or clock fits.

## 2b · Can both records depend on one fresh choice?

For an odd total the lower numbered home takes the extra unit when
its first comparison value exceeds the other. Equal underlying
signals and independent identical continuous errors make the bit fair.
A record $27a+9b+3x+y$ gives own and partner loads before and after.
The two receivers can test the following comparisons from the packet.

* [Point detectors](twins.py) use prior loads to choose the first
  eligible opening contact of homes A and B, with B next meeting C in
  the same parent face. A's outgoing and C's incoming report of B's
  load determine the choice separately given the opening total.
  The two centres are $\sqrt{3}L$ apart. The [counts](twins.json)
  are 134, 70, 64 and 43, in table order.
* [Whole triangles](patches.py) allow a record anywhere in each home.
  Given previous loads and current comparison bits, replay the slot
  order with each odd split reversed in turn. Find the most separated
  two triangles in one parent whose individual code triples change.
  For integer barycentric coordinates and projection gap $\delta$
  along a zero-sum axis $u$, the squared distance in $L$ units is at
  least $3\delta^2/(2|u|^2)$. Use vertex differences and side normals,
  rounding each bound down to quarters. Call the best lower bound $g$.

Require $g\ge3$. Redo the **entire selection** after flipping the
winning bit. Keep the write only when the same split, endpoints, gap
and two forecasts indexed by bit survive. This pairs setting strings
by an involution. The selector never looks at the current recorded
load results. Finally compare both actual triples to the forecasts.
The other branch is a controlled calculation. It was never observed.

| History | Both recover the choice | Of those, g ≥ 9 |
|---|---:|---:|
| L2-6093 | 87 of 87 | 33 |
| L2-7093 | 55 of 55 | 25 |
| L2-8093 | 52 of 52 | 18 |
| L2-9093 | 32 of 32 | 16 |

[All trials](patches.json) count at most one split per write. L1
has no qualifying whole-triangle pair. [Independent tests](test_spacing.py)
use the original pass routine and check both answers.

For a source anywhere, a common optical budget of at most $P$ to
each endpoint implies $D\le 2P$ for their separation. Therefore
$g L^2\le 4P^2$ requires **$p\ge g/18$**. Even the weaker threshold
requires $p\ge1/6$. All four larger profiles disfavor that range.

The causal interpretation requires a localized source fixed before
its bit is known, no advance information, and a fair bit even given
prior history, the other settings and shared randomness. The two
recorders must be local by the close. If the bound fails, at least
one recorder cannot learn the bit. Conditional on each eligible
paired choice, the chance both answers are correct is then at most
one half. A skipped write contributes one, a success two and a miss
zero to a product of conditional mean at most one, also at bounded
stopping. For the union of the two ranges of $p$, take the smaller
of this product for $p<1/6$ and the reference likelihood divided by
the upper likelihood bound for $p\ge1/6$ in the scan. Each is valid
on its own range. No independence between tests is needed. The
comparisons were explored on existing histories. They give no
unconditional probability that a geometry is true.

## Can extra time rescue this reading?

**1 · Stability control.** In the quiet linearization let $K$ be
degree minus adjacency on the corner graph, $M=\mathrm{diag}(\deg/6)$.
The signed loop incidence gives this Laplacian up to orientation.
For $K v=\lambda Mv$ a kick followed by a drift has determinant one
and trace $2-p\lambda$. Frozen linear stability requires
$p\lambda\le4$. The integer trial vector $(K-3I)^2e_0$ gives Rayleigh
quotients $6660/820$ on L1 and $6690/825$ on L2. Both exceed eight.
So a stable fixed step needs $p<1/2$, whereas the 92 wide comparisons
need $p\ge1/2$. This argument assumes a stable repeatable quiet step.
It makes no stability claim for time-dependent updates.

**A stricter itinerary.** Suppose each home must leave its centre,
make all three simultaneous partner meetings in slot order and
return in one period. For its three outward unit vectors $u_i$ at
120 degrees and contact positions $x_i$ relative to its centre, set
$x_i=0$ for omitted external contacts. The polygon through the
remaining contacts and home has length at most $P$. Thus

$$
\sum_i u_i\cdot x_i =
\frac13\sum_{i<j}(u_i-u_j)\cdot(x_i-x_j)\le P/\sqrt{3}.
$$

Each internal meeting contributes $L$ when both partners are summed.
On one L2 face $18L\le16P/\sqrt{3}$ requires $p\ge27/32$.
[Six Lean lemmas](Spacing.lean) check the area identity, the two
average inequalities' consequence, scale elimination and the three
conditional bounds. The mesh, statistical and physical premises
above are separate.

**Forecast control.** Give each meeting its seam midpoint. For a
longest chain of $m$ layers the route between home centres takes
$L+(m-1)l/2$. Allowing the first and last legs to reach loop vertices
gives a sufficient budget $(m+1)l/2$ for the contact schedule. That
would allow 19, 16, 15 and 20 whole gauge steps when rounded up.
[Try 1 through 24 steps](spacing_control.py) at the nominal
calibration with the gain on the first only. Every extra-step model
loses on the second measured loops. The smallest log losses are
64.81, 51.11, 48.81 and 54.72 to two decimals
([all controls](spacing_control.json)). Changing the record timing,
source model or calibration requires a new test.

## Reproduce from the eight deliveries

Run at the repository root with the [dependencies](../../../requirements.txt).

~~~sh
p=model.candidate_laws.unison_spindle
for part in spacing twins patches spacing_control
do
  python -B -m "$p.$part"
done
python -B -m pytest -q model/candidate_laws/unison_spindle/test_spacing.py
lake env lean model/candidate_laws/unison_spindle/Spacing.lean
~~~
