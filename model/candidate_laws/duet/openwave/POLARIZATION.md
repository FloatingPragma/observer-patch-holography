# Can polarization change a later paid motion?

**2a · A doublet polarization changes the chance of a later signed
transfer after its carrier has cancelled.** Before that cancellation,
every record of the free law is insensitive to its polarization. The
native analyser at the strict encounter can recover the distinction,
and its prepared output affects whether a third sign obtains the
reserve needed for its next move. The third sign's motion probabilities
give a two-axis polarization comparison, even when all work
and phase outcomes in the cancelling pair are hidden from the reader.

[Executable](polarization.py) · [Receipt](polarization.json).
Run `python -m model.candidate_laws.duet.openwave.polarization`
from the repository root. These are computed finite probabilities on
matched native histories, without sampling or a changed law.

## 1 · The carriers and the independent receiving gate

At L0 open a sign $s$ at 0, its opposite at 2, and a separate double
at 9. Other loads are single, seams are blank, and all reserves are
3 except 0, 1 and 18 at 3.5. All hands are $e_4$ except the sign at 0,
whose preparation varies within the upper doublet D. Repeat for
$s=+1$ and $s=-1$, leaving the independent double at 9 unchanged.

Keep these matched local records of the ordinary offer process:

1. A successful move of the first sign from 0 to 1 on the first
   questions at those homes. Keep the native work tag 3 and phase
   tag 4 on the new single at 0. The tested hand travels to 1.
2. The next question at 1 is the first at 2, a strict repair. Use
   either of its settings, testing each separately. Both homes end
   single with reserve 3.5. Sum every work and phase answer on
   that strict question.
3. The next question at 2 is the first at 9 and pays half a unit from
   2 to 9. Then the next question at 9 is the first at 18 and moves
   the double from 9 to 18. Both ends of each comparison must be ready.
   On the last move sum all receiving-single detector outcomes.

The signed pair's two-unit field cost and free reserve after the strict
repair agree for all polarization preparations. The hand being tested
receives the analyser at 2. Before the payment, the proposed 9–18
move is refused even on a both-ready branch: the double at 9 is at
the reserve floor. The payment makes the move affordable. On a hit
the two half-units at 9 and 18 pay one unit for the new signed edge.
The independent double persists. Observer 18 can read its arrival,
the shared field record and the payment by matching the texts of
those local histories. Its own first tick at that meeting certifies
the comparison, with its previous hand. The earlier ticks of 0, 1,
2 and 9 are on their respective clocks.

The matches omit all unrelated proposals, using the state-independent
chance to touch any home whose required list is pending. Other first
questions, waits and failed actions score zero. On the matched
strict histories the probability per opening before selecting any
of its work or phase answers is .00046550053 in both sign arms and
both settings, independent of the input polarization. The receipt
keeps both the conditional gate probability and the complete joint
probability per opening. There is no assumption that these rare
routes dominate the unrestricted release. In particular, an encounter
involving the other double would be a miss here.

## 2 · Calibrate the movement detector separately

Write $p=e^{-(3-\gamma)/16}$, $q=p e^{-1/32}$ and
$g=e^{-3.5/16}$ for the empty upper, half-funded upper and half-funded
ground ready probabilities. In a separate preparation supply only
the double at 9, reserve halves at 2 and 18, and the native phase
tag ray $t=0,3,4$ at 2. Other hands are upper. Use exactly the last
two matched comparisons above. Their respective directed-offer
probabilities, divided by the chances of touching the pending homes,
are $f_P$ and $f_M$. On tags 0 and 3 the donor's ready probability is
$(g+q)/2$, on 4 it is $q$. The joint score therefore has predictions

$$G_0=G_3=f_P f_M\,p q^2 (g+q)/2,\qquad G_4=f_P f_M\,p q^3.$$

| Donor tag | Payment score | Move given payment | Joint score |
| --- | ---: | ---: | ---: |
| 0 or 3 | .005100332 | .046571929 | .00023753229 |
| 4 | .005516680 | .046571929 | .00025692241 |

The executable obtains these independently from the native instrument.
The probe's own per-payment motion probability is the same on each
preparation. The gain comes from the payment gate at 2. The erased
ledger of the calibration and the two earlier nonblank seams of the
live preparation give the same calibrated response at those matched
prices and tags. Neither of the latter two seams is the probe's edge.

On the strict encounter of two D hands the work tags have the same
scalar probability vector $(2/15,2/15,11/15)$, independently at the
two ends. The strict joint sign is global. If the incoming travelling
ray at its analyser has probability $P_4$ on $e_4$, then the other
possible answers 0 and 3 each have probability $(1-P_4)/2$. Their
retained outputs are the prescribed mixed-block rays, with equal
score weights. Summing those sharp branches even when their labels
are hidden yields the subsequent observed score

$$G=G_0+(G_4-G_0)P_4.$$

This reads the polarization through a later actual payment and
signed movement. The calculation constructs all native strict
Kraus branches, sums every work and phase label, and separately
runs the post-encounter instrument for each positive phase branch.
On a chosen phase tag, the observed gate probabilities agree with
those of the calibration regardless of the source input. Inference
of $P_4$ from the later score uses only the independently read gain
and offset. The raw strict phase probability provides a held check.

## 3 · Two effective analysing axes

For each strict setting prepare the six canonical doublet rays,
with Bloch vectors along the three positive and negative coordinate
axes. Infer $P_4$ solely from the subsequent payment-and-motion
score. Let $b_k=P_4(k+)-P_4(k-)$ for each coordinate k. The inferred
vector $b$ has unit length. It predicts the held input
$(2,1+i)/\sqrt6$ in D by $P_4=(1+b\cdot u)/2$, where $u$ is its
prepared Bloch vector. The held predictions agree with the native
phase and subsequent motion probabilities within $10^{-12}$.

| Initial sign | Strict setting | Held predicted phase 4 | Held payment-and-motion score |
| --- | ---: | ---: | ---: |
| + | 0 | .45123491 | .00024628179 |
| + | 1 | .74456422 | .00025196948 |
| − | 0 | .06569199 | .00023880607 |
| − | 1 | .28448570 | .00024304850 |

In either sign arm the dot product of the two inferred analyser axes
is .63819660, yielding angle .87864280 radians. This matches the
independent registered port-0 prediction
$\cos(\pi/3)+(1-\cos(\pi/3))M_{0z}^2$, since the two settings differ
by a turn of $\pi/3$ about the doublet port axis. The common launch
turn cancels in the comparison of axis angles. The preparations
supply the Bloch-frame polarization calibration. This is an
internal rotation relation measured by two later native records;
a physical spatial rotation and an angular-momentum unit remain open.

Next prepare an orthogonal pair of D rays along the normalized part
of the setting-1 axis perpendicular to the setting-0 axis. This
choice is fixed by the previous calibration. The two rays give equal
phase and gate probabilities at setting 0, including the whole
joint distribution of the strict phase answers. Change only the
native strict setting to 1. The phase-4 difference becomes
.76987343 and the conditional gate difference becomes .00001492794.
For either initial sign the two complete motion scores per opening
are approximately $1.11610\times10^{-7}$ and $1.18559\times10^{-7}$,
compared with the common value $1.15084\times10^{-7}$ at setting 0.
The contrast is an exact finite prediction, with a small absolute
joint rate. The signed-field increment conditional on movement is
identical throughout. Only its probability changes.

## 1 · Scope of the equivalence before and after strict

The earlier [surviving-sign analysis](CARRIED_CURRENT.md) identifies
the full linear response of a lone sign. The D-only invisibility
extends to any number of other signed loads before the **first
strict involving this particular tracked hand**. At every such
history the incoming readiness filters act as scalars on D, the
turns preserve D, the signed link phases act as scalars there, and
a moved sign exchanges hands with its neighbour. Native phase and
work analysers on an odd exchange act only on the new single.
Equal-load comparisons leave the tracked hand at its home. Other
repairs and other signs' detectors have probabilities independent
of the chosen D polarization. Induction on the matched histories
therefore gives equal probabilities of every record before the
tracked strict, including which encounter first occurs and all
its preceding clock answers, payments and field records. This
proof allows arbitrary other legal hand preparations.

At the tracked strict, with its ray still purely in D, the joint
sign acts on the partner as $I-2D$ regardless of the carrier's
polarization. The operation remains factored on this input. Given
any specified preceding history and port setting, the only native
record that sees the D orientation at that comparison is the sharp
receiving analyser on the transported hand. Its four other effects
on this sector are the split of the complementary projector into
0 and 3 and zero on 1 and 2. Scalar work tags carry no polarization
contrast. All resulting branch states at that home are the specified
analyser rays. Consequently two input polarizations with the same
$P_4$ for the chosen history and setting give the same complete
strict outcome distribution and the same probabilities of all
subsequent histories. The analyser has erased the distinction for
that setting. The two different settings in the control above test
this implication and its limited domain. A varied turn history can
select a different analyser axis.

This adds a post-cancellation effect within D to the
[central-phase exclusion](BACKREACTION.md). Merging phase replies 0
and 3 still keeps reply 4 distinct. A scalar link phase or strict
joint sign is invisible to the D orientation on this preparation,
while a change of D polarization can change the population of reply
4, hence the subsequent local clock and motion scores. Suppressing
these replies in a reader leaves the analyser's native backaction
in the process.

**OW-05, OW-06 and OW-20.** The new records identify a transported
polarization, an internal two-axis response and an effect on another
sign's paid motion through a strict measurement. The moving source
survives up to that measurement but is consumed there. The causal
intermediate is the measured local phase ray and its readiness, with
a separately funded movement. There is no polarization-dependent
work or force on the surviving sign before that strict encounter.
A magnetostatic dipole with a Larmor response on the same persistent
source, a spatial spin and angular momentum normalization, and a
calibrated far-field electric potential remain open. The
[rotation comparison](ROTATION.md) still lacks the required
full-turn relative sign. This result tests one actual route by which
polarization affects a later shared field reading; it supplies none
of those additional physical calibrations.
