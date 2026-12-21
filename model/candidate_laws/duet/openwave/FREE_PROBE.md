# Can the second sign detect the first through free motion?

**2a · A local one-sided discriminator on the unchanged Duet law.**
Release two signed deviations under the ordinary offer process. One
probe observes only its first handoff and the next question at its
new holder. Its scored second movement is impossible if the other
sign is like it or absent. For an opposite sign the hit probability
is at least $2.46609993\times10^{-6}$ on the specified preparation.
No source history is selected by the detector. A rational lower
bound for every rotated placement of this preparation is
$1.86470271\times10^{-6}$.

[Executable](free_probe.py) · [Receipt](free_probe.json).
Run `python -B -m model.candidate_laws.duet.openwave.free_probe`
from the repository root. These are finite predictions of the
native lottery. The exact obstruction covers every unrestricted
history, and the positive calculation sums every irrelevant offer
and unused answer in a specified set of successful histories. No
new releases were sampled.

## The probe's own test

Begin on L0 with a probe double at 6, a source sign at 0, and
single loads elsewhere. The two signs are either like (both
doubles) or opposite (vacancy at 0). Repeat by reversing both
signs. The blank control has a single at 0. Start with zero
signed edges, upper ray $e_4$ at all homes, prices
$Q_0=Q_1=4$, $Q_2=Q_6=3.5$ and all others 3. The total spare
reserve is three work units. No offers are scheduled after opening.

The probe is identified by its opening at 6. Observer 6 scores
zero unless its very first question is a successful odd exchange
moving its sign to 0. Thus any wait, reserve comparison, face
comparison, different load comparison, hold or strict repair
on that first question is a miss. On a hit the new holder 0
checks its very next question, including waits. Score one if
it is an odd transfer moving the same sign to 1. All other
questions, including strict cancellation, score zero. The
receiving end on a handoff answers with its previous hand;
the probe's subsequent own question reads the transported hand.
The two matched transfer keys let observers 6 and 0 identify
the score using their local versions. The probe never checks
where the source went, its work or phase tag, the current signed
edges, or any earlier locator reading. No time at 1 or 2 is
assigned from 6's clock.

This tests the response of a distinct already released carrier.
The [earlier direction controls](EQUAL_RANGE.md),
[face-mediated comparison](DEFLECTION.md) and
[controlled signed payment reader](LOCATOR.md) use prescribed
or matched source histories or later probe operations. Here the
source and probe offers are all ordinary, and the detector's
criterion is fixed before the release.

## 1 · Why a like source cannot give the hit

The [Duet continuity and work identities](../SPEC.md) are

$$De=a-a_{\rm opening},\qquad
\sum_i[Q_i+(a_i-1)^2]+\sum_\ell e_\ell^2=\text{constant}.$$

Here D has positive incidence at the lower end of each contact.
Before the first question of 6 there has been no operation
involving that home. The edge 0–6 is therefore still blank.
Every face change affecting that edge would involve both its
endpoints, including 6, and would have been an earlier question.
The same statement holds for any load or reserve comparison
that could change 6's price or position. Its incoming reserve
must still be 3.5.

Let $t=\pm1$ be the probe sign. Suppose the source is like t.
Such a pair cannot create or cancel a load deviation under the
native rule. Thus the total load cost is two throughout this
prefix. With reserve at least 3 at every home, the current
squared edge cost is at most the opening spare work, three.
The same bound below works whenever the spare work is less than
five. If 6's first question successfully moves its probe to 0,
then the source has left 0 and the probe has yet to arrive. Just
before that question, therefore, $(De)_0=-t$. The other two
incident edges of 0 are 0–1 and 0–4. Since 0–6 is zero,

$$t e_{01}+t e_{04}=-1.$$

If $t e_{01}\ge1$, then $t e_{04}\le-2$, making squared edge
cost at least $1^2+2^2=5$. This contradicts the available work.
Consequently $t e_{01}\le0$ before the probe arrives. The
first crossing writes a blank edge, costs one work unit and
carries the probe's reserve from 3.5 to the floor at 0. No
ordinary question can change its newly relevant price or its
0–1 edge before its next own question, since any such action
must involve 0.

If that next question proposes moving the probe from 0 to the
single at 1, the lower-address gain is $-t$ and the total
work cost is

$$W=1-2t e_{01}\ge1.$$

The moving sign's own carried account cannot fund its half of
this cost from the floor. Raising only the neighbour's reserve
would leave the guard blocked. If the other like sign is at 1,
the comparison is instead quiet. In either case the scored odd
transfer cannot occur. The proof allows arbitrary intervening
source paths, face releases, recorded turns, reserve transfers
and waits under the unrestricted law. It does not require the
source to retain any particular ray. The same contradiction
holds for a vacancy probe and vacancy source. If the source is
absent, every edge stays blank until the probe's first transfer,
so $W=1$ at its next attempted 0–1 move and the hit is also
impossible. The receipt checks the native absent-source refusal
for both probe signs at the specified opening prices.

## 2 · A positive lower bound for an opposite source

Use the opposite source sign $-t$. There are histories with the
source taking 0→1 then 1→2, both paid blank-edge moves. Its
first move leaves source and new single each with 3.5. The
second leaves both its next participants at 3. Home 0, now
single, still has 3.5 at the probe's first question. Keep that
6→0 crossing and the subsequent 0→1 crossing of the probe.
The latter is on the edge written by the source. It has
$e_{01}=t$, so the probe at floor pays

$$W=1-2t^2=-1.$$

Both its own and its neighbour's reserve become 3.5. The
source has reached 2, so this is a genuine movement to a single,
not cancellation. The hit is visible to the two probe holders
even if they never receive the earlier source tags.

For the lower bound match the four successful load settings as
next questions for their relevant participants. The two middle
moves 1→2 and 6→0 have disjoint endpoints and are allowed in
either order. Each is required before the final 0→1 comparison
by its own participant's record. No choice between the two
orders is made by the detector. Their address probabilities can
be added because they exhaust the two possible replay orders
of these four matched contacts. Intervening proposals omitting
all participants with pending questions cannot affect the
required accounts and hands. Those proposals have total weight
one when summed to the next required address. No clock interval
is assigned to that sum.

Each oriented load setting has proposal probability
$x=13/1200$. The probabilities of touching the pending sets
for the displayed four-home path are

* $A=7/20$ for the union $\{0,1,2,6\}$ before the first or
  either middle question.
* $B=67/240$ for the remaining three after either middle
  comparison.
* $C=5/24$ for the two final participants.

The address factor for the union of the two orders is exactly

$$\frac{2x^4}{A^2 BC}=\frac{28561}{7386750000}
=.00000386651775138.$$

The native source-step calculation retains each possible sharp
phase tag 0, 3 or 4 at the single left behind, with its actual
conditional probability. On the upper-only incoming hands the
work filter is scalar, so all work outcomes are summed. The
probe's two moves also sum every subsequent work and phase
outcome. The hand departing on a sign stays within its original
upper block. The other hands' possible receiving-single tags
can affect later readiness, so the program carries each of
those branches separately. This calculation of a subset of
the free hits gives

| Source sign | Probe sign | Clean route probability | All-history hit |
| --- | --- | ---: | --- |
| − | − | .00000246609993 | 0 |
| − | + | .00000246609993 | At least .00000246609993 |
| + | − | .00000246609993 | At least .00000246609993 |
| + | + | .00000246609993 | 0 |

In the like case the same matched questions can complete with
all ready but the last move is refused. No hidden source-tag
condition is used in that verdict. Reversing the source and
probe signs together leaves all these probabilities unchanged.
A rigorous conservative lower bound can also keep only the
source's two upper tags 4. Their probabilities exceed $9/10$,
since for every native doublet port the overlap of $e_4$ with
its turned ray is at least $\cos^2(\pi/12)>9/10$. All eight
participating ready answers then have upper hands. At prices
4, 3.5 and 3 their ready probabilities exceed $29/32$, $15/16$
and $31/32$ respectively, using $\gamma>2.5$ and $e^{-x}>1-x$.
The product of the lower bounds on the retained answers and
both source tags gives

$$\frac{28561}{7386750000}
\left(\frac{29}{32}\right)^2
\left(\frac{15}{16}\right)^4
\left(\frac{31}{32}\right)^2
\left(\frac9{10}\right)^2
=\frac{16827527966769}{9024241684971520000}.$$

The exact rational bound avoids relying on rounding in the
conditional probability calculation.

## 3 · Other probe directions and spare work

The local obstruction uses only three incident contacts and
integer divergence. At any trivalent origin $a$, choose two
neighbours $p,b$ as the initial probe and its next target.
The untouched $p$ edge is blank until that first probe question.
For a like source which has vacated $a$, the two other inward
incidence contributions $u,v$ satisfy $u+v=-t$. If $tu>0$,
then $tv\le-2$ and total field cost is at least five. The
scored second displacement is impossible for every spare-work
budget below five, given the probe's opening price 3.5.

For the positive preparation choose any further neighbour $c$
of $b$ distinct from $a$ along the path $p,a,b,c$. The L0 graph
has no triangles, so these are four distinct homes. Put the
same opening prices 3.5, 4, 4, 3.5 on them respectively.
Rotate both signs through all these directed paths. All 240
choices have the same address factor above. The code checks
1,920 classical branches for both sign choices and additional
reserve at $c$ of zero or three halves. The latter gives total
spare work 4.5. With up to three extra opening halves anywhere
except the probe, the clean opposite route stays affordable.
The same matched branch retains positive probability, with
all its upper-hand prices at most 5.5. Thus the general bound
for those extra-budget preparations is the address factor times
$(13/16)^8(9/10)^2>5.94\times10^{-7}$. This proves the
same one-sided discriminator on the stated three-to-less-than-five
work range. At a budget of five the local squared-cost
obstruction by itself gives no further exclusion.

**OW-01 and OW-20.** In the one-sided two-body test a hit can
identify the source as opposite to the independently prepared
probe. A miss alone is ambiguous. With independent initial
repetitions the chance of missing all opposite-source hits is
at most $(1-L)^n$ for the proved per-opening lower bound $L$.
The proof concerns native signed load, the measured work budget,
integer ledger and receiver's next movement. It provides a
passive sign-sensitive coupling without a booked field survey.
It leaves a directional, written-work explanation possible.
Physical electric charge, independently calibrated spatial
range, momentum and the far-field Coulomb strength remain open.
