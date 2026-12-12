# Which material readings survive a quarter split?

[Allowing arbitrary free field waits](ORDINARY.md) · With a sharp starting divergence the ordinary material and collar comparisons agree across all unequal splits. A bridge control explains why the preparation and route matter.

**All of the grouping signs survive.** In the [two-opening experiment](../../row_13/field_tags/README.md)
the observers recover (32,33,35), (17,14,15), (70,29,31) and companion
19 by occupancy and exchanges. Replace zero and whole by quarters while
keeping the parent, all colours and the vacancy fixed. This leaves the
preparation balanced and preserves the complete reduced material comparison
at opening. It changes what 19 reads electrically on its only contact.

This is a retrospective control. The release supplies the Level 1 graph.
Both the comparison and the new five-contact test below use fresh copies.
Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

## An invariance for adaptive questions

Let $N$ be load and $C$ the indicator of a colour single. Both add across
a contact and are conserved separately by every [primary term and full exchange](../../../electric.py#L30-L59).
Let the double have response $D\ne0$, the two weak singles $0,D$,
the vacancy zero and each colour $-D/3$. For any real $r\ne0$ take

$$ q'=r q+(1-r)\frac D2(N-5C/3). $$

Only the weak responses change, to $(1-r)D/2,(1+r)D/2$. For example
$r=1/2$ gives quarters. The two doubles and six colour tips still sum
to zero on the connected closed graph. No compensating charge is needed.

Start with common sharp link readings. Park field evolution. On each
coherent history collect the final vector of unread oriented link changes
$J$, adding all visits to each link. Include separately any intermediate
copies retained outside the material reader. Define $L,K$ by doing the
same with transfers of load and colour occupancy. Then

$$J'=rJ+(1-r)\frac D2(L-5K/3).$$

Fix a recorded history of answers. Suppose all alternatives that can
interfere at this history have the same $L-5K/3$. Equality of their
unread link words is then identical under both writers. Keep the same
material amplitudes, including all phases. For any proposed next answer,
expand its probability into pairs of histories. Each cross term is
multiplied by the inner product of the final link words, one for equal
words and zero otherwise. Every multiplier is unchanged. This proves
equality of each complete record probability when the condition holds
at every terminal history, including early stops. An adaptive choice
uses the same next question after the same recorded prefix. The argument
also applies to each prefix where the condition holds. Randomized
protocols follow by conditioning on the reader's private draw.

This result needs no equality of link values between writers. It assumes
sharp orthogonal link words, identical material operations and no action
that uses a link value to drive a phase or a decision. It makes no
claim for free field waits, radiation, calibrated work, or changing the
preparation's absolute balance. Matching only the final loads at the
owners does not guarantee the same transfers on every link.

## What the check covers

[verify.py](verify.py) checks all 49 inputs to both operations. It then
runs both service orders on the [six-colour source](../../row_13/field_tags/study.py#L132-L172).
The only eligible openings are 32–70 and 17–19. Each order gives 48 colour
words times 16 strict terms. Among the $768^2$ ordered pairs of histories
per order, quarters change zero link coincidences. Halves change 442,368.
The last count concerns possible interference terms. The grouping signs
alone need not detect halves.

The [terminal reader](../../../coupled/coupled_run.cpp#L245-L267) also
uses coincidences. A held stock returns in the same block, so its complete
round trip has zero net load and colour transfer. For a formed weak pair
the formation transfers a fixed load, and the round trip a net zero load.
The check compares every within-block incoming and outgoing label, both
orientations and both shared and distinct routes. Quarters preserve all
five coincidence tables. This calculation does not use the separate
coherent collar trial.

## A smallest exception on this graph

On another copy place a double at 3, colours at 0, 2, 4 and vacancies
elsewhere. The only eligible opening is 3 to 1. Keep both coins and both
weak orders. At 1 prepare an equal coherent choice between idle and
five booked full exchanges around **1–25–66–28–18–1**. The other four
sites are vacant. Restore the control apparatus without retaining which
route ran. Observer 1 compares the plus frequency to an idle reference.
The coherent choice and its phase calibration are supplied.

Both arms return exactly the same material labels. The route moves one
unit of load around the cycle. The link change on each traversed edge
has magnitude equal to the single's response relative to vacancy.
On a sharp opening the plus probability is one for zero response and
one half otherwise. Thus the unselected frequency is **3/4** for either
whole assignment, **1/2** for every split with two nonzero responses.
Retaining a copy of the routing choice also gives **1/2** on the
registered assignment. The registered writer supplies the zero.
The apparatus tests its consequence without observing an electric number.

For closed exchanges returning each stock to its starting place, any
nonzero difference of link changes has zero divergence. Its support must
contain a cycle, as removing leaves rules out a nonzero flow on a forest.
The shortest enrolled cycle has five edges. This is a minimum in distinct
contacts for that class on this graph. The [six-contact two-exit test](../route_order/README.md)
uses different routing and also checks the partner.

Run from the research root. Omit `--archive` for the pinned local copy.

~~~sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_01.common_shift.verify --archive
~~~
