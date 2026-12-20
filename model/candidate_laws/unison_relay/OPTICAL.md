# How much time can the response take?

**2b · The order in which homes import records misses a measured influence.**
On a selected [Relay](README.md) history, a change of one local detector
draw on write 3 affects a meter two contacts away on write 4. Both
directions work around the same input. We ask which static geometries
could describe these comparisons, allowing the clocks arbitrary offsets.
The pressure and clock bounds below are requirements on one interpretation.
No interior clock or pressure was observed.

## Which causal comparison do the observers agree on?

Take pair 2, the first of the [64 selected-prefix pairs](fresh.json)
that changed the transfer. Hold the incoming phase at zero and run four
complete spheres with local uniform inputs 0.01 or 0.99 at the reads at 5
and 14. On this preparation both values straddle the threshold at each site.
Every other input through that write is fixed. All twenty receivers on
each run agreed on its active record. Both trial orders produced the same
commitments. [Plan](SIGNAL.md) · [Reader](signal_pair.py) · [Results](signal.json)

| Signs at 5 and 14 | Order at 19 | Local word at 5 facing 19 | Local word at 14 facing 19 | Close at 5 | Close at 14 |
|---|---|---|---|---:|---:|
| + − | 14, 5, 9 | 40 | 28 | 4.38345 | 0.28593 |
| + + | 5, 14, 9 | 28 | 40 | 3.38345 | 1.28593 |
| − − | 5, 14, 9 | 28 | 40 | 3.38345 | 1.28593 |
| − + | 5, 14, 9 | 28 | 40 | 3.38345 | 1.28593 |

Word 28 records $(1,0)\to(0,1)$ and 40 records $(1,1)\to(1,1)$.
Compare the first row to the second and third separately. A single change
at either home changes the other home's own fourth word and meter. The
last row checks that the effect depends on the other input. This is a
dependence on a local random outcome under controlled interventions.
It gives no ability to choose an outcome in operation.

The [commit rule](../unison/versions.py) copies previous roots. At write 4
the parents of 5 are 5, 1, 15 and 19 at write 3. Those of 14 are 14, 13,
19 and 10. Neither list contains the opposite endpoint. The [hop order](../unison_spindle/CENTRED.md)
is exact for these imports. The dependence runs through the calculation of
19's next order and the subsequent comparisons within that write.
A physical reconstruction must also allow these influences. This is a
distinct experiment from [Loom's loop reports](../unison_loom/PHASE_COPIES.md).

## How were the distances calibrated?

Use the [existing action ruler](../unison_spindle/SPACING.md) and the
[second-write trace test](../unison_thread/one_write/GEOMETRY.md) on the
ordinary Relay starts. Home 0 has both reports after delivery on seven
of twelve starts. The other five settled at write 1. Count each origin
reading once. The existence of the second report is decided before its
loop noise is drawn. That noise never sets the priority.

Using the opening contrasts and the first contact words, predict the
four real loop channels on the second write. Starting from the measured
initial pulses $U$, calculate their loop force $B$. The trial next link
is $U\exp(-pB)\exp(dJY)$ with signed gain $J$, central generator $Y$,
kick times drift $p$, and common angle $d/6$ free over a full turn.
The supplied noise variance is three. At $p=1/9,d=1/3$, the residual
sum in variance units was 353.44 on 336 real components (upper tail
0.246). The independent endpoint calculation uses the reciprocal words.
[Plan](RULER.md) · [Reader](ruler.py) · [Fit](ruler.json)

The supported interval using the specified 100:1 likelihood cutoff is
$0.04012$ to $0.18519$ on $0\le p\le2$. The calculation uses 2,592
intervals and 1,536 phases with the existing second derivative bounds
and a numerical margin. Each cell's likelihood is compared to the fixed
reference. This is a retrospective comparison within the prescribed family.
It does not include calibration uncertainty or values outside the search.

For the geometric interpretation, identify one active reference interval
$\pi/(6\log 3)$ with one boundary proper period, and choose units where
light travels one unit in that period. Assume the same isotropic action
sets the optical scale and the same chart applies to the selected controls.
For 20 homes its area gives the following areal radius.

$$
 R^2=\frac{3\sqrt3\,20}{16\pi}\frac{2}{9p}, \qquad R\ge1.57511 .
$$

Place point stations at the projected triangle centres. The direct
Euclidean chord between the two sites is $2R/\sqrt3$. Each chord to
19 has length $R\sqrt{2-2\sqrt5/3}$. The regular chart supplies these
angles. The seven ordinary histories supply the common calibration, so
this is an ensemble test of its transfer, not a range determined on a
single history.

## A clock and stress constraint on static interiors

Suppose both controlled effects are causal transmissions in the same
static ball. Let $a,b$ be offsets of the two boundary clocks. If each
third sign is first available at that tick and the opposite reading must
be available by its fourth, the travel time $D$ in each direction obeys

$$
 D\le 1+b-a,\qquad D\le1+a-b.
$$

Thus $D\le1$. If signs can become available one entire interval earlier,
$D\le2$. These budgets are per end-to-end trip. Adding a bound for an
early send at each end increases the budget by the mean of the two
allowances. The route through 19 assumes that its decision has to
take place at that station. The direct bound allows it anywhere. These
are counterfactual comparisons across the controls, never a round trip
that one home actually timed. [Finite inequalities](Timing.lean)

Take $c=1$, increasing areal coordinate $r$ from a regular centre, and
no exterior shortcut. Normalize the static lapse $N(R)=1$ and assume

$$
 ds^2=-N(r)^2 dt^2+dr^2/F(r)+r^2d\Omega^2,\qquad
 F=1-2Gm(r)/r>0,\qquad N>0 .
$$

For nonnegative mass the spatial line element dominates its Euclidean
counterpart. Every causal path therefore costs at least its straight
chord divided by $\max N$. A route via 19 costs at least the sum of
the two chord bounds. Write $L$ for the applicable total chord and
$B$ for the time budget. Necessarily $\max N\ge L/B$. Thus a weak
variation of clock rates cannot explain the one-period comparison
under these assumptions.

**Conditional Einstein implication.** Include any cosmological term
in total density $\rho$ and radial pressure $p_r$. For the static field
equations see [Dev and Gleiser, equations 7–8](https://arxiv.org/pdf/astro-ph/0012265#page=4).
In this notation
$$
 m'=4\pi r^2\rho,\qquad
 (\log N)'=\frac{G(m+4\pi r^3p_r)}{r^2 F}.
$$
Whenever $L/B>1$, the lapse must decrease somewhere on the way to the
wall. Consequently **somewhere $p_r<-\bar\rho/3$**, where
$\bar\rho=3m/(4\pi r^3)$. If the radial null energy condition
$\rho+p_r\ge0$ also holds, then
$(\log(N/\sqrt F))'=4\pi G r(\rho+p_r)/F\ge0$.
Writing $C=2Gm(R)/R$ gives $N^2\le F/(1-C)\le1/(1-C)$ and
$C\ge 1-(B/L)^2$.

**A sharper comparison.** Additionally take nonnegative density
nonincreasing outwards. Then $m(r)/r^3\ge m(R)/R^3$, so
$F\le F_0=1-Cr^2/R^2$. The optical metric is bounded below by
$$
 \frac{dr^2/F+r^2 d\Omega^2}{N^2}
 \ \ge\ (1-C)\left(\frac{dr^2}{F_0^2}+\frac{r^2d\Omega^2}{F_0}\right).
$$
Put $a=R\sqrt{(1-C)/C}$ and $u=\operatorname{artanh}(\sqrt C r/R)$.
The right hand side becomes $a^2(du^2+\sinh^2u\,d\Omega^2)$ with
$a\sinh u_R=R$. The hyperbolic cosine rule bounds travel on a leg
of chord $l$ below by $2a\,\operatorname{asinh}(l/(2a))$. Sum the legs.
This expression increases with $R$ at fixed angular endpoints and $C$,
decreases with $C$, and tends to $l$ at zero compactness. The comparison
is attained geometrically by constant density with $p_r=p_t=-\rho$,
$N^2=F_0/(1-C)$ on the interior. That special case is a mathematical
extremum. The experiment supplies neither this equation of state nor a
boundary matching condition.

| Route | Budget | Minimum peak lapse | Necessary compactness with radial NEC | Also with nonincreasing density |
|---|---:|---:|---:|---:|
| Direct | 1 | 1.819 | 0.698 | 0.97556 |
| Via 19 | 1 | 2.248 | 0.802 | 0.99557 |
| Direct | 2 | 1 | 0 | 0 |
| Via 19 | 2 | 1.124 | 0.209 | 0.87696 |

Values rounded to nearest. [Threshold calculation](optical.py) ·
[Brackets](optical.json) · [Independent cosine check](test_relay.py).
The Lean file checks the finite clock and algebra steps. The optical
metric proof above is analytic. These are necessary conditions within
the stated calibration. They do not establish a compact object or
gravity in Relay. Different station support, time-dependent geometry,
a different physical clock, a different field ruler, or an order computed
without a local signal at 19 changes the comparison. A direct distance
test with earlier availability already allows flat space.
