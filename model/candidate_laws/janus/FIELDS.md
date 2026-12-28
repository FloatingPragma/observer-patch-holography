# The order and fields that Janus observers can read

At version 15, observer 79 can compare the signed replies of all 80 homes,
the cells that keep journals on this sphere.
It can also tell which replies had to precede a given delivery. Two
compatibility results follow. A curved spacetime with three spatial
dimensions can reproduce that order. A classical field on a surface can
describe the replies as they reach each observer. These are separate
constructions. Neither requires a full theory of quantum measurement.
Janus is a candidate. The final law has not been found.

[Janus rule](SPEC.md) · [Scorecard](SCORECARD.md) · [Received journals](records/books.json) · [Reconstruction](fields/readings.py) · [Results](records/readings.json)

## 1 · Settlement and comparison

The [collection test](fields/collect.py) uses seeds 321 and 881 on the
20- and 80-home screens and reserves seed 20261224 on 80 homes for a
prediction. A seed repeats the first twenty homes' own reply triples
across sizes. The two sizes therefore share some data. Three
orders of ready work give the same journals and local clocks on each
opening. Each home answers three requests, then seals its own replies
and the receipts from its neighbours. Subsequent versions collect entire
seals. The final collections agree at all homes.

Observer 19 on 20 homes and observer 79 on 80 can reconstruct the
contacts from these seals. A receipt includes the author's replies up
to the one in question. Match that sequence to the start of an author's
list and check the reciprocal receipt at the corresponding slot. Every
match is unique in these trials and agrees with the supplied addresses.
Repeated identical sequences could make the match ambiguous elsewhere.

## Exclusive pairs

In an [order test](signed_delivery/README.md), five marked events on
the reference law give at most nine of the ten possible exclusive
pairs. The bound follows from the one ordered journal at each home.
Both screen sizes attain it. A supplied memory experiment after v1
uses the two contact verdicts to route later records. On 80 homes
two observers then share 25 pairs of eight marked comparisons.
A [light return test](../../evaluation/universes/FIVE_IMAGES.md)
gives a way to distinguish surface explanations if the observers can
establish optical reachability.

## Consensus order

**2b · Which events depend on one another?** Count a reply once, however
many copies arrive. Draw arrows along each home's three replies to its
seal, from each reply to its questioner's seal, and from the preceding
collections of a home and its neighbours to its next collection. Every
arrow increases the version number. No chain can return to its start.
Following all chains gives the [least order](../../../Lean/EventAlgebra/ObserverProtocol.lean#L108-L133)
containing these dependencies.

Let $B(i,r)$ denote home $i$'s collection at local version $4+r$, with
$r=0$ at its seal. Each step copies complete seals one contact farther,
so $B(i,r)$ precedes or equals $B(j,s)$ exactly when $r+d(i,j)\le s$,
where $d$ counts contacts. [Pooled observers](../../../Lean/Geometry/PatchObserver.lean#L60-L97)
agree on every seal they share. An earlier reply at slot $k$ reaches
$B(j,s)$ exactly when the radius-$s$ ball at $j$ contains the author or
one of its questioners at slots $k$ through 3. Those later questioners
also receive the reply. The reader checks these descriptions against
the dependency chains at every delivery.

| Homes | Last version | Events preceding every final collection | Events across all histories | Ordered pairs | Incomparable pairs |
|---:|---:|---:|---:|---:|---:|
| 20 | 9 | 80 | 180 | 8,400 | 7,710 |
| 80 | 15 | 320 | 1,200 | 313,620 | 405,780 |

The common past contains every reply and seal. The larger order includes
local deliveries whose dependencies observers can infer from the copy
rule. Nobody receives every other observer's last tick. Applying the
distance formula to the three reply ticks would give a false prediction.
Home 1 can write its second reply before home 0 writes its first.

## Curved spacetime

[Reconstruct and export the causal set](CAUSAL.md) from one final book.
The example checks every pair, distinguishes the receiver’s causal past
from the common history and fits the modular intervals on supplied paths.

**2b · Can a curved 3+1D spacetime preserve even the absences of causal
links?** Give each event a coordinate $t$ equal to its version in this
construction. Let $T$ be the last version and $\lambda=(T+1)/(T+2)$.
Replace every arrow by an undirected edge of length $\lambda|\Delta t|$.
For ordered events a forward path attains distance $\lambda\Delta t$.
For incomparable events, put the earlier coordinate first. Any path
must run backwards by at least one tick, so its length is at least
$\lambda(\Delta t+2)>\Delta t$. The [distance calculation](fields/geometry.py)
checks all distinct pairs on both screens. The smallest gap to the
threshold is [at least $1/(T+2)$](records/geometry.json).

To make a smooth three-dimensional space, take one three-sphere per
event and remove one open ball for each incident edge. Give the resulting
chambers matching round product collars and scale them until their
diameters sum to less than $1/(2(T+2))$. Join the collars by cylinders
of the edge lengths with round two-sphere sections. Mark one point in
each chamber. Collapsing chambers to vertices and cylinders to intervals
cannot increase distances. Conversely, lifting a shortest graph path
costs at most the sum of chamber diameters in extra travel.

With spatial metric $g$ and spacetime metric $-dt^2+g$, a causal path
can join two events exactly when their spatial distance fits the forward
coordinate gap. The margin above preserves every comparison. The round
sections give positive sectional curvature in their tangent planes.
The construction allows moving observers. It supplies a metric from the
order and assigns no duration in seconds to a tick.

## What if listeners conceal the time stamps?

In the [two-route experiment](fields/transit/README.md), each listener
publishes two sums per addition in scrambled order. Across calibration
openings the sums reveal the ordered contacts. From the sent signs the
reader predicts every sum on 32 reserved openings per screen, including
the arrivals at homes 78 and 79 on 80 homes. The [clock test](fields/transit/CLOCK.md)
shows how waiting for the last neighbour can hide unequal intervals.

## Arrival field

The [two-sign detector](PAIR.md) keeps each sign in its requested port
and tests the winding of the projected commands. The scalar below counts
their products. A change of probe can alter the former while preserving
every reading of the latter.

**2a · Can observers predict replies and totals?** Each home reports two
signs to a neighbour. Their product is the decision. The home retains
the requested direction on agreement and its opposite on disagreement.
Given successive requested unit directions $q_k,q_{k+1}$ and decision
$a$ on the first, the [comparison rule](MEASUREMENTS.md) gives the next
decision $b$ probability
$(1+ab\,q_k\cdot q_{k+1})/2$. With third replies withheld from the
predictor, observer 79's version 15 on the reserved opening gives all
17 certain signs on repeated axes. Across distinct axes the more likely
sign occurs 50 times in 63 trials. Independent ideal draws predict
45.59 with standard deviation 3.55. Each author counts once.

Let $M_j$ be the sum of home $j$'s three signed decisions. At $B(i,r)$,
observer $i$ sums $M_j$ once per complete seal to get $U_i(r)$. The
increase $S_i(r)$ counts arrivals at exactly $r$ contacts, with
$S_i(0)=M_i$. On 20 homes at seed 321, observer 0 reads successive
increases $-1,3,-2,4,1,1$. At version 6 its three neighbours' increases
sum to 8. Each origin at distance 1, 2 or 3 contributes respectively
twice, once or once to that sum. The observers can therefore recover
the withheld version 7 increase as $8-2(3)-(-2)=4$.

This counting argument predicts all 200 next increases on the two
20-home runs. [Two controlled openings](fields/control.py) on 80 homes
give observer 0 identical journals through version 6 and identical
histories of totals at its three neighbours. Yet its version 7 increase
is [10 or 8](records/control.json). The neighbours need finer information.
Keeping origin addresses and dividing each outward contribution among
the neighbours that carry it gives all 2,640 next increases in the
three 80-home runs. This is a comparison across observers.

## Continuum limit

**2a · What does the field describe?** For the finite screens use the
[smooth surface construction](../../archived_laws/unison_spindle/CENTRED.md#a-curved-surface-fits-the-whole-public-import-order)
on the contact graph. For distinct home points its distance $D$ lies
strictly between $d-1$ and $d$. Choose $\epsilon>0$ below half the
smallest gap $D-(d-1)$. At each home place a smooth bump of integral
$M_j$ supported within $\epsilon/2$. Integrate their sum over the ball
of radius $t+\epsilon$ about the receiver. At integer $t=r$ it includes
exactly the bumps at $d\le r$, giving $U_i(r)$ even at the seal.

A separate limit uses the [triangular refinement](../../archived_laws/hinge/screen.py).
Subdivide each original edge into $K$ equal pieces, with $K$ a power of
two. There are $N=20K^2$ homes. Use $t=r/(2K)$ on each receiver's
delivery clock. In a flat face chart with unit axes at 60 degrees,
two steps between like orientations give one of six lattice moves.
The resulting travel norm is

$$H(a,b)=\max(|a|,|b|,|a+b|).$$

Each two-step move costs $1/K$. Adjacent lattice directions spanning
the displacement attain that norm by interleaving their steps. An
unpaired contact changes the distance by $O(1/K)$. Thus within a flat
chart, away from the twelve original corners, the delivery balls
converge to hexagons. Unfolding across a regular edge preserves $H$.

Assume fresh independent uniform requests and independent ideal probes.
Averaging a request with its opposite makes each next decision fair
given the past. The $M_j$ are independent, centred and have variance
three. For any finite collection of readings, every linear combination
of $U_i(r)/\sqrt{3N}$ is a sum of independent terms bounded by
$O(N^{-1/2})$. Its variance converges by area counting. The central
limit theorem gives a Gaussian field with covariance equal to the
fractional area shared by the two balls. This statement concerns
finite collections of readings under the specified ensemble.

Inside a flat chart a hexagon has coordinate area $3t^2$ out of ten
on the surface. Shifting by $t$ along one axis leaves overlap $t^2$.
At $t=1/8$ the predicted variance and covariance are 0.0046875 and
0.0015625. The [mesh counts](records/geometry.json) at $K=128$ give
0.0048370 and 0.0016632. These larger meshes test incidence alone.

**A local equation.** In a flat chart the limiting field $U$ integrates
spatial white noise over expanding hexagons. For each of the six vertices
$v$ of the unit hexagon there is a direction of translation. Before the
front reaches a corner of the original icosahedron, the field satisfies
the following equation in the sense of distributions for $t>0$.

$$
\prod_{v\in V}(\partial_t+v\cdot\nabla)U=0,\qquad
V=\{\pm(1,0),\pm(0,1),\pm(1,-1)\}.
$$

Indeed the spatial Fourier transform of the hexagon indicator is a sum
of phases $\exp(-it k\cdot v)$ with coefficients independent of $t$.
The divergence theorem reduces the integral of the plane wave to line
integrals on the edges. Each gives a difference of endpoint phases when
the wavevector $k$ has nonzero projection along every edge. The product
annihilates each phase, and the identity extends by continuity in $k$.

For a finite check, let $S_v$ shift the receiver by one lattice move
and $L$ take its reading two versions earlier. At $K=32$ the
[directional test](fields/stencil.py) applies $\prod_{v\in V}(1-S_vL)$
to cumulative ball indicators. [Each source coefficient](records/stencil.json)
cancels for both triangle orientations at radii 12 through 17. Expanding
the product recovers a cumulative total from 52 earlier totals at nearby
receivers. One observer need not possess all 52 at the preceding tick.

The field describes the spread of received information. In a paired
20-home simulation at seed 321, changing one probe at home 0 reverses all
three of its replies in observer 19's version 9. Holding later probes
fixed leaves the other 19 authors' own replies unchanged. An independent
response in those authors would distinguish propagation of a disturbance
from delivery of its record.
