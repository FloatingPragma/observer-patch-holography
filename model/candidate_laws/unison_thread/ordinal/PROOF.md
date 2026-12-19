# A topological test using only which two return first

[Recorded comparison](README.md) · [Stricter Euclidean test](FLAT.md)

## 2b · A surface cannot realize all ten pairs

Let five distinct targets $q_i$ occupy a fixed geodesic metric
space. Assume the metric induces its usual topology. An order
at source $x$ must be compatible with

$$
 L_i(x)=d(x,q_i)+b_i .
$$

Each $b_i$ is arbitrary and fixed for that target. A reciprocal
round trip can absorb the factor two by rescaling. The labels
can result from a different nondecreasing map at each source
applied to all five values there. Every strict comparison of
labels must therefore also hold for $L$. The claim concerns
only those strict inequalities.

Suppose every pair $i,j$ has a source $x_{ij}$ at which both
come strictly before all other targets. Draw an edge from
$q_i$ to $q_j$ by joining shortest paths to $x_{ij}$. On the
part going to $q_i$ from $x=x_{ij}$, at any intermediate
point $z$ and outside target $k$,

$$
 L_i(z)=L_i(x)-d(x,z)<L_k(x)-d(x,z)\le L_k(z).
$$

The analogous inequality holds on the part going to $q_j$.
At any point on the edge **all minimizers** belong to the
two ends of that edge. Two edges with no common end therefore
cannot meet. The argument also works if only the graph of
shortest paths is specified. No uniqueness of a path, local
bearing, flatness, or identification of a unit of distance
enters.

On a plane or sphere this would draw the complete graph on
five vertices without any crossing of independent edges.
For completeness, the following parity proof allows edges
with common ends to meet away from those ends.

1. The five vertices and ten continuous edges form a finite
   drawing. Compact disjoint edges have positive separation.
   Take sufficiently close piecewise geodesic approximations
   in ordinary chart coordinates, preserving disjointness
   for independent edges. On a sphere these finite arcs miss
   a point, so project to a plane. Approximate and perturb
   slightly to a polygonal drawing in general position.
2. Replace each edge by its straight segment, keeping its
   ends. The three independent edges form a closed triangle
   of paths. The old and new edges together form another
   closed path. In the plane two closed polygonal paths
   intersect an even number of times in general position,
   counting crossings with multiplicity, since each crossing
   changes inside parity. Thus straightening preserves the
   parity of the total number of independent crossings.
3. For a straight drawing on five points in general position,
   each convex set of four contributes one crossing. Each
   nonconvex set has exactly one point inside a triangle
   on the other three. For each point, the number of triangles
   on the other four containing it is even. A ray from it
   avoiding all vertices crosses their boundaries an even
   number of times in total because each side occurs twice.
   The number of nonconvex sets of four is therefore even.
   There are five sets of four. The number of independent
   crossings is odd.

This contradicts the drawing with disjoint independent edges.
The obstruction also holds for a disk or a planar network
with fixed shortest paths. It leaves other topologies,
time-dependent propagation, different outgoing and returning
routes, path-specific waits and failure of direct detection open.

## An upper bound with flexible geometry

For the leading pairs alone take a regular tetrahedron and
its centre. Take a source at the midpoint of a vertex and
the centre to select that pair. For an outer pair take the
source far enough in the direction of their midpoint from
the centre. [Tests](test_ordinal.py) verify all ten.

For an arbitrary **single table** of finitely many distinct
sources and targets with no overlap of the two sets, a stronger
existence statement holds. Place the addresses in a ball in
three dimensions in general position. Straight segments from
each source to each target give an embedded complete bipartite
graph, since a crossing of independent segments would put
four points in a plane. Give the edges lengths in $[1,2]$
strictly ordered by the recorded scores at each source.
Any indirect path between the same endpoints uses at least
three edges. The direct edge is shortest.

Here is how to realize the strict rankings with a smooth,
positive optical index. Take a smooth function $n_0$ starting
with a small positive constant, so that its integral on each
segment is below that segment's assigned length. Add a
nonnegative smooth bump supported near an interior point of
each edge, avoiding every other edge, scaled to make its
integral exact. Choose a smooth nonnegative $\psi$ vanishing
exactly on the union of the segments. For example take the
product over segments of their squared distance to the
supporting line plus two smooth penalties positive only
beyond the ends of that segment, using $\exp(-1/s)$ for
$s>0$ and zero otherwise. The optical index is

$$
 n_M=n_0+M\psi,\qquad M>0 .
$$

As $M$ grows, the shortest lengths converge to the graph
lengths. They increase and are bounded above by the edge
paths. For any sequence tending to infinity take near-shortest
paths parametrized with constant ordinary speed. Since $n_0$
has a positive lower bound, their ordinary lengths and
Lipschitz constants are bounded. A subsequence converges
uniformly in the closed ball. Its limit stays on the graph,
since any excursion away from the graph would traverse an
ordinary interval with $\psi$ bounded below and growing
optical cost. Length in $n_0$ is lower semicontinuous under
this convergence, by taking the supremum over partitions
of sums of distances. The limit therefore costs at least
the graph distance and at most the limit of optical costs.

There are only finitely many strict gaps. A single finite
$M$ suffices for all of them, also in the open ball since
the graph and approximating direct paths lie inside it.
The metric $-dt^2+n_M^2 d\mathbf x^2$ would give these
rankings for direct light with stationary sites and immediate
reflection, or with equal waits. **This geometry was fitted
to the ordering.** Neither a controlled response, a gravitational
field equation nor any other measurement follows from this
freedom. A planar contact network with changing service order
is outside the static comparison and generates these very
opportunities under Thread.
