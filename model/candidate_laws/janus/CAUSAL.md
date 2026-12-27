# Which events can a Janus observer put in causal order?

**2b · Janus v1.** At version 15, home 79 on the 80-home sphere can reconstruct
1,200 events from its final book and the delivery rule. Of these, 760 belong
to its own causal past including that record. All 80 homes share 320 events.
A smooth curved spacetime with three spatial dimensions and one time dimension
preserves every causal comparison, including every absence of a link.

Janus is a research candidate. The final law has not been found.
[Rule](SPEC.md) · [Field and order](FIELDS.md) · [Reader](fields/causal.py) · [All pairs](fields/geometry.py) · [Tests](test_causal.py)

The [dimension test](DIMENSION.md) gives an exact three-coordinate reader for
these collections. It also excludes a faithful flat chart in two spatial
dimensions while retaining a curved surface alternative.

## Repeat the measurement

Run from the repository root in the [model environment](../../README.md).
These examples use screen home numbers. The first repeats the opening in
the [pair experiment](PAIR.md). The second tests the larger sphere.

```sh
python -m model.candidate_laws.janus.fields.causal --homes 20 --seed 1044 --observer 19 --order 2 --export causal20.json
python -m model.candidate_laws.janus.fields.causal --homes 80 --seed 2012 --observer 79 --order 2 --export causal80.json
python -m pytest -q model/candidate_laws/janus/test_causal.py
```

Omit `--export` to print just the summary. Export requires a new path.
Choose order 0, 1 or 2 to change which ready home runs next.
Each command runs [the native law](law.py) through settlement. It passes only
the specified receiver's final seals, identity and last version to the reader.
After the reconstruction, it compares every predicted collection and version
with the other homes' actual histories. Ambiguous reciprocal matches stop
the reconstruction.

| Opening | Scope | Events | Strictly ordered pairs | Incomparable pairs |
|---|---|---:|---:|---:|
| 20 homes, 1044 | Common past | 80 | 240 | 2,920 |
| | Home 19 through v9 | 130 | 3,090 | 5,295 |
| | All histories | 180 | 8,400 | 7,710 |
| 80 homes, 2012 | Common past | 320 | 960 | 50,080 |
| | Home 79 through v15 | 760 | 82,617 | 205,803 |
| | All histories | 1,200 | 313,620 | 405,780 |

Count each unordered pair of distinct events once. An ordered pair has
one possible direction. The common past contains the three replies and
seal of each author. A later collection belongs to a particular receiver.
Its existence can follow from the delivery rule even if nobody else receives
that collection.

## Read the causal set

The event at home $h$ and local version $v$ has integer identifier
$hT+v-1$, where $T$ is the final version. Each entry `[a,b]` in
`dependencies` means event $a$ is required before event $b$.
The strict partial order is their transitive closure. The exported
520 or 4,000 arrows include some implied by others.
`arrivals[h][r]` lists authors whose complete seals first reach $h$ at v$4+r$.

1. Match each received prefix with the author's own pages. Check the
   reciprocal prefix at the matching slot. This gives the contacts and
   their order without consulting the simulator's addresses.
2. Draw an arrow from each reply to the next local record and to its
   questioner's seal. A seal requires all three local replies and all
   three incoming receipts. For the next collection use the preceding
   collections of that home and its three neighbours.
3. Every arrow strictly increases version. Take the union of the preceding
   histories along these arrows. This gives the least dependency order,
   as in [ObserverProtocol](../../../Lean/EventAlgebra/ObserverProtocol.lean#L108-L133).
   Intersect the final pasts for the shared history.
4. Independently check reachability against contact distances. For collections,
   $B(i,r)$ precedes or equals $B(j,s)$ exactly when $r+d(i,j)\le s$.
   An early reply also travels in the prefixes delivered to later questioners.
   Applying the collection inequality to the three reply versions would
   misorder them. See [consensus order](FIELDS.md#consensus-order).

To reconstruct again without a new run, pass the recorded final book to
the same reader. This example checks the export against the reconstruction.

```python
import json
from pathlib import Path
from model.candidate_laws.janus.fields.causal import reconstruct

data = json.loads(Path("causal20.json").read_text())
answer = reconstruct(data["seals"], data["receiver"], data["last_version"])
assert all(answer[key] == data[key] for key in answer)
```

The book digest covers the native replies, seals and collections.
`order_sha256` covers the ordered list of dependency arrows. Different
pages can give identical arrows on the same contacts.

## A curved 3+1 realization

Use the version as a coordinate $t=v$ in this construction. This choice
aligns labels for the embedding. It supplies no measured synchronization.
Write $A=T+2$ and $\lambda=(A-1)/A$.

**Finite test.** Give each arrow an undirected edge of length
$\lambda|\Delta v|$. For a pair with coordinate gap $d\ge 0$, a directed
path has length $\lambda d$ and no shorter undirected path exists.
For incomparable events every path runs at least one integer step
backwards, so its length is at least $\lambda(d+2)>d$.
The smallest separation from the cone threshold is at least $1/A$.
The reader uses integer distances before multiplication by $\lambda$ and
compares every pair against both the dependency closure and the record
formula. The bounds are rational.

**Smooth construction.** At each event take a round three-sphere, remove
one disjoint small ball per incident edge, and give the openings matching
round product collars. One can use the same small opening radius at every
event since the degrees are bounded. In disjoint annuli change the radial
warping function smoothly to a positive constant at the opening.
Keep a round interior patch and choose a marked interior point. Scale all
chambers by the same factor until each intrinsic diameter is at most
$\delta=1/(2TA)$. Join each pair of matching openings with a cylinder of
the assigned edge length and their common round two-sphere cross section.
This yields a smooth compact spatial three-manifold with metric $g$.

Collapsing chambers to vertices and cylinders to intervals cannot increase
length. This keeps all incomparable pairs outside the light cone. Lifting
a directed path costs at most $T\delta$ extra since it visits at most
$T$ chambers. Ordered pairs remain strictly inside. For the spacetime metric
$-dt^2+g$ a future-directed causal curve exists exactly when spatial
distance is at most the forward time gap. Projecting a causal curve gives
the necessity, and traversing a shortest spatial path gives the converse.
Map each event to its marked point at its version. The resulting injection
has gap at least $1/(2A)$, or $1/22$ and $1/34$ in the examples. The round
patches have positive spatial sectional curvature. The export specifies
lengths and bounds for a family of smooth realizations.

**Observer clocks.** It is possible to fit the modular duration of every
successive pair of home records as well. Set $u=\pi/(6\log 3)$, one step
of the hand in modular parameter units. Scale all spacetime lengths and
coordinate times by $Au$. Then consecutive home positions are at most
$(A-1/2)u$ apart. A path of length $\sqrt{A^2-1}\,u$ fits between them
by adding a short excursion and return to a shortest path. Traversing it
at constant speed over coordinate duration $Au$ gives proper duration
$\sqrt{A^2u^2-(A^2-1)u^2}=u$. Joining these piecewise timelike paths
matches all the discrete hand intervals. Their trajectories and scale are
chosen for compatibility. No measurement of free fall enters this argument.

**Control.** Give the cylinders length $|\Delta v|/3$ instead. If $j$
asks $i$ its first question, the path from $i$'s first reply through
$j$'s seal to $j$'s third reply costs $4/3$ plus at most three chamber
diameters. This is less than the version gap of two. The replies are
incomparable, so this choice fails. The export names these events in
`short_tube_control`.

**Physical scope.** The same construction works with two-dimensional
chambers and circle collars. The finite order admits curved four-dimensional
spacetime. Selecting three spatial directions and a physical metric needs
independent ranges, bearings or free trajectories on the same histories.
The construction does not infer a continuum density, an Einstein equation
or gravitational dynamics. See [geometry requirements](SCORECARD.md).
