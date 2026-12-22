# Audit of the Mamenas–Visser level-202 cut

The archived LSS is a finite neighborhood of the registered spherical
carrier. Its geometry, native ports, and contact records check out on the
archived cut. The same construction has an exact gateway-port ambiguity
elsewhere on the sphere. The two choices give different observer readings
in a matched local comparison.

## Surface and wiring

The carrier is a closed triangulated surface. Each of the 20 root triangles
undergoes 202 four-way refinements using normalized spherical midpoints.
Each final triangle owns a complete echosahedron with 12 ports, 30 internal
seams, and 20 local faces. Each of its three sides is shared with a neighbor
and assigned its own gateway port. There are $20\cdot4^{202}\simeq
8.26320\times10^{122}$ owners on one surface layer. There are no interior
owners, radial stacks, or volume cells. An effective spatial geometry is
inferred from observer histories and requires its own clock and range
calibration. [Carrier census](../../../executable_model/spherical_carrier.py) ·
[Archived formation](../README.md#carrier-and-finite-implementation)

The cut is a ball in shortest gateway hops about one exact level-202
address. Breadth-first traversal keeps all native links between included
owners, along with the reciprocal slot and port at both ends. Missing
neighbors occur only on the outer ring. Gateway labels come from the three
full three-dimensional chords to the neighboring triangle centers. The
assignment maximizes the sum of the three directional scores over distinct
ports. A 1,152-bit interval calculation certifies orientation, shared
corners, the reciprocal slots, the signed radial component, and the unique
winning assignment. In a pilot control, removing the radial term made each
of 32 sampled assignments unresolved. The native chord rule resolved all
32. [Topology compiler](topology.py)

The stored pilot has 140,914 initialized owners at radius 306. A fresh
enumeration matched all 422,742 endpoint neighbor and reciprocal-slot
entries against address recursion. There are 210,681 internal gateway
links in the cut and 1,380 missing ends on ring 306. The 30 internal seams
match the registered USB protocol and give the icosahedral incidence
graph. Independent midpoint vertex identities reproduce every triangle
edge gluing on whole levels 0 through 4.

The main archive starts 80,318,710 owners at radius 7,317 and reports
79,268,446 at radius 7,269. Its center is in base face 1. Exact subdivision
coordinates put the center at least $3.06\times10^{59}$ owner hops from a
base-face edge. The archive therefore has the unlabelled adjacency of a
regular honeycomb patch, with its port labels certified on the sphere. The
closed sphere has 12 fivefold triangulation vertices. The corresponding
owner rings are pentagons, and the other owner rings around triangulation
vertices are hexagons. These mesh corners are geometric features of the
carrier. [Main run receipt](../../../candidate_laws/mamenas_visser/openwave/row_11/large_slice/aws_run.json)

## Checks across root faces and corners

A radius-four cut about one level-202 descendant next to each of the 30
root edges tested crossing between original faces. The descendant is near
one third of the way along the edge, selected by alternating the two
halves under refinement from the lower-address root. Twenty-six cuts
passed gateway certification. The four refused root pairs were 1–2,
6–15, 8–18, and 11–12. On each admitted cut the compiled kernel and the
fixed-wall density solver agreed on every word through three sweeps on a
radius-one core. This compares 10,296 endpoint comparison bytes and 7,488
detector bits across 104 reported owners. The two solvers share the
registered preparation and addressed comparison draws.

The 12 additional radius-four cuts are centered on the lowest-address
triangle incident to each original icosahedral vertex. All 12 contain the
correct five-owner ring. Independent midpoint identities confirm their
triangle gluings, including the links across root faces. Every one of those
cuts reaches an unresolved gateway-port assignment. Among the 60 triangles
directly incident to the 12 original vertices, 44 port assignments certify
uniquely and 16 remain unresolved under the current rule. [Independent
edge and density checks](../../../candidate_laws/mamenas_visser/openwave/row_11/long_slice/audit.py)

### Exact ambiguity with a clock consequence

The radius-one cut about owner 0 reaches owner $4^{202}$ in root face 1.
Its slot 2 meets slot 0 of owner $2\cdot4^{202}$ in root face 2. The
port triples at the first end are $(8,0,2)$ and $(8,0,3)$. At the second
end they are $(0,2,8)$ and $(1,2,8)$. Interval bounds exclude every other
assignment. Reflection through global $z=0$ exchanges the two triangles
and their descendants. The center chord is parallel to global $z$, so its
component on the local horizontal axis $z\times n$ is exactly zero. The
tied port directions differ only in that horizontal coordinate. The tie
persists at higher precision.

Choose opposite sharp sectors and the same four-negative bank at that
contact. The antipodal port pairs $(2,1)$ and $(3,0)$ give zero departure
probability for both prepared hands. The nonantipodal pairs $(2,0)$ and
$(3,1)$ give conditional departure probabilities of about 5.1873% and
14.6652% in the two hands. These are predictions of the booked rotation
with the registered aligned frames, calculated before sampling the two
readers. The bank-count law is the same in all four choices. Extending to
the whole sphere requires a declared port choice at this symmetry or a
record-invariance proof for the observable being claimed. The current
simulator refuses the cut. [Registered rotation](../reference.py) ·
[Native clock calibration](../../../candidate_laws/mamenas_visser/SPEC.md#time-read-from-local-seam-completions)

In a second comparison, each endpoint first runs its 30 registered internal
services from the addressed preparation. Both arms then use the same
sweep-zero gateway draws. Port pairs $(2,0)$ and $(3,0)$ record shared bank
bytes 33 and 35 respectively. Here the ambiguity reaches the comparison
tape itself as well as the clock.

The refusal and the clock comparison can be replayed from the RER root.

```sh
PROTOCOL='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
.venv/bin/python -B - "$PROTOCOL" <<'PY'
from pathlib import Path
import sys
import numpy as np
from model.experiments.mamenas_visser_formation.dynamic_slice import read_protocol, rotation
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import build_topology
from model.experiments.mamenas_visser_formation.reference import X, Y

protocol = read_protocol(Path(sys.argv[1]))
try:
    build_topology(protocol, 0, 1)
except ArithmeticError as error:
    print(error)
    assert int(str(error).rsplit(' ', 1)[-1]) == 4**202
else:
    raise AssertionError('expected an unresolved port assignment')

for p, q in ((2, 1), (3, 0), (2, 0), (3, 1)):
    turn = rotation(p, q, 4)
    readers = [1 - abs(np.vdot(hand, turn @ hand))**2 for hand in (X, Y)]
    print((p, q), readers)
PY
```

## What the cut reproduces

Each booked sweep performs the 30 internal services first, then one
matching of gateways on distinct ports, then both stations' readings. A
dependency crosses at most one gateway per sweep. Starting with radius
$R+T$ includes the entire causal region for $T$ sweeps of records in radius
$R$. After each sweep the outer ring has served every contact that can
affect the next inner ring. Induction gives the same core sector words,
shared comparison banks and polarization readings as any full-sphere
continuation with matching preparation, port labels, frame, bookings and
draws in that region. This uses the declared product preparation and local
schedule. [Sweep implementation and overlap checks](../LSS202.md)

A fresh radius-two replay at one, two, four, and eight sweeps matched the
independent fixed-wall density solver with two extra rings. Removing the
required ring in the one-sweep run changed 10 out of 330 endpoint bank
bytes. An earlier halo-removal control changed 61 detector words in four
sweeps. The main archive and the independent smaller reference agree on
all 647,856 endpoint bank bytes and 471,168 detector bits compared in their
48-sweep overlap. The main evolution uses binary64 and records the minimum
draw-to-threshold margin. This is record-level agreement on the replayed
comparisons and an exact dependency argument for the schedule.

Whole-surface observables can use distant return paths, all 12 pentagons,
global modes, and the complete capacity. Any observer claim about those
effects needs the relevant causal region and a calibrated readout. The
archive records service counts and polarization at booked sweeps. A native
elapsed-time measurement uses calibrated material hands on the actual
route. Some registered antipodal contacts give zero material rotation even
when comparison signs fluctuate. [Silent level-202 gateway
benchmark](../../../candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/level202_gateway/README.md)

## Readings at an open edge

The LSS omits a gateway booking if the other owner is outside the available
layout. A missing link contributes no comparison with an exterior stock.
Each active owner still runs all 30 internal bookings, including owners in
the current outer ring. The halo method only scores the protected core.
Treating the cut as a complete carrier removes those exterior overlap
constraints and comparison records. A restriction of an already completed
full-sphere history retains whichever of its records are visible under that
restriction. [Booking kernel](../lss202_cpu/kernel.cpp) ·
[Terminal readout in the OPH simulation certificate](../../../../paper/reality_as_consensus_protocol.tex)

In an eight-sweep control on the enrolled level-202 center, we removed all
three exterior links and kept the same initial sector word and addressed
draws. The independent fixed-wall solver recorded negative signs in 201 of
240 internal banks. The two readers' coincident port counts were 2, 8, 8, 5,
9, 6, 5 and 5. Restoring the protected eight-ring neighborhood changed 7 of
16 station words. At port 0, the open-edge arm recorded 33 nonzero internal
settings. The finite internal-clock formula converts those settings to
28.305 reference visits at $s_* = \sqrt{2}$. That duration estimate uses the
recorded settings and the existing calibration. It would take a new
spin-analyzer read to weigh the material hand independently in that arm.
[Independent solver](../../../candidate_laws/mamenas_visser/openwave/row_11/long_slice/audit.py) ·
[Internal clock calibration](../../../candidate_laws/mamenas_visser/SPEC.md#time-read-from-local-seam-completions)

A second eight-sweep control puts the wall at radius two and compares it
with the protected radius-ten layout. At the six edge owners, the same
formula applied to the 72 port histories gives five smaller durations,
seven larger durations and 60 equal durations, to $10^{-12}$ reference
visits. The shifts range from $-0.355$ to one reference visit. The two arms
also differ on 18 of 96 station detector words at those owners.

An observer with a missing exterior route can lose radar replies or records
needed to reconstruct distant events. The missing route supplies no
calibrated duration. A completed record can still contain ordered internal
events and changes, as the internal service and detector readings illustrate
in this finite control.
