# LSS 202 topology preparation

The topology packet fixes the owner addresses and labeled records that each pair of neighboring observers can compare. It preserves the Mamenas–Visser level-202 gateway rule and supplies a reusable sparse layout for the aligned eight-shot formation. A core of radius (r) scored for (t) sweeps needs a topology out to radius (r+t).

Run from the `reverse-engineering-reality` root with the registered formation protocol. The command uses the donor center from the [long-slice audit](../../../candidate_laws/mamenas_visser/openwave/row_11/long_slice/audit.json).

```sh
PROTOCOL='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
CENTER=56601947985446557142046047589214066294664252941931586740751162929564500292164119447400570899889168912278343529357548623758
python -m model.experiments.mamenas_visser_formation.lss202_geometry.topology \
  "$PROTOCOL" "$CENTER" 64 topology-r64.npz --compare-reference 6241
python -m model.experiments.mamenas_visser_formation.lss202_geometry.topology \
  "$PROTOCOL" "$CENTER" 256 topology-r256.npz --workers 4 \
  --extend topology-r64.npz --compare-reference 256
```

Sorted address shards share their ancestor calculations through bounded per-worker caches. Each shard certifies its labels independently. The packet stores the common address prefix once, followed by per-owner address suffixes, ring distances, neighbor indices, reciprocal slots, and native port labels. At a radius of 256 about this donor, the arrays occupy 25 bytes per owner in memory and the compressed packet uses about 7.1 bytes per owner on disk. The stored protocol and geometry-source fingerprints bind the packet. An extension requires matching inputs and reuses the existing owner certificates, while recomputing the ring graph for the enlarged radius.

The compiler uses 1152-bit outward rounding to check triangle orientation, reciprocal slots, shared corner enclosures, and the negative radial component. See the [archived geometry checker](../../../candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/level202_gateway/check.py).

The sum of one candidate's three lower score bounds must exceed the upper bound of every competing distinct-port triple. For an unconstrained row, at most two labels are excluded by other rows, so retaining its three highest scores suffices to maximize the sum. To bound all competitors, fix a changed label in turn and maximize over the other two rows. An unresolved owner raises an error. The packet records the smallest certified lower gap.

`Topology.load(path).as_slice()` exposes a packet to `dynamic_slice.evolve`. The regression test compares recorded source words, eight-shot sign banks and both detector words between the packet and the reference layout.

```sh
python -m pytest -q model/experiments/mamenas_visser_formation/lss202_geometry/test_topology.py
```
