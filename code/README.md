# OPH Executable Evidence

This directory contains the certificates, simulations, exact finite
calculations, public receipts, and experimental adapters behind the OPH paper
stack and runnable model. The papers and model contracts state their respective
claims. These artifacts let a reader recompute the
finite and numerical parts, inspect their inputs, and see which physical bridge
each result requires.

The Unison family of [repair laws](../model/candidate_laws/README.md) is the leading candidate
family. Its reference law is the
[Unison Spindle law](../model/candidate_laws/unison_spindle/README.md), which the executable model
runs, and its control is the [Unison Loom law](../model/candidate_laws/unison_loom/README.md); the
two differ only in the free turn of each home's hand. In these laws observers reconstruct
effective field descriptions of their own records, a three-dimensional reconstruction with
gravity is shown only conditionally, and holographic decoding into three dimensions is work in
progress. Other laws are under investigation, and the final law, the one that unifies the theory
and discharges all premises, has not been found. The search for it is work in progress. This
directory contains supporting component calculations; their source-specific hypotheses are
stated individually.

The strongest artifacts are small and exact: finite repair checks, the
twelve-port coefficient algebra, exterior Standard Model branching, anomaly
arithmetic, and interval uniqueness certificates. Larger simulations test
whether the same architecture survives scale, noise, refinement, and physical
readout. A simulation is evidence for its declared branch. It does not replace
the theorem or physical carrier named by that branch.

## Main Routes

| Surface | What to inspect |
| --- | --- |
| [`../model/candidate_laws/unison_spindle/`](../model/candidate_laws/unison_spindle/README.md) | The executable model: the Unison Spindle law, its settled spheres and the journals that named homes receive |
| [`../model/candidate_laws/contrast_memory_spherical_v1/`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/contrast_memory_spherical_v1/README.md) | The contrast-memory comparison law: the binding theorem, particle stability on agreed records, bound objects, port response and the unrecovered collar |
| [`consensus/`](consensus/) | Finite patch-net repair, schedule independence, and reference-architecture benchmarks |
| [`geometry/`](geometry/) | Screen incidence, modular clocks, event reconstruction, causal cones, and Einstein-branch receipts |
| [`m1_operational_clocks/`](m1_operational_clocks/) | Massive charged flights, all-band speed bounds, resolved local reads and an observable moving clock |
| [`a5_closure/`](a5_closure/) | Exact twelve-port $A_5$ coefficient algebra and gauge-closure checks |
| [`P_derivation/`](P_derivation/) | Pixel fixed-point maps, interval contraction, uniqueness, and provenance |
| [`cosmology/`](cosmology/) | Radial-lift, clock-certificate, posterior-chain and cosmology postdiction calculations |

## Supporting Modules

| Surface | Role |
| --- | --- |
| [`collar_alignment/`](collar_alignment/) | Boundary-collar alignment checks |
| [`maxent/`](maxent/) | Finite maximum-entropy reconstruction |
| [`edge_sectors/`](edge_sectors/) | Edge-sector and transport calculations |

## Quick Reproduction

The repository-level [reproduction guide](../REPRODUCE.md) gives the clean-clone
environment and mandatory checks. The commands below are short entry points
into the main evidence families.

Run the finite consensus benchmark from the repository root:

```bash
python3 code/consensus/reference_architecture_benchmark_suite.py
python3 -m pytest code/consensus/test_reference_architecture_benchmark_suite.py
```

Settle the stored runs of the reference law again, compare them with the records, and run the
tests of the law and its readings:

```bash
python -m model
python -m pytest -q model/candidate_laws/unison_spindle
```

The geometry suite is available through:

```bash
python3 -m pytest code/geometry/
```

Generated JSON receipts under `runs/` and `runtime/` are evidence artifacts when they are tracked beside the producing script and test. Local caches, virtual environments, logs, and archives are not repository material.

## License

The code in this tree is licensed under [Apache-2.0](LICENSE). The main [LICENSE](../LICENSE) gives the repository-wide licensing map.
