# Re-pin M10 from Interval Echo to Reciprocal Seam

Please adopt **Reciprocal Seam** as the executable candidate for future M10 tests. The proposed pin is `97abf81d868bea3e3a4753302094804e4798afdd`, release `20261201-versioned-v3`. The current pin and its reviewed results remain part of the Interval Echo record at `09f062f77f7f540f2783f128ae6314c5d8b818ea`. Future Reciprocal Seam results will be reviewed on their own source in separate row PRs. [Proposed candidate](https://github.com/FloatingPragma/observer-patch-holography/tree/97abf81d868bea3e3a4753302094804e4798afdd/model/candidate_laws/reciprocal_seam) · [Current OpenWave pin](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/openwave/xperiments/m10_oph/research/m10_theory_canonical.md#1-specification-of-record-and-the-pin)

## Why make the change?

We introduced Reciprocal Seam to put **a simple local material repair and a numbered history of shared observer records on the same executable construction**. This lets a reviewer trace an agreed reading from the comparison that produced it through the later observers who acquire it. Future M10 tests can start from that common process.

In the material rule, both neighbours must enroll before a comparison. A double next to a vacancy produces two unit loads with a shared weak correlation and an oriented seam record. A quiet comparison restores the staged material. The service records the outcome, and a booked transfer can carry the original stock and its reference. [Original repair design](https://github.com/FloatingPragma/observer-patch-holography/blob/df6f9356ac17a335f8bb100c82e6e9683d2ac4f0/model/candidate_laws/reciprocal_seam/SPEC.md#native-operations-and-local-measurements) · [Proposed law](https://github.com/FloatingPragma/observer-patch-holography/blob/97abf81d868bea3e3a4753302094804e4798afdd/model/candidate_laws/reciprocal_seam/SPEC.md#material-repair-and-booked-measurements-inherited-from-v2)

The numbered journal extends that rule. Each observer starts with its own tagged reading, compares the previous versions available from its enrolled neighbours and appends each newly learned fact with its origin and supplier. Previous versions remain readable. A comparison that adds no origin seals the journal. On the fixed enrolled graph, version `r` contains the readings from origins up to `r` links away. Observers can check how an agreed fact arrived and when their local view became complete. The version numbers order record acquisition. A separate material comparison supplies elapsed-time readings. [Versioned release](https://github.com/FloatingPragma/observer-patch-holography/blob/4f0dc0847d8df5ded7025698ce2cc5f6282ca6aa/model/candidate_laws/reciprocal_seam/SPEC.md#renewal-of-an-observer-record) · [Replay and agreement check](https://github.com/FloatingPragma/observer-patch-holography/blob/97abf81d868bea3e3a4753302094804e4798afdd/model/candidate_laws/reciprocal_seam/experiments/causal_order/VERSIONED_REPAIR.md)

## Replay the proposed source

Check out the proposed RER commit and run this command from its root. The completed-journal cut for observer 3 exposes the numbered receipts on the registered 320-observer sphere.

```sh
python3 -B -m model run --law reciprocal_seam --observer 3 --round 3
```

At the registered seed `2026120113`, observer 3 starts with its own reading, receives 316 new origins over 25 updates and seals at version 26. The command emits the journal with each supplier address and previous version. [Run and replay register](https://github.com/FloatingPragma/observer-patch-holography/blob/97abf81d868bea3e3a4753302094804e4798afdd/model/candidate_laws/reciprocal_seam/v3/RUNS.md) · [Public observer records](https://floatingpragma.ai/experiments/lss202-data.html#reciprocal-seam-v3)
