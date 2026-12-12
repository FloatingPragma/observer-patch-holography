# Hypotheses of the finite implication

| Input or implication | Class and evidence |
| --- | --- |
| Level 1 graph, three service addresses and endpoint readouts | Process records in [records.json](data/records.json), with [source ancestry](PIN.md). Charge probabilities are computed from the strict column. |
| Equal weights and charge dictionary | [Declared](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/SPEC.md#L29-L33). Equal probabilities are forced on this branch. |
| Radius | Calibration in enrolled bonds. [radius](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/Profile.lean#L17-L19) gives R² = p(1 − p) from independent draws at separation one. Here p = ½. |
| Spatial resolution | Supplied profile basis, bands and pooling. [bond_factor](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/Profile.lean#L23-L28) gives (1 + cos q)/2 for uniform sampling of all bonds. Its correlation hypothesis is the normalized neighbour sum. The three measured positions use their actual voltages, without uniform weighting over the graph. |
| Signed work, omission and endpoints | Process moments on supplied replicas in [records.json](data/records.json). The enrolled graph and measured positions separately predict the same work by Gauss. [two_site](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/Profile.lean#L10-L13) gives I − S = p(1 − p)(l − r)² on each profile. |
| Exterior response | The same two sharp words exhaust the mixture. Each contrast differs by more than 0.065 between words. [outside](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/Profile.lean#L32-L36) recovers p from this comparison. A private mark preserves it. |
| Joint work and return | [Declared instrument](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/SPEC.md#L39-L46) and supplied joint work operator. [Centred](data/elastic.json) and [balanced](data/returns.json) process probabilities include every channel. [blank](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/Profile.lean#L42-L45) and [inclusive](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/Profile.lean#L48-L51) apply to equal branch weights at each detector phase. |
| Absolute power | Algebraic consequence of the two real equations in [the method](METHOD_NOTE.md#joint-return). The nonzero visibility premise is measured only on the coherent branch. |
| Physical coupling and onset | Open. There is no implication from the scalar identities to an intrinsic change. A separate physical scale and independent transfer measurement are missing. |

All six named declarations belong to `ReciprocalSeam.OW23.SpatialPair`. They prove scalar identities. They do not formalize the apparatus, numerical eigensolve or physical identification. To check the source in the project's configured Lean environment from the scientific evidence root, run

```sh
cd Lean
lake env lean -DwarningAsError=true -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/Profile.lean
```

The bounded replay needs no Lean build.
