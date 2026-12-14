# Which v4 boson readings survive another test?

14 December 2026 · [Plan](PLAN.md) · [Collider table](https://ldc.floatingpragma.ai/v4/standard-model.html) · [Collider experiments](https://ldc.floatingpragma.ai/v4/particles-bosons.html) · [Earlier tests and controls](https://github.com/muellerberndt/large-defect-collider/blob/42d5c50/science/reciprocal_seam_v4/BOSONS.md)

| Lead | Strongest new comparison | Alternative still consistent | Checklist |
|---|---|---|---:|
| [Photon](light.md) | With coherent route control and a calibrated vacuum, both disjoint pairs can detect a nonclassical signal on every compatible chart. | A single quantized field without a photon polarization pair. A classical wave already predicts the original delayed means. | 2/5 |
| [Gluon](colour.md) | In four bases B recovers D's unknown colour with probability 7/8. A joint B,C reading detects coherence. | Matter exchange alone gives the same answers. | 0/5 |
| [Higgs](scalar.md) | On all 117 bright marks the proposed line changes sign at the opposite port. Its uniform amplitude vanishes. | A directional response of the auxiliary apparatus. | 0/5 |

The [checklist](https://github.com/muellerberndt/large-defect-collider/blob/42d5c50/science/electric_catalogue/RANKING.md) counts source, receiver, controlled response, representation and species on one preparation. The photon retains source and controlled response. The new receiver test changes the source preparation. The colour relay supplies the colour reference. The marked bond supplies the line. Removing any one of these follow-ups leaves the previous scores unchanged. Each pair of windows repeats one design. The numbers measure coverage of the questions, with no probability of particle identity assigned.

**Which light results travel beyond ten faces?** Adding the missing side of the source seam changes the sharp signals at count three. Both apparent cancellations break by count four. See the [receiver histories](seam_extent.md) and the [separate quantum test](route_bound.md). The original numerical occupations and vacuum noise are specific to the ten faces. The sign of the quantum comparison survives under its stated controls.

## What came from the run?

Use release `20261203-electric-seams-v1`, v4 collection `20261213-v4-r13952-01`, Level 202 radius 13,952, seed 2026120202, shot zero. The manifest SHA-256 is `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [input reader](inputs.py) verifies the mounted manifest, three Collider export digests, their dependencies, selected reports, bypass links and 39 source pairs. The [small input panel](inputs.json) retains the addresses, stock data, face orientations and marked bonds used here. The new probabilities are computed on prepared copies. They add no events to observer 0's history. They do not require adopting [joint_field](../../joint_field/README.md).

For an independent replay of the calculations start at the repository root with the project dependencies. Use the Collider checkout and mounted run only to regenerate inputs. Set SOURCE to the directory ending in `observations/level202-r13952`.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.slice202.bosons
.venv/bin/python -B -m "$p.inputs" ../large-defect-collider "$SOURCE" | cmp - model/candidate_laws/reciprocal_seam_v4/openwave/slice202/bosons/inputs.json
for experiment in light colour scalar
do
  .venv/bin/python -B -m "$p.$experiment"
done
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p"
~~~
