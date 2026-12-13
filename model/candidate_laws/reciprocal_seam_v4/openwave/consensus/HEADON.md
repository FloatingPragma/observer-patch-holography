# What do observers see when two neutral pulses meet?

**The receivers see a collision effect beyond single-pulse propagation and exclusion.** At one stop, neighbouring holders detect both uppers in 32.77% of the calculated trials. The comparison without a two-body interaction gives 26.15%. Reversing the launch directions on the original rule gives 0.033%.

[All readings and port numbers](headon.json) · [Collider calculation](headon.mjs) · [Registered exchange](../../SPEC.md#the-local-comparison) · [Single-pulse dispersion](RECOIL.md)

## What the holders can compare

Take sites 0 through 43 of the [enrolled path](../local_energy/binding.json), an open chain beginning at 1557807087. These indices specify local ordering along the path. The Large Defect Collider regenerates both gateway slots of each link from native enrollment on Level 202. The archive supplies the priorities. The Collider WebAssembly module supplies the neutral charges and exchange columns. The script applies the registered v4 half exchanges in five disjoint layers per sweep, holding other contacts fixed. This uses the registered schedule, separate from the Collider’s simultaneous continuous-repair pilot. No new settlement is involved.

Use two identical neutral uppers on vacancies with zero electric readings. Centre their launches at indices 15 and 28, holders 1557807079 and 1557807050. For offsets j from −3 to 3 around each centre prepare amplitude cos(πj/8) exp(±iqj)/2, plus on the left and minus on the right. Reverse both gradients for the outward comparison. The launch and a detector distinguishing occupancy from vacancy are supplied. Charge alone cannot tell them apart.

Each holder counts continuing records since release including waits. On fresh launches stop once after each complete sweep up to count 60. The holders compare their occupied addresses. Every one of the 946 possible pairs contributes, including both ends. There are exactly two replies by inventory conservation on this sector. Left and right denote the two sorted replies. No in-flight position, track label or decision to retain a successful run enters the measurement.

## A control with identical one-body motion

The one-upper gate has diagonal entries (1−i)/2 and off-diagonal entries (1+i)/2. Its determinant is −i. Evolve two independent one-pulse preparations and form their antisymmetric product. On any occupied pair of neighbouring sites the induced gate multiplies the amplitude by that determinant. With one occupied endpoint the gate is unchanged, since moving across a neighbouring vacancy crosses no other upper. The vacuum is fixed. This gives the free fermion control exactly on the path, with the same exclusion, calendar and one-body motion. Registered v4 instead leaves the two occupied endpoints unchanged. The difference is a local phase that can affect later coincidences. The script checks the independent product against the modified gate at all 61 counts.

| Gradient q | Count | Mean gap ± standard deviation, links | Inward adjacency | Free inward | Outward adjacency |
|---|---:|---:|---:|---:|---:|
| π/4 | 30 | 3.907 ± 3.371 | .327686 | .261545 | .000330 |
| π/6 | 35 | 5.081 ± 4.030 | .249892 | .138028 | .001094 |

These are the smallest inward mean gaps among the recorded sweep stops, selected retrospectively. Absolute errors below .033 in each adjacency probability would distinguish both inward trials from the free control at these stops. The mean gap starts at 13 links and returns to 12.670 or 9.131 by count 60. The frequency of a reply at an endpoint is below 10⁻⁶ at the two selected stops. Later outward replies do reach the boundaries. The finite data show a two-body effect. They leave binding, asymptotic scattering, a particle identity and a conversion to physical distances open.

## Independent replay

Use Node 22 or later from the RER root with a sibling Collider checkout. The Level 202 source is `20261203-electric-seams-v1`, radius 7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The receipt also pins the Wasm digest.

    node model/candidate_laws/reciprocal_seam_v4/openwave/consensus/headon.mjs ../large-defect-collider

The [independent check](test_headon.py) exponentiates the full two-body generator for each matching on all 946 positions. It reconstructs the order from the priorities and compares the two calculations on all 52 pairs of records. From RER run

    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_headon.py
