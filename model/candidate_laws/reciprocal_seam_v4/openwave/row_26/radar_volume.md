# Would observer 0 notice if its radar region changed volume?

**One interior clock could distinguish three example histories. Eight calibrated interior readings would bound the sign on a wider family.** These are controls for interpreting observations. The seven actual histories do not contain the required interior clocks.

[Control and bounds](radar_volume.json) · [Calculation](radar_volume.py) · [Exact checks](test_radar_volume.py) · [The holographic comparison](nested_contraction.md)

## Hold the radar region fixed

Use the smaller of the [two stationary placements](dimension_volume.md) on the same seven Level 202 histories and one extra home. Radius 13,952, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. This is a compatibility test on that subset. [A further home](moving_volume.md) rejects its station placement.

Centre a radar ball of optical radius R = 1/2 on observer 0. Think of the events midway between its emission and reception a tick apart, granting prompt reflection in all directions. Compare windows starting at counts 1000 and 9000 and lasting 256 central ticks, with stationary conditions extending past both ends. Consider

    ds² = Ω²(−dt² + dX²),    u = |X|/R,
    Ω = 1 + s(t) f(u),       f(u) = u²(1−u²)³ for u ≤ 1 and zero beyond.

Let s be zero in the first window and −1, 0 or +1 in the second, joined smoothly between windows with |s| ≤ 1. The factor is positive and twice continuously differentiable. Every panel clock stays at Ω = 1. Positive conformal rescaling preserves the sign of every causal tangent, hence all the selected relations and the straight null paths as unparametrized curves. Even ideal radar times at the centre and the boundary area agree. The volume at fixed central radar time instead has ratio

    V(s)/V(0) = 3 ∫₀¹ u² (1+s f(u))³ du.

| Late s | Volume ratio | Proper interval at u = 1/2 during 256 central ticks |
|---|---:|---:|
| −1 | .884552 | 229 |
| 0 | 1 | 256 |
| +1 | 1.134451 | 283 |

A supported clock halfway to the rim receives two marks on the same path. The static travel times cancel. A one-tick error distinguishes all three cases. The table gives proposed readings. Neither these metrics nor these clocks have been derived as solutions of v4's matter or Einstein equations.

## A finite survey without choosing a profile

Grant the same flat optical survey at both ages. Assume spherical symmetry and a positive clock ratio N(u) with |dN/du| ≤ 3/8 in each window. For the controls that bound follows by testing the extrema of f′ at the endpoints and the two interior roots of 28u⁴−17u²+1. The bound is an independent requirement for other profiles.

Ask a stationary clock at each uᵢ = (2i+1)/16, i = 0,…,7, for its elapsed interval between the marks. Divide by 256. Allow one tick of total error per interval including placement and path changes. Within shell i the rate lies between the reading plus or minus

    1/256 + (3/8) |u − uᵢ|.

Integrate the cubes of the two envelopes with weight 3u². Divide the late lower integral by the early upper for a lower ratio and reverse for an upper ratio. To test this design before taking data, allow **another** tick in either direction between the nominal table and the reported rate numerator. The shrinking control gives an upper ratio below .997. The growing control gives a lower ratio above 1.011. The constant control brackets one. Seven evenly spaced midpoints fail the same contraction bound. Using 1/2 in place of 3/8 for the derivative bound also loses the decision with eight. This establishes sufficiency for a specified design.

## Which radius does holography hold fixed?

The proper radial distance is the integral of Ω along the radius and can change at fixed radar range. At s = 0 the fixed radar boundary gives V′/V = 48/385 and A′ = 0. Move the boundary instead to maintain proper volume, keeping the original scale in f. Its coordinate radius must have R_boundary′/R = −16/385, giving A′/A = −32/385 since f vanishes at the original rim. The [matched proper-volume theorem](nested_contraction.md) tests the latter kind of area variation with a calibrated entropy comparison. It cannot be refuted or established by holding a radar boundary fixed. A [comoving region](contraction_window.md) imposes a third, different condition.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.radar_volume"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_radar_volume"
~~~
