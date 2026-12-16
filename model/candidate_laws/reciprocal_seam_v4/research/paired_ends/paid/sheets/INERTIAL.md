# Can relative motion remove the need for a third direction?

**For these Level 202 records, three spatial dimensions are necessary and
sufficient even if every receiver has its own constant velocity, clock
rate and epoch.** This extends the [stationary comparison](../../../../openwave/slice202/ranges_space.md).
The four receiver histories used in the lower bound and one additional
home event are minimal under deletion of a whole history or that event.
The [two-sheet experiment](README.md) is a separate construction.

[Integer and rational checks](inertial.py) · [Independent tests](test_inertial.py) ·
[Scalar identities in Lean](Bearing.lean)

## What do the clocks have to explain?

Use [seven histories](../../../../openwave/slice202/ranges.md) of 86,526 commits,
Level 202 radius 13,952, release `20261203-electric-seams-v1`, seed
2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The [panel](../../../../openwave/slice202/ranges.json) has SHA-256
`a5e86b452c1ed78188ec8dc4837a34b5af91ecea6ae314af08c95a1dd912fe18`.
Keep the first home of origin 1510014976 as one additional event X.
Its receptions are distinct events.

| Receiver | Offset | Last count | First X |
| --- | ---: | ---: | ---: |
| C, observer 0 | 1597151118 | 13952 | 9279 |
| B | 1565594273 | 10238 | 7395 |
| U | 1597151119 | 13951 | 9280 |
| V | 1597151113 | 13951 | 9280 |

For either direction, a report at count n on one receiver precedes
the other receiver's commits starting at n plus their threshold. The
C,B threshold is D = 3728. For either supplier U or V the thresholds
to C and B are 1 and D−1. Between suppliers it is 2. X is incomparable
with all receiver homes. Use only the observed prefixes.

Test injective flat charts with unit limiting speed. Require precedence
exactly when the later point is on or inside the future light cone.
Each receiver has a timelike affine worldline in its own count. Work
in C's rest frame with C(n) = (n,0), starting at C's own home. This
fixes no other epoch. X has unrestricted time T and position r f with
f a unit vector. We first rule out a plane.

## A bearing shared by the two supplier tests

Put a = 9279, b = 7395, w = a−D+1 = 5552, m = b−w = 1843.
Write B(n) = (n+δₙ,Lₙ eₙ), with unit eₙ. At n = w,b the C counts
n±D lie in the prefix. Comparing each of those and its adjacent
incomparable neighbour gives

    D−1+|δₙ| < Lₙ ≤ D−|δₙ|.

In particular |δₙ| < 1/2. With s the distance from X to B(b),
the first receipts give a−1 < T+r ≤ a and T+s ≤ b+δ_b.
Also T < r by incomparability with C's home. Hence r > 4639 > D
and r−s > 1882.5. The cosine rule gives
e_b·f ≥ (r−s)/L_b > 1882.5/D.

Take either supplier at count a, with event (a−α,u), P = |u|,
ρ² = P²−α². Its coordinate time increment per count is h and
spatial increment is z. C's adjacent counts imply |α| < P ≤ 1−|α|.
At counts a±K for K = 4000 the same comparisons bound the sum
of length and absolute clock offset by one. Averaging the two
bounds, and taking the difference of the two positions, yields

    K|h−1| ≤ 1−P,      K|z| ≤ 1,      |u±Kz| ≤ 1.

X has yet to reach the supplier at a. Thus |r f−u| > r−α,
so f·u < α+ρ²/(2r). Meanwhile B(w) precedes this event.
Since D−1−δ_w < L_w, we get e_w·u > α+ρ²/(2L_w).

The two bearings refer to different counts b and w. Let d be
the distance between B's positions at those counts. The cosine rule
gives |e_b−e_w| ≤ d/√(L_b L_w) ≤ d/(D−1).

* If d ≤ 10, choose e = e_w.
* If d > 10, choose e = e_b. Let H and Z be B's time and spatial
  increments. The two observed precedences from B(w±K) to the
  supplier at a±K give, by adding the squared cone inequalities,

      |L_w e_w−u|² + K²|Z−z|² ≤ (D−1−δ_w−α)² + K²(H−h)².

  Since 2 < K/m < 3 and |δ_b−δ_w| < 1, we have K|H−h| < 4
  and K|Z−z| ≥ Kd/m−1 > 1.9d. The difference of their squares
  exceeds 3d². Thus e_w·u exceeds α+ρ²/(2L_w) by more than
  3d²/(2L_w). This exceeds the entire change of projection,
  at most d/(D−1).

In either case the same e works for both suppliers. We have

    e·u > α+ρ²/(2L_w) > α+ρ²/(2r) > f·u,
    e·f > 1882.5/D − 10/(D−1).

## How far apart could they be in a plane?

Orient the plane so that e is at zero and f at angle θ ≥ 0.
The strict projections give θ > 0. Put Θ = θ+.001 in radians.
Cosine changes by at most .001, so c = cos Θ > .501 and
0 < s₀ = sin Θ < .87. For the signed angle φ of u and
δ = asin(α/P), the projections give

    −π/2+δ < φ < −π/2+δ+Θ.

Indeed, the lower bound follows from e·u > α. Also
cos φ > cos(φ−θ) puts φ between θ/2−π and θ/2.
Write ψ = φ−θ+π/2 < π/2. If ψ > δ, integrate cosine
above its chord on [δ,ψ]. This gives
(ψ−δ) cos δ/2 ≤ sin ψ−sin δ < P cos²δ/(2r).
Thus ψ−δ < .001. The other case is immediate.

In increasing order of φ name the two sets of variables
(u,P,α,ρ,δ) and (v,Q,β,σ,η). Put Δ = |α−β|.
The angular separation is below Θ+η−δ. If that upper bound
reaches π then η > π/6 and δ < −π/6. Hence Δ > (P+Q)/2
and P+Q < 4/3. Moving either supplier by one count in the
direction that increases the time difference gives time separation
at least 1+Δ−1/K and distance at most P+Q+1/K. That would be a
causal pair despite the threshold of two.

Otherwise cosine decreases up to the upper bound. Expanding it gives

    |u−v|²−Δ² < ρ²+σ²−2cρσ + 2(1−c)αβ + 2s₀(ρβ−ασ).

Let R = max(ρ,σ), S = min(ρ,σ), A = max(|α|,|β|), W = 1−R².
The first three terms are at most R²−.002 RS. The rest are at
most 1.74 A for equal signs, using ρ ≤ 1−|α| and σ ≤ 1−|β|.
For example when both are positive use β(α+1.74ρ).
For opposite signs use 1.74Δ. Since W ≥ 2 min(|α|,|β|),
.94 W + 2Δ ≥ 1.88 A. In both cases we have

    |u−v|²−Δ² < 1+2Δ − .06 W − .14 A − .002 RS.

## One adjacent record gives the contradiction

Now name the supplier with transverse length R first, interchanging
the letters if needed. Move that supplier one count in the direction
that gives time difference h+Δ. The two records are incomparable.
Using |u±Kz| ≤ 1 gives 2|u·z|+|z|² ≤ (1−P²)/K.
The squared spatial separation grows by at most
(1−P²+2Q)/K. Also (h+Δ)² ≥ (1+Δ)²−4(1−P)/K since Δ < 1.
Together these require

    |u−v|²−Δ² > 1+2Δ − (6W+2S+2A)/K,

using 1−P ≤ W and Q ≤ S+A. This exceeds the previous upper
bound. For R ≥ 1/2 use .002 RS ≥ .001 S. For R < 1/2 use
W > 3/4 and S ≤ 1. This closes the planar exclusion.

## What remains possible?

The [three-dimensional witness](../../../../openwave/slice202/ranges_space.md#exact-controls)
satisfies all seven histories and X. The [tests](test_inertial.py)
also check a fit with different velocities and rates by integer
bounds on adjacent reception events. On the four histories in
the proof and X, omit any one history or X. Each remaining set
has an explicit [planar placement](inertial.py) with every
threshold preserved. This minimality concerns those five inputs.

The [moving volume examples](../../../../openwave/row_26/moving_volume.md)
still allow contraction, fixed volume and expansion on this panel.
The proof gives a minimum dimension for this exact decoding of
selected journal comparisons. Accelerated motion, a curved chart,
extra causal possibilities and a mapping from this chart to the
charged guide require separate tests.

Run the certificate from the repository root with

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.sheets.inertial
```
