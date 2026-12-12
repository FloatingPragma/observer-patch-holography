# The inverse-square term on the actual mesh

A group of six neighbouring owners prepares the same electric tag at equal
amplitude on their six sites. They record the mean landing position on a
short calibrated exchange. Near a five-sided pole, their initial inward
acceleration has a **positive inverse-square leading term for each charged
tag** on the fully enrolled c2 subdivisions. The coefficient follows from the
charge, flat field readings and the measured five-sector closure. No fall
measurement sets its value.

The [local energy tests](inertia/NOTE.md) use two spectral measurements to predict 36 releases on Level 4. A separate flux phase comparison predicts which of two exchanges with equal work and tag recoil will affect the distant probe.

[Limit proof](LIMIT.md) · [Finite curvature inequality](curvature/README.md)
· [Closed-mesh results](mesh.json) · [Calculation](measure.py)
· [Independent checks](test_mesh.py) · [Design](DESIGN.md)

## Which standing assumption closes?

The [original release](../cone/README.md) derived the coefficient if the
large-distance correction of the discrete field has the smooth cone form.
The [proof](LIMIT.md) now gives this step for the closed subdivisions.
The local inequality is exact at every face. It controls even the very
slow fields that can reach the other eleven pentagons. On taking opposite
corners of the release together, the common part of the interference
cancels. The remaining signed difference has a limit determined by the
nearby pentagon.

Use the developed bisector, with the launch radius $R$ large in pitches
and small compared with the adjacent pole distance $K$. In mathematical
terms $R\to\infty$ and $R/K\to0$. First take the initial acceleration in
exchange exposure. Multiplying by $R^2$ gives the following limits.

| Tag substituted for upper stock | Predicted limit times a million |
|---|---:|
| Lower, charge −3 in thirds | 169.6096 |
| Colour, charge +1 | 20.0195 |
| Mobile vacancy, charge 0 | 0 |

A nonzero response needs a coherent release and a nonzero electric
contrast. In particular, this cannot supply a universal coupling between
weighed bodies on these three probes. The pole is part of the enrolled
mesh. The [separate energy reading](../energy/README.md) does not prove that
ordinary matter produces such a pole. A [slow release with interleaved
field evolution](../band_drift/README.md) tests a different timing regime.

## What finite observers see

On the complete Level 4 sphere use the [same stations and receipts](../cone/README.md#direct-finite-comparison).
At face 9, for example, owners 57, 62, 50, 5, 13 and 10 form the packet.
The underlying release is `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.
All gateways are enrolled by the preparation. The two additional
subdivisions below are calculations on closed charts. Neither is a new
archived run. Entries are one million times the squared range times
the initial inward acceleration of the lower.

| Pole separation in pitches | $R=\sqrt3$ | $2\sqrt3$ | $3\sqrt3$ | $4\sqrt3$ |
|---|---:|---:|---:|---:|
| 16 | 166.835 | 152.536 | 126.299 | 82.550 |
| 32 | 170.301 | 165.589 | 159.635 | 151.609 |
| 64 | 171.457 | 169.096 | 166.929 | 164.695 |

Holding a column fixed moves the other poles away without making the
launch large in pitches. In particular the first column can overshoot
the limit. The numbers do not show an exact power law at fixed level.

## Independent computation

Form one triangular grid on each of the 20 original faces. Glue shared
edges by their endpoint weights. The resulting graph has $10K^2+2$
sites, $30K^2$ edges and twelve degree-five sites. Write $B=C^TC$,
$A_{ff}=\deg(f)/6$. For a signed one- or two-hop launch $P$, solve
$$
 [B+s^2(A-B/36)]u_s=P.
$$
The cost is $(4/\pi)\int_0^\infty u_s^TAu_s\,ds$. Indeed on a mode
of stiffness $λ>0$ the integral of
$[λ+(1-λ/36)s^2]^{-2}$ is $\pi/(4λ^{3/2}\sqrt{1-λ/36})$ by tangent
substitution. Every launch has zero sum. Removing the mean fixes
roundoff in the unobservable constant component.

Integrate numerically in $\log s$ at spacings 0.34 and 0.285. Complete
the omitted lower nodes with the zero-frequency solution and truncate
above log frequency 11 to the nearest node. Demand agreement within
$10^{-9}$ before rounding the receipt. This is a numerical cross-check,
not an interval proof. The Level 4 solver agrees with the independent
native mode computation within $7\times10^{-10}$ on all 48 signed costs.
The tests also integrate the flat two-hop variance over the triangular
Brillouin zone and evaluate the angular factor on a bounded interval.

## Replay

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.mesh_limit.measure --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/mesh_limit
~~~

The three closed-mesh solves can take several minutes. The finite checks
and Level 4 cross-check can be run separately with the test command.
