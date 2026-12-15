# One filter predicts the coincidence rate in a second experiment

**2a · Measurements.** On the two registered seven-holder guides, compare
the nine prepared colour releases at local writes 3 and 7. The first arm
reports the plus, minus and silent counts in three bases over D and F
(offsets 1597173647 and 1597173642). Each collision arm draws just one
of its D and F wires with equal probability. The two arms prepare copies
independently. Four receivers record presence bits after routing and
three or four more local visits. Keep all attempts and add the two
alternating words 0101 and 1010 to obtain the probability \(C_{ij}\).
The [extract](paired_ranges.json) names both arms in A to G order. The
receivers are A through D on the first arm and D through G on the second.

**Origin.** The registration comes from Level 202 run `level202-r3000`,
release `20261203-electric-seams-v1`. The launches, routing, copied trials,
phase reference and detectors are supplied follow-ups. The extract pins
the carrier-motion team's working files by SHA-256. It keeps the sampled
D/F counts and the alternating-mask sums from the two equal ordinary
tables and one changed receiver. The latter tables are calculated
probabilities rounded on a \(10^{-12}\) grid. They do not represent a
trillion observations. The five pure pilots have zero determinant and
are excluded.

## Independent absolute comparison

Write \(K_i=((a_i,z_i),(\bar z_i,g_i))\) for the D/F frequency matrix.
The first basis measures \(a,g\), and half the signed differences in the
second and third bases measure the real and imaginary parts of \(z\).
The two collision words together measure one quarter of the antisymmetric
projection on the two private answers. Each random tap contributes
\(K/2\), so the single-arm records predict the entire collision table
without fitting its normalization,

\[
 C_{ij}=\frac{a_i g_j+g_i a_j-2\Re(z_i\bar z_j)}{32}.
\]

All 324 ordered comparisons agree within \(2.269\,10^{-6}\). At error
\(e=.002\) per polarity, each component of \(z\) has the same allowance.
With \(w=a+g+2(|\Re z|+|\Im z|)\) evaluated on the sample, the product
rule bounds each discrepancy by
\((e(w_i+w_j)+6e^2)/32+2\,10^{-12}\), at most \(4.376\,10^{-5}\).
Under the stated independent-copy sampling, a union bound on the 108
polarities gives risk at most
\(216\exp[-2\cdot2^{22}(e-1.1\,10^{-10})^2]<5.8\,10^{-13}\),
including the generator's digitization. This tests the absolute rates
without amplifying noise by dividing by small self-coincidences.

## Two distances

**2b · Conditional geometry.** In the notation of the spacetime paper
(`prop:filter-space`, `sec:collision-centre`), set
\(h_i=\sqrt{\det K_i}/g_i\). For identical underlying matrices, the
maximum common-filter contrast \(D\) is a squared Euclidean range in the
half-space chart. Polarizing the determinant gives exactly

\[
 D_{ij}=|z_i/g_i-z_j/g_j|^2+(h_i-h_j)^2
       =2h_i h_j(\cosh d_{ij}-1),\qquad
 \cosh d_{ij}=C_{ij}/\sqrt{C_{ii}C_{jj}}.
\]

| Launch pair at write 3 | D/F sample \(D\) | Collision \(\cosh d\) | Converted using D/F heights |
|---|---:|---:|---:|
| 0 and 4 | 0.111865 | 1.028992 | 0.112780 |
| 0 and 6 | 1.996831 | 1.250000 | 1.996471 |

Across both stops the largest observed absolute difference after
conversion is 0.017584 or less. This is an empirical discrepancy on
these simulated counts. The confidence bound above applies to \(C\).

**Control.** The changed receiver transmits the first amplitude with
factor 1/2 on both arms. It quarters \(C\) and the corresponding \(D\),
halves each height, and leaves \(\cosh d\) unchanged (observed variation
below \(5.1\,10^{-8}\)). Ignoring transmission misses an absolute
probability by more than 0.000246. The normalized collision distance
thus survives a detector change that rescales the filter range.

The two instruments test the same prepared colour comparisons. Neither
supplies an independent physical unit, an optical clock, a surface-field
correlation measurement or a change in curvature. Interpreting \(d\) as
an optical range requires a separately calibrated signal delay over the
same events. Only the dimensionless comparison is established here.

From the repository root run
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.paired_ranges`.
Append `--verify model/candidate_laws/reciprocal_seam_v4/research/carrier_motion`
to check the extract against the pinned working files if available.
[Offline checks](test_paired_ranges.py)
