# A common clock drift cannot give both area slopes

**2a → 2b · Two receiving faces give an area ratio with no change.**
If they represent two fixed-volume regions with the proposed entropy
assignments, the ratio must decrease. The [replay and controls](test_q_ratio.py)
use the [Q release](q_release.md) and the [paired readings](q_joint.md).
They test this particular geometric assignment.

[Two neutral clock comparisons](q_paired_ratio.md) reduce the required
clock calibration to a change of relative rates across the four words.

Use Level 202 r3000, release `20261203-electric-seams-v1`, seed
2026120202, shot 0, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
On fresh simulated copies, close after BC then AB and CD together.
Use the DE background. At the first free field record
Q and BK read 7412→7456 and 7784→7787 (add 1597170000). Give **each
distinct neighbour** of the face on the reverse dart one unit circulation
on a separate copy. At the next write subtract the parked reply on a
rim link whose other face does not touch the pilot. The
[pilot rule](q_release.py) gives Q one 2/9 and four 1/9 responses,
and BK six 1/9 responses, on each of AD, AC, BD, BC.

Choose fixed full-rank neighbour displacements per site and use the
[surface scalar](surface_metric.md) form V = ½ Σ vᵢ dᵢdᵢᵀ with the
measured responses vᵢ. Test conditional areas cⱼ L²/√det Vⱼ.
Each positive site factor cⱼ is fixed. The squared propagation length
L² may vary arbitrarily **by word** but must be common to both sites
up to those factors. This requires relative clock and speed transfer.
No absolute clock is needed. Average areas over words at each launch.
Their ratio A_Q/A_BK is then constant. A further common multiplicative
calibration per launch cancels if applied to both final area estimates.
The electric readings and pilot strengths still require calibration.

## Held prediction

Choose θ = ±asin(1/3)/2, giving p = ⅔ and ⅓. Suppose the X and Y
entropies belong to **separate** independently selected regions, each
at fixed proper volume. At p=½ their derivatives are +ln 2 and −ln 2.
Stationarity with a common positive η requires area derivatives
−ln 2/η and +ln 2/η. With fixed conditional readouts the means are
affine in p, so

    [A_Q/A_BK] at ⅔ divided by [A_Q/A_BK] at ⅓ < 1.

The pilots give one exactly. This excludes this particular assignment.
Relative clock drift, motion of the assigned sites or a different
[regional algebra](q_algebra.md) can change the prediction.

## Finite resolution

Allow 10⁻⁶ per signed electric answer and exact unit turns. Each vᵢ
then has relative error at most δ = 18·10⁻⁶. Positivity gives the same
bound on √det V. Let x,y be the two sites' conditional mean area ratios
(AC, BD group over AD, BC group). Common word scales imply y/x ≤ r²,
where r=(1+δ)/(1−δ). The held ratio is F(x)/F(y), F(x)=(1+2x)/(2+x).
Its minimum at y=r²x, x=1/r is ((3−δ)/(3+δ))², within 24 ppm of one.
The test checks the polynomial inequality.

For stationarity write tⱼ=ln 2/(2ηAⱼ(½)). Then x=(1−t_Q)/(1+t_Q)
and y=(1+t_BK)/(1−t_BK). Taking logs in y/x ≤ r² and using convexity
of atanh gives (t_Q+t_BK)/2 ≤ δ. Thus η times the harmonic mean of
the two reference areas must exceed **19,254 nats**. This bound assumes
exact launch weights and stationarity. Neither physical areas nor η
are supplied by the detector resolution.
