# A reverse field comparison at Q and BK

**One extra cancellation per outcome tests the relative kinetic coefficient.**
It is one on all four outcomes. This fixes the change in the ratio of two
inferred surface areas if the scalar normalization has a fixed ratio across
the two sites. The field runs throughout the pilot interval.

[Exact reports](q_reciprocal.json) · [Calculation](q_reciprocal.py) ·
[Checks](test_q_reciprocal.py) · [Clock alternative](../row_26/q_paired_ratio.md)

## 2a · One more observer

Repeat the [Q release](../row_26/q_release.md) on the DE background,
Level 202 r3000, release `20261203-electric-seams-v1`, seed 2026120202,
shot 0, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Add 1597170000 to short addresses.
Close sharply after BC then AB and CD. Retain AD, AC, BD and BC.
While stocks stay parked, count continuing field records from closure.
On fresh copies add oriented electric circulations just after record 1.
Leave magnetic flux unchanged. Compare signed electric readings at 2
with the unmarked copy of the same word. The added turns preserve Gauss.

The [two receiving faces](../row_26/q_ratio.md) Q and BK are 12 and 1.
Their only common neighbour M is 3. For a unit turn at j read the gain
vᵢⱼ on a rim link of i whose other face neither equals nor neighbours j.
Only i contributes to the difference there on this write.

| Sender | Receiver | Read | Gain on every word |
|---|---|---|---:|
| M | Q | 7413→7458 | 2/9 |
| M | BK | 7765→7786 | 1/9 |
| Q | M | 7737→7414 | 1/9 |
| BK | M | 7737→7414 | 1/18 |

The first two are existing pilots. Now turn Q by +1 and BK by −2
together. At 7737→7414 the four raw readings in word order remain
(3, 41, −37, 1)/81. Either drive alone shifts them by +1/9 or −1/9.
The extra null suffices at exact precision given positive gains.

## From the readings to the action

In the [surface action](../row_26/surface_metric.md) let Kᵢ be the local
kinetic coefficient and wᵢⱼ the total spring weight between two faces.
For one scalar, a diagonal positive kinetic term and a symmetric link
action with a momentum kick followed by a potential update,

    vᵢⱼ = wᵢⱼ/Kᵢ,      K_Q/K_BK = (v_MQ/v_QM)(v_BK,M/v_M,BK) = 1.

Indeed a circulation raises one face potential by one. At an adjacent
face the momentum increase is wᵢⱼ and the potential increase is that
divided by Kᵢ. Use the same action across pilot settings on each word.
The null gives v_MQ = 2v_M,BK. Neither weight nor time unit enters this
inversion. A separate path 12–14–6–1 has all six directed gains 1/9
and predicts the same ratio. These paths combine separate one-write
experiments.

For a normalization check use raw potential φ giving electric differences
in thirds. With [c4](../row_26/q_action.md), its canonical momentum is
integrated flux divided by κ on the moving space. For field parameter
h = 1/3, κ = 18, face weight aᵢ and shared link count mᵢⱼ,

    Kᵢ = aᵢ/(κh),      wᵢⱼ = hmᵢⱼ/κ.

Thus K_Q = K_BK = 1/6 and K_M = 1/3. M shares two links with Q
and one with BK. Using φ/√κ instead multiplies both coefficients by κ.
The absolute normalization uses the declared action unit.

**Controls.** In an alternative reciprocal scalar model, double K_Q and
all springs incident on Q. The original Q and BK incoming gains survive
unchanged because the faces share no link. The combined drive now gives
+1/9 and both paths give ratio two. Doubling just the measured M←Q
gain would fool the short path and fail the other. The two paths test
consistency on this circuit, without establishing reciprocity everywhere.

## 2b · What changes in the area test?

Use fixed full-rank neighbour displacements d per site, lumping shared
links by neighbour. Write V = ½ Σ v d dᵀ. For a minimally coupled
two-dimensional surface scalar with zero shift, metric q, unit speed,
area density A = √det q, duration N and positive normalization Z, test
the following identification of the discrete coefficients on this interval.

    K = ZA/N,      KV = ZNA q⁻¹,
    N = K√det V/Z,      A = K²√det V/Z².

All eleven endpoint gains entering the two V matrices stay fixed.
Thus **if Z_Q/Z_BK stays fixed**, the ratio of durations and the ratio
of areas each stay fixed across words. Unknown common changes of Z and
different constant site factors are allowed. With the same conditional
readings across launches, the ratio of mean areas also stays fixed.
This fails the [opposite entropy slopes](../row_26/q_joint.md) under
the [separate fixed-volume assignments](../row_26/q_ratio.md).

For a resolution target use opposite signed turns and divide the difference
by twice the amplitude. Use amplitude two for BK→M, one elsewhere.
With exact turns and errors ≤10⁻⁶ per electric answer, every gain has
relative error ≤δ = 9·10⁻⁶ about its tabulated value. Put R = (1+δ)/(1−δ).
The kinetic ratio is within R² in either direction. By positivity each
√det V lies within factors 1±δ. The area ratio is therefore within R⁵
of its common reference on each word. Ratios of weighted means obey the
same bound. With exact launch weights and stationarity, the
[paired inequality](../row_26/q_paired_ratio.md#finite-resolution) with
C = R⁵ requires η times the harmonic mean area at equal weights to exceed
**7,701 nats**. This is a conditional precision target.

**Remaining ambiguity.** On each assigned patch independently take
N→sN, q→s²q and Z→Z/s. Both K and KV survive unchanged. With unit
reference areas, choose (s_Q,s_BK) = (2,1) on AD and BC and (1,2) on
AC and BD. The area slopes are now −3 and +3 under identical field
readings. This is an ambiguity of the local metric interpretation.
The action comparison alone supplies neither a fixed relative Z nor
proper balls, an elapsed time in seconds or a gravitational response.

Replay from the repository root with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.q_reciprocal`.
