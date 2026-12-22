# Three components in the readings of home 0

**Over each full history the measured dipole needs three
independent components.** On the last surviving pair alone,
the planned comparison cannot rule out two. A more sensitive
follow-up gives a tentative third component on 1020040.
A static curved surface explains all the tested components.

[Plan](MOMENT_PLAN.md) · [Detector](moment.py) · [Scores](moment.json)
· [Independent reader](audit_moment.py) · [Tests](test_moment.py)
· [Width and speed](SPEED.md)

## 1 · What was held back?

Use the five [settled Shuttle deliveries](README.md). Work at
receiver 0 and check at 1279. The recorded contact words supply
the signed occupation $q_t$ at each active close $t$. The
detector reads only the **following opening**. The last active
close therefore contributes no meter value. Each local label
counts $\pi/(6\log 3)$ on its reference. Alignment across
origins is supplied. This is a retrospective check on reported
measurements, using no long numerical trajectory forecast.

For each home take the normalized centre $U_i$ of its delivered
triangle in the [round chart](../../unison/round_screen/geometry.py).
The dipole uses $V_i=U_i$. The quadrupole uses five orthonormal
components of $\sqrt{3/2}(U_i U_i^\top-I/3)$. For each edge
$e=(i,j)$ with $i<j$ take $w_e=V_i-V_j$ and its single
mean opening $O_e=(lo_e+hi_e)/2$. For either band measure

$$
Y_t=\sum_e O_{e,t+1} w_e,\qquad C=3 w^\top w .
$$

Conditional on the preparation, opening differences and
steering errors, the design, stop and instrument means are
fixed. Under the [specified instrument](../cycles/METHOD.md)
the opening errors are independent Gaussian across edges
and labels, even though the closes help choose the next
moves. Thus $C$ is the within-label covariance. The numbered
`-moments.npz` files contain the two bases, full covariance
and measured $Y$. The two copies check one sample.

**What is built in?** The [central balance](../../unison_loom/BALANCE.md)
gives $\mathbb E Y_t=(q_t-q_{\rm initial})V$. Multiplying by
the incidence matrix turns each transfer into the signed change
at its two homes. The circulation has zero divergence. This
argument works for **any fixed table** $V$ at the homes. Thus the
unit gain prediction follows from the update and the detector
choice. Testing it on the noisy openings checks that prediction.
It cannot select the round chart over other weight tables.
The two bands are projections of one meter.

## 2a · Which directions can the records resolve?

Centre $Y$ and $X=qV$ over time, allowing a constant background.
Take the full interval and separately the final continuous pair
of opposite signs. Within the pair also test each individual
dipole after projecting both its design and the meter away
from the other sign's three centred coordinates. That nuisance
term permits any fixed linear response to the other directions.

Let $T$ have orthonormal columns spanning the resulting design.
With $C=LL^\top$, form the square matrices
$M=T^\top YL^{-\top}$ and $F=T^\top XL^{-\top}$. Every design
has full column rank $d$. Under unit gain, $M-F$ has independent
standard normal entries. Test its squared norm with both tails
of $\chi^2_{d^2}$. The common gain estimate is
$\langle M,F\rangle/\|F\|^2$ with standard error $1/\|F\|$.

If the mean of $M$ lacks a direction, there is a fixed unit
vector $z$ with $\mathbb E[M]z=0$. Then
$s_{\min}(M)^2\le\|Mz\|^2$ and the latter has law $\chi^2_d$.
Use 0.01/90 per comparison for six designs, five histories
and three checks. The critical squared values are 20.8872
and 25.5085 in dimensions three and five.

| Start | First pair close | Pair length | Complete trips in pair | Full dipole | Full quadrupole | Pair dipole | Pair quadrupole |
|---|---:|---:|---:|---:|---:|---:|---:|
| 717002 | 3,518 | 870 | 0 | 329.28 | 114.33 | 6.238 | 0.259 |
| 818010 | 450 | 64 | 0 | 71.14 | 16.58 | 0.005 | 0.027 |
| 919006 | 1,689 | 28 | 0 | 123.51 | 79.37 | 0.217 | 0.058 |
| 1020040 | 2,084 | 2,044 | 18 | 157.19 | 80.53 | 16.104 | 2.338 |
| 1130007 | 4,513 | 392 | 0 | 388.28 | 230.99 | 2.447 | 0.141 |

The last four columns are the smallest squared singular values.
Neither individual sign clears the rank threshold on any pair.
All 30 projected residuals are compatible with the prediction
and all 30 gain intervals contain one. Thus the common fractional
radius one also satisfies both band intervals under unit response.
Both full bands exclude zero gain on all five histories. A
nonzero gain alone is weaker than detecting every direction.
The independent calculation uses real harmonics, a separate
edge enumeration and generalized eigenvalues. Counts and
decisions match. Squared singular values agree within $10^{-9}$.

### A sharper check after seeing the scores

Rotate the columns by a fixed orthogonal matrix taking the
last axis to $z$. Under the missing-direction hypothesis the
last column is independent standard Gaussian. Project it away
from the first $d-1$ columns, which almost surely span a
hyperplane. The squared residual has law $\chi^2_1$. It is
at least $s_{\min}^2$, since the column combination giving
that residual has last coefficient one and norm at least one.

[Applying this bound](rank.py) to [all 30 designs](rank.json)
with $0.01/120$ for the original 90 and these 30 adds two
detections. The full quadrupole on 818010 has upper tail
$4.67\times10^{-5}$ and the pair dipole on 1020040 has
$5.99\times10^{-5}$. At $0.01/180$ the latter drops out.
This sensitivity and the retrospective choice of test make
the last-pair result exploratory. Neither analysis covers the
full history of earlier research choices.

## 2b · Would this require a growing three-dimensional region?

Under a common signed brightness, stationary background and
an ordinary Cartesian dipole, sources confined to one affine
plane would give a dipole in a linear plane because $\sum q_i=0$.
Every full history excludes that model at the planned precision.
The assignment $X_i=U_i-U_0$ is already consistent with the
dipole. It puts home 0 at the coordinate origin on a surface.
Translating the reference changes no neutral dipole. This gives
neither a measured interior nor a reason to put the observer
at the centre of a ball. The paired-sign Gram table, sharp
calibration and right inverse in the [surface history theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean)
are separate premises.

### Is a common radius changing?

Use the [two-block plan](SCALE_PLAN.md) separately within each
window. Split into equal earlier and later blocks, dropping
an odd middle reading. Refit both gains with a separate constant
background in each block. Allow a positive brightness $b_k$ and
a common radius $R_k$ per block $k$, with stable positive
sensitivities $a_\ell$ in the [shell model](../../unison_loom/MOMENT_RANGE.md).
For $g_{\ell k}=a_\ell b_k R_k^\ell$ the relative radius is

$$
R_L/R_E = g_{2L}g_{1E}/(g_{2E}g_{1L}).
$$

[Use 40 simultaneous gain intervals](scale.py) at 1% total
error for this comparison. The [bounds](scale.json) below
round outwards. An unresolved denominator leaves the upper
end open. All 40 intervals include unit gain.

| Start | Full window ratio | Final pair ratio |
|---|---:|---:|
| 717002 | 0.570–1.743 | 0.023–35.094 |
| 818010 | 0.173–2.277 | Unbounded above, no positive floor |
| 919006 | 0.383–2.301 | Unbounded above, no positive floor |
| 1020040 | 0.467–2.411 | 0.129–8.056 |
| 1130007 | 0.554–1.422 | Unbounded above, no positive floor |

Every comparison permits an unchanged radius. For instance
1130007 excludes doubling relative to this ruler over the
two full-history blocks. Relative gain drift, varying individual
radii and changing backgrounds need other tests. The surveyed
region can grow as information arrives even at fixed radius.
