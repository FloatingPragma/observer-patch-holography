# Which three echoes would test a de Sitter clock?

**Two pairs independently recover a proposed echo distance of ln 2.** If their comparison cone describes light and stationary clock rates follow a linear gain, three round trips must give the dimensionless score **5/4**, even when the centre of that gain is unknown. Equal clock rates give 1. No physical echo was recorded in this experiment.

[Sign records and forecasts](ray_clocks.json) · [Calculation](ray_clocks.py) · [Checks](test_ray_clocks.py) · [Pair calibration](pair_chart.md) · [Curvature and flat control](affine_patch.md)

## 2a · The readings

Use simulated follow-ups on Level 202 group 4077605815, radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Home indices 0–5 in the receipt are local to this group. On fresh copies use the supplied [vacancy launches and pair signs](pair_chart.md). Each pair counts all launches. The hidden field is 0 or −1 with equal probability, independent of the launch. This restriction allows the [single cone](history_cone.md). Write the resolved block as K=(mI+r·σ)/2. Home pairs 02 and 45 each infer (m,r) separately through 30 and 90 continuing writes respectively. No intermediate charge measurement is made.

Use m=1/2, filling the other half with the uniform slot. Prepare C at r=0 and A,B at r/m=±.6 n. Use each Pauli axis for n and reserve (x+y)/√2 for the [twins](../row_26/response_ranges.md) diluted by half. Both pairs recover the same two central weights at which the difference from either outer preparation is rank one,

    m₋ = m−|r| = .2,       m₊ = m+|r| = .8.

These are boundaries in the inferred order. The independent [two-copy comparison](../row_26/neutral_collision.md) on the undiluted twins gave the full separation ln 4. Uniform dilution rescales K and preserves this ratio.

One can hold stationary rates fixed and vary radial travel. Here we hold null contacts fixed and vary clock rates. The calibration concerns these Level 202 launches.

Pair 24 at write five tests a candidate gain separately. Normalize its rate to give m on the central ray. From the three axes the gain is m+v·r, with v=(−.238897,.025786,.016084). Without refitting, the predicted and actual raw rates on C and the held twins agree within 10⁻¹² at .02979987, .02710550 and .03249425. The normalized determinant is .942004. The randomized trace comparison gives v=0. The initial 02 odd rate times two gives v=z, with zero determinant. All three are real detectors.

## 2b · A clock test with a converse

Suppose the order identifies physical direct light cones in four dimensions. Adopt a smooth conformal interval L²(−dm²+dr²)/F(X)², X=(m,r), and identify dilations of a preparation with successive events on a stationary observer's ray. Require constant proper duration per unit log dilation on each ray. This gives F(tX)=tF(X) on the domain. These are physical premises. The sign records do not supply them.

Write X=uU with u=√(m²−|r|²) and U future unit timelike. Along the ray the proper duration per unit log u is q(U)=L/F(U). For two unit directions U,V put

    cosh d = U₀V₀−U⃗·V⃗.

Null separation of uU and wV requires w/u=exp(±d) by the quadratic formula. An immediate return takes 2d q(U) on U's clock. This holds in either time orientation. The same central legs give d=½ log(m₊/m₋)=ln 2. A gain F=m predicts q(A)/q(C)=q(B)/q(C)=.8. Write five predicts .879523 and .733665 on the twins. All required cuts fit inside the preparation range by common dilution. For example on the A to B round trip m can run from 1/32 through 1/8 to 1/2. Preparing these weights does not send a signal.

Let A,B be any rays at separation 2d and C their optical midpoint. The unit vectors obey U_A+U_B=2 cosh(d) U_C. Write Tᵢⱼ for the round trip from i to j and back on i's clock. A positive linear F therefore requires

    T_CA (1/T_AB + 1/T_BA)
      = q(C) [1/q(A) + 1/q(B)]/2 = cosh d.

Use calibrated clocks in common units, subtract turnaround and count failed returns. Epochs need no alignment.

**Conversely**, if the equality holds for every such triple, F is linear. On a unit hyperbolic line U(s)=U₀ cosh s+E sinh s, E a perpendicular unit spatial vector, the equality fixes F at each midpoint from the two endpoints. The function a cosh s+b sinh s matching the endpoints satisfies the same recursion. Bisection and continuity give equality throughout the segment. Thus F is linear on that two-ray sector by homogeneity. Every positive sum of two timelike vectors belongs to their sector. Additivity on the open cone extends to a linear form on its differences. Bounded launch weights suffice for this argument by dilation.

As in the [affine proof](affine_patch.md), after normalization F=m+v·r. For |v|<1 the curvature is (1−|v|²)/L². The flat control |v|=1 passes every midpoint test. To decide the sign independently, the three axial clock comparisons suffice **given the full midpoint law**. For example, each positive axial rate ratio within [.76,.84] implies |vᵢ|≤(1/.95−1)/.6 and |v|<.153. This is a target for independent clocks.

## Why a shifted midpoint matters

* F=u gives equal rates and the same null contacts. The score is 1. At exact prepared directions, fractional errors ≤5% per echo keep this separate from 5/4, since the score changes by factors between .95/1.05 and 1.05/.95.
* F=m[1+(rₓ/m)³/2] passes **every** centred antipodal comparison. Shift C,A,B to x ratios 1/3,0,.6. Their rapidities are ½ ln 2, 0, ln 2. Both pairs verify the midpoint. The cubic score is 1.103858 against 3/√8=1.060660, separable at .9% per echo with exact directions.

For absolute error 10⁻⁷ per sign and pilot rate the [inverse bound](pair_chart.md) gives less than .000763 per summed coordinate, hence .0021 per central weight and .0067 in inferred central distance on the twin arms. The echo budgets above assume exact geometry. Real tests must also propagate placement, midpoint and clock calibration errors. The finite sign tests establish a proposed order and alternative gains. They leave event identification, light transfer, the universal midpoint law and the physical scale L open. They supply no horizon area or expansion measurement.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -W error -m "$m.ray_clocks"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_ray_clocks"
~~~
