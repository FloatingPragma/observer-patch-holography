# Can another choice of weights give one added recoil?

**Every nonzero axial combination gives different added curvatures on two orientations of the same line.** The conclusion holds on the original exchange chamber and when B adds the one-cell electric reader. It includes a pulse on both stocks together, one on L alone and an opposite pulse on U. A separate set of opposite pulses tests the prediction without entering the fit.

[Observer counts and decoder](weak_recoil.py) · [Independent word calculation](test_weak_recoil.py) · [Whole-body comparison on sixteen stocks](../../row_26/vacuum_release/retarded/cold/source/body/NOTE.md)

## Which positions move?

Use the [stored singlet and delivered weak doublet](WEAK_ORBITAL.md) at B 1553752667, A 1553752664 and H 1553752688 on `20261203-electric-seams-v1/level202-r7904`, opening 79044661257994, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. On replicas compare the held blank with the lowest selected delivery for bins 1 and 3 of the fifth turn at 10. The bins have the same slow sign and opposite fast signs. The held pair has one U and one L. The delivery has one U and two L. No distinction is made between the two lowers. The donor stays parked on the held alternative and contributes no pulse work.

B reads the sums $Z_L,Z_U$ of the axial coordinates of each kind. Use the same unit port bearings and axis as the [field comparison](ORBITAL_FIELD.md). The sums are on the instrument's chart. A pulse adds phase $q(aZ_L+bZ_U)$ to the entire word. On fresh copies measure the odd probability at every exchange for each pulse. Sum to obtain mean exchange work relative to zero pulse in neutral units. All exits contribute. First use the original unit exchange, then the [signed one-cell meter](ORBITAL_FIELD.md#work-and-recoil-of-the-same-additional-charge), retaining its field outcomes. The field step is parked during both readings. The position phase leaves the initial charge and field probabilities fixed.

## Infer the entire quadratic form

Let $H$ be the sum of odd projectors, $X=aZ_L+bZ_U$ and $v$ a normalized input. Differentiating the work twice at zero gives
$$
 \langle v|[X,[H,X]]|v\rangle=(a,b)D(a,b)^T.
$$
This defines a symmetric two by two matrix $D$. Fit each preparation separately using $(1,0),(0,1),(1,1)$. For these choices a single exchange changes $X$ by zero or plus or minus one of $d_1=1-1/\sqrt5$, $d_2=2/\sqrt5$. Joint motion of L and U has zero phase change when they exchange. Hence the mean of the two opposite costs has form $\sum_j A_j(1-\cos d_j q)$. Invert at $q=1,3$ for $\sum_j d_j^2 A_j$. The diagonal entries follow from the first two profiles. Subtract their sum from the third value and divide by two for the off-diagonal entry.

Write $B_k=D_{{\rm delivered},k}-D_{{\rm held},k}$. The fitted entries are rounded here. The last column includes the counting uncertainty.

| Contacts | Bin | LL | LU | UU | Lower bound on least eigenvalue |
|---|---:|---:|---:|---:|---:|
| Internal | 1 | .17004 | −.12631 | .54051 | .1306 |
| Internal | 3 | .14585 | −.05044 | .12387 | .0827 |
| Electrical | 1 | .16117 | −.11972 | .53392 | .1255 |
| Electrical | 3 | .13823 | −.04781 | .12124 | .0807 |

Both differences have rank two. If adding a single coordinate left the original responses unchanged and coupled through a single linear combination of the two pulse strengths, its contribution would have rank at most one. Even allowing both contributions, the eigenvalues of $B_1-B_3$ lie in **[.0091, .4318]** internally and **[.0091, .4265]** electrically. Every common real nonzero weighting distinguishes the two bins. A single added curvature independent of the second sign fails on either instrument.

For the held-out profile $(1,-1)$ the possible frequencies include $2d_1,2d_2$ as well. Use independent pulses of both signs at 1, 3, 5 and 7. Invert all four frequencies. Compare the difference to the prediction $B_{LL}+B_{UU}-2B_{LU}$.

| Contacts | Bin | Prediction | Opposite-pulse reading |
|---|---:|---:|---:|
| Internal | 1 | .9622 to .9641 | .9629 to .9635 |
| Internal | 3 | .3696 to .3716 | .3703 to .3709 |
| Electrical | 1 | .9336 to .9355 | .9343 to .9348 |
| Electrical | 3 | .3541 to .3561 | .3548 to .3554 |

The comparison excludes the stated additive interpretation on this axis. The second sign may specify internal structure or the stored pair may participate differently after delivery. A clocked charge alone cannot decide between those accounts. The result does not exclude a common rest mass with different internal work.

Use seed 79044661258011 and $N=2^{44}$ simulated binary trials per setting. The simultaneous 99% radius for up to 8,192 frequencies is $r=\sqrt{\log(16384/.01)/(2N)}+10^{-9}$. Multiply $60r$ by the sum of absolute inverse weights for each curvature. For the fitted profiles this gives $\delta<0.0000911$. Each $D$ has diagonal errors at most $\delta$ and off-diagonal error at most $3\delta/2$, so its spectral error is at most $5\delta/2$ by the row sum. Subtract $5\delta$ from the least eigenvalue of each increment and $10\delta$ from the least eigenvalue of their contrast. The opposite-profile prediction costs at most $10\delta$ per bin. These bounds assume the supplied pulse convention, selection and clock calibration.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_recoil
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_recoil.py
~~~
