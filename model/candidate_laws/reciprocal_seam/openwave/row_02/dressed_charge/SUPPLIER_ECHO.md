# How much interference can the field leave after a charge returns?

**Two links at observer 1553752664 bound the field contribution to a one-step interference fringe between 0.95582 and 0.96552** when the partner holds the negative single. This prediction uses a coherent vacuum preparation. Keeping sharp records of the return instead distinguishes the two orders at every positive wait on the complete chart. The charged energy would require an independent clock and phase comparison.

[Calculation](supplier_echo.py) · [Independent controls](test_supplier_echo.py) · [Order comparison](../catalogue_balance/SUPPLIER.md)

## Which receivers would weigh the charge?

Use footprint 79044661257994 on [Level 202, radius 7,904](../../../runs/level202-r7904/manifest.json), release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. A is 1553752664, H is 1553752688 and B is 1553752667. A starts with a double, H and B vacant. On matched replicas A splits with H either before sending its stock to B or after receiving it back. Each final sign at H has weight ½ per order across both collar outcomes.

Suppose H and B each time the wait from delivery to return on matched copies, with calibrated proper durations $t_H,t_B$. Assume an additive [proper-time action](../../../../../../Lean/Geometry/ProperTimeInternalAction.lean#L366) on the stationary supports. A coherent comparison of the two orders must resolve the phase winding and independently correct the field, support, controller and loading contributions. Let $s$ be the resulting early-minus-late action, using $-\hbar$ times the relative phase. If $U,L,D$ are the upper, lower and double excess energies above vacancy, the two readings would be

$$
s_{\rm upper}=U t_H+(L-D)t_B,\qquad
s_{\rm lower}=L t_H+(U-D)t_B.
$$

Adding $k$ per weak load shifts both by $k(t_H-t_B)$. Even unequal durations leave the upper panel invariant under a common shift of $L,D$. Its electric cancellation alone cannot identify $L$.

Use two lower panels with $\Delta=t_{H1}t_{B2}-t_{H2}t_{B1}\ne0$. Then
$L=(s_1t_{B2}-s_2t_{B1})/\Delta$.
At exact clock settings the action errors contribute at most $(t_{B2}\epsilon_1+t_{B1}\epsilon_2)/|\Delta|$. With clock uncertainty, enclose the full quotient over the measured intervals and reject a denominator interval containing zero. A third timing pair tests the prediction with both coefficients fixed. A separate calibrated $L-U$ would instead let the upper panels suffice.

The [terminal hand](../../../coupled/coupled_run.cpp#L225-L245) at A reports 98 and 182 pulse units on different preparations, raw and chart-corrected. H and B both have unacquired clock words. A field wait counts comparisons. No pair of proper durations or corrected order phases was recorded here.

## Which records distinguish the two orders?

The [supplier receipt](../catalogue_balance/supplier.json) gives waits zero and one. The [delayed comparison](../../row_01/single_listener/delay.json) adds wait two. The [listening pairs](../catalogue_balance/listeners.json) supply the first response to each opening separately. The [geometry check](../catalogue_balance/listeners.py) verifies the reciprocal slots, enrolled connectivity and both complete incident faces at the measured seams in block 1486. These are replica calculations on an archived booking. Use any finite connected trivalent completion with these first readings and the [area-weighted rule c2](../../../SPEC.md#declared-construction). Both orders run the same free forward updates with no other differing currents.

Subtract late from early in thirds of $e$. On H upper every kick difference vanishes. On H lower the opening difference $d$ is $(3,-3)$ toward H and B at A and zero elsewhere. The two closing writes subtract $d$. Write $R_n$ for the difference after closing at wait $n$. At A the readings on the two seams are $(0,0)$, $(-1,1)$ and $(-20/9,20/9)$.

For each $n>0$, A compares adjacent waits on separate preparations using just these two seams. The [charge calibration](../../row_01/single_listener/WAIT.md) and [AllWait.opposite](../../row_01/single_listener/AllWait.lean) give the sign under the geometric and spectral hypotheses there. In the present units

$$
q_n=-d^\mathsf{T}(R_n+R_{n-1})>0,\qquad q_1=6,\qquad q_2=58/3 .
$$

An absolute error $\epsilon$ in each signed difference contributes at most $12\epsilon$ to this test. The sign supplies no uniform resolution for long waits.

## Independent check with one quiet listener

Let $C$ be the oriented seam by face matrix, $W$ the positive diagonal matrix of face areas and $T$ the owner by face corner counts. Each area is the number of corners divided by six. Write $(E_n,B_n)$ for the free difference starting from $(d,0)$, so $R_n=E_n-d$. With $h=1/3$ the update is

$$
B_{n+1}=B_n-hW^{-1}C^\mathsf{T}E_n,\qquad
E_{n+1}=E_n+hCB_{n+1}.
$$

The [trivalent identity](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean#L191) gives $18W-2C^\mathsf{T}C=T^\mathsf{T}T$. Thus $F=W^{-1}C^\mathsf{T}C/9$ is self-adjoint in the $W$ metric with spectrum in $[0,1]$.

Set $\beta=B_1$. If $T\beta=0$, the three corner values at each owner sum to zero. Adjacent owners share two of these values, counting repetitions, so the third must agree as well. The same unordered triple would occur throughout the component. At A, two absolute differences of its corners are both 3 since $R_1=hC\beta$. The third could only be 0 or 6. Yet 1553752968 toward 1553752644 gives $1/3$ on the first update, a corner difference of 1. Hence $T\beta\ne0$. This contradiction survives errors below $1/9$ in each of the three electric differences.

The vector $\beta=-hW^{-1}C^\mathsf{T}d$ is orthogonal to $\ker C$ in the $W$ metric. Since $T\beta\ne0$, it has a component at an eigenvalue strictly between 0 and 1. Consequently $\|F^m\beta\|_W$ decreases strictly for all $m$.

Suppose $B_n=0$ at a positive wait. The recurrence
$B_{k+1}=2B_k-B_{k-1}-FB_k$
is odd about each zero, so the zeros at 0 and $n$ imply period $2n$. Every vector of that period has rational entries. Rearranging the recurrence shows that $F$ maps their integer span into itself. All $F^m\beta$ would therefore have a common denominator. A bounded set of such vectors in finite dimension is finite, contradicting strict decrease.

The [conserved positive form](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean#L340) is
$Q(E,B)=E^\mathsf{T}E+B^\mathsf{T}WB-hE^\mathsf{T}CB$.
Expand $Q(R_n+d,B_n)=Q(d,0)$ and use $hCB_n=R_n-R_{n-1}$. This gives $q_n=Q(R_n,B_n)>0$ because $B_n\ne0$. In particular the complete sharp return words differ at every positive wait.

**Control.** On a separate closed chart of 16 periodic hexagons the exact check compares the two-seam formula with the full form through 24 waits. A changed rule applies $(E,B)\mapsto(E-hCB,-B)$ before every update, on the same links in both orders. It gives the same first response from zero magnetic difference and restores the entire opening on the second step. This map followed by the update is an involution since the magnetic reflection inverts each shear in the resulting symmetric product.

## If the field is kept coherent

A sharp record of the order would spoil the interference. Consider separately the [c4 displacement and c5 vacuum](ECHO.md) in the radiative modes with a common initial centre and no copies of the path. Let $x_j$ be the eigenvalues of $CW^{-1}C^\mathsf{T}/9$, $d_j$ the components of $d$ in that orthonormal basis and $\Omega_j=3\sqrt{x_j(1-x_j/4)}$. The zero modes return exactly. In each positive mode the field step rotates the displacement in the conserved metric. The squared length left by the two kicks is $Q_j(n)=4d_j^2\sin^2(n\theta_j/2)$ with $2-2\cos\theta_j=x_j$. Thus $\sum Q_j(n)=q_n$. The vacuum overlap gives the field factor $V_n$ in the fringe,

$$
-\log V_n=\sum_{x_j>0}\frac{Q_j(n)}{4\kappa\Omega_j}
\ \ge\ \frac{q_n}{108\sqrt3},\qquad \kappa=18 .
$$

At waits one and two the factors multiplying $d_j^2$ are $x_j$ and $4x_j-x_j^2$. Hence $4q_1-q_2=\|R_1\|^2$. As a check the calculation reconstructs this square directly from the [three complete launch rims](../../row_01/single_listener/record.json). It uses only the chart from that separately timed experiment. The weights $d_j^2/18$ sum to one. The first two moments are $m=q_1/18=1/3$ and $s=(4q_1-q_2)/18=7/27$. The one-step loss $-\log V_1$ is the weighted mean of $f(x)=\sqrt{x/(1-x/4)}$ divided by 12.

Two distributions bound that mean. Each has the measured moments.

| Bound on mean | Points | Weights |
|---|---|---|
| Lower | $0,\ 7/9$ | $4/7,\ 3/7$ |
| Upper | $1/9,\ 1$ | $3/4,\ 1/4$ |

Indeed $f'''(x)>0$ on $(0,1]$. The quadratic interpolating at 0 and tangent at $7/9$ lies below $f$ by the sign of the interpolation remainder $x(x-7/9)^2 f'''(\xi)/6$. One can take the endpoint 0 by continuity from positive endpoints. The quadratic tangent at $1/9$ and interpolating at 1 lies above by the factor $(x-1/9)^2(x-1)$. Their means depend only on $m,s$ and are attained on the listed distributions. Exponentiating gives **$0.95582<V_1<0.96552$** with outward rounding. This conditional interval concerns the field alone. It supplies neither the controller overlap nor an electron rest energy.

Run from the repository root.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.supplier_echo
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_supplier_echo.py
~~~
