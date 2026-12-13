# Keeping the field price fixed through a primary release

On the [two paths](../../release/NOTE.md) observer 1047 and its two possible partners still see the same change of destination after we balance both field prices. Neutral blockers still reproduce the change. A paid preparation can therefore separate **field price** from **which vacancy receives a charge**, even on the additive clock.

[Replay](read.py) · [Bounds](series.py) · [Signed circuits and prices](readings.json) · [Independent tests](test_after.py) · [Scalar identities](After.lean)

This is a simulated follow-up on release 20261203-electric-seams-v1, level202-r7904, footprint 79044661257994, blocks 1485 and 1486, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Use the same short addresses, native ballots, A and B settings with equal weights, common centred transverse blank and zero incoming magnetic displacement. Count one primary pass with no booked motion after release. Compare the recorded strict writes and the mean field price immediately before and after. All numbers concern expected readings at exact preparation probabilities.

## What the operators pay

The first four columns are **changes** of additive field price at release. X means moving a neutral upper to 1042 in the low preparation, Y to 936. Blocking both gives the same change as high. The last column compares final prices. Each change has absolute error below $4\times10^{-12}$ and each contrast below $8\times10^{-12}$, exclusive of displayed rounding.

| Preparation | Low | X blocked | Y blocked | Both blocked or high | High minus low |
|---|---:|---:|---:|---:|---:|
| Original | −0.0108885443 | +0.0015301721 | −0.0125536612 | +0.0000568169 | 0.1776120279 |
| Balanced, release both | 0 | −0.0000958809 | −0.0000958809 | 0 | 1/6 |
| Balanced, release one at random | 0 | 0 | 0 | 0 | 1/6 |

For the quadratic meter all four changes are exactly zero in all three tests. High minus **jointly blocked low** stays exactly $1/6$ on both meters even in the original preparation for matching transfer outcomes. Their writes agree. The [static difference](../../NOTE.md) $g$ satisfies $C^\top g=0$, $\|g\|^2=6$ and is perpendicular to the low displacement, every write and every extra circuit.

The balanced preparations add three common, parked electric circulations on faces 22, 24 and 55, before the release. The receipt lists the link indices in [chart order](../../release/read.py) and the signed mean number $n$ of each turn. Perform $\lfloor n\rfloor$ or $\lfloor n\rfloor+1$ with the latter probability $n-\lfloor n\rfloor$. Reverse the word for negative counts. The replay verifies both directions restore every stock and tag on every preparation and leave the six source contacts and eight possible writes untouched. The extra work is supplied equally across arms. Only the incoming means enter the change in price. Counts solve three field balance equations, with no input from probe motion or gravity.

In the last test choose X or Y with equal probability, replacing each unused double by a single weak lower of identical charge before preparation. Pool the copies for the table. A selected path keeps every partner and transfer probability. The pooled probability of transfer at 1047 falls from $1/2$ to $1/4$. By linearity the three mean exterior differences of the two-path experiment halve, with unchanged first counts. Individual releases can exchange energy. These balances do not include the material, actuator or support contributions to stress and establish no free fall law.

## Why ordinary averaging fails

Use the [positive-angle clock](../../../../../stress/total/retained/ledger/pump/clock/NOTE.md) with $K=CA^{-1}C^\top$, $X_0=K/36$ and $F=f(X_0)$, where $f(0)=1$ and $f(x)=\arcsin\sqrt{x}/\sqrt{x(1-x)}$. For the selected oriented unit writes $u_j$, let $z=\sum_j u_j$. The independent fair outcomes give a total write $w=3\sum_j b_j u_j$ with $b_j\in\{0,1\}$. For incoming mean $P$ the expected bill is
$$
 B=\frac{3P^\top Fz+(9/4)(z^\top Fz+\sum_j u_j^\top Fu_j)}{36}.
$$
The sum of diagonal terms accounts for the spread of the outcomes. The quadratic meter sets $F=I$ and every active link has $P^\top u_j=-3/2$.

Let $x,y$ be the two changes in $z$ on blocking the respective paths. When both paths are active, every common incoming field cancels from
$$
 B_{00}+B_{11}-B_{10}-B_{01}=x^\top Fy/8=0.00019176179118\ \pm 1.6\times10^{-11}.
$$
Thus no common field can balance all four arms in that schedule. When both endpoints balance, at least one single blocker must pay half the difference in magnitude. Releasing one path at random removes the cross term exactly. In both schedules solve $B_{00}=B_{11}=B_{10}-B_{01}=0$ with three signed means rounded to twelve decimals. A one-turn error on any circuit shifts a bill by more than $10^{-4}$.

## Which exterior was assumed?

The [area-weighted bound](../../../../../../../../../../../Lean/Screen/AreaWeightedFaceStep.lean) gives $0\le X_0\le I/4$ on any compatible completion. Four [additional rings](extension.json) bring the chart to 374 faces. Each applied step requires both incident face records on every nonzero input contact. Five powers suffice for every degree-ten moment by taking inner products of powers on the two sides. Omitting one ring fails this coverage check.

Expand $f(x)=\int_0^1(1-(1-v^2)x)^{-1}dv=\sum_n a_n x^n$ with $a_0=1$ and $a_n=2na_{n-1}/(2n+1)$. In $x^n$ the coefficient of $T_j(8x-1)$ is $(2-\delta_{j0})\binom{2n}{n-j}/16^n$. Keep $n\le30$, $j\le10$. The exact sum of discarded coefficients through order 30 plus $4^{-30}/3$ bounds the uniform error by $2\times10^{-13}$. With $\|P\|<30$ and $\|w\|\le6$, multiply this error by $(360+36)/36$ for one bill. The replay checks the residual after rounding the counts. Lean checks the scalar cancellation, obstruction, mixing and error arithmetic. The tests also diagonalize a finite compression and enumerate every strict outcome as a separate check.

Run from RER. Omit the Collider option to use the saved records.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support.static.stress.after
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -W error -m "$m.read" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/After.lean")
~~~
