# The exterior pays on the additive clock too

**The exterior operators supply at least 31% of the stored mean field energy** even if the two sides interleave their individual swaps. The programme on each side must finish one circuit before beginning its next, with the signed circuit counts of the [four drives](../NOTE.md). A stronger arrangement uses a fair coin to choose which side goes first in each block. Then the outside operators supply more than the entire stored amount. The inside operators recover the excess on their net field meters.

[Replay](read.py) · [Bounds](readings.json) · [Direct spectral checks](test_clock.py) · [Scalar identities](Clock.lean) · [Additive clock calibration](../../../../../NOTE.md)

Keep the same 15 owners, exterior star, blanks, paired counts, controls and three tickets as in the [transfer](../NOTE.md). Release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The calculated bounds use the archived geometry and new preparations. The exterior beyond the sampled contacts can be any completion obeying the [registered face construction](../../../../../../../../../SPEC.md#electric-seams).

## What the two groups compare

At each booked block compare the field means before and after the writes, subtracting the undriven preparation. Each side also records its own signed circuit list. Use fresh copies for incompatible readings. Price the changes in the generator of the additive mode angles per field exposure. Count recovered energy with its sign. The final three-square measurement gives **814.713487 to 814.713488** in these units, independently of the route and order of the drives. These are mean differences at exact calibration.

| How operations in each block are booked | Exterior contribution |
|---|---:|
| Interior first | 463 to 479 |
| Exterior first | 1601 to 1617 |
| Equal weights for the two orders | 1039.400 to 1040.807 |
| Any order of whole circuits | 344 to 1736 |
| Any merge of the two swap lists | 256 to 1824 |

Under equal weights the net **interior** contribution is between **−226.094 and −224.687**. The bounds hold on every ticket and on reversing the common sign. The [31% guarantee](Clock.lean) also holds under any common convex combination of these two field meters by linearity. This interval check makes no choice of physical energy convention. They compare field payments by the two sets of actuators. They do not define a unique local energy current for this nonlocal clock.

For a finite comparison let $e_o,e_s$ bound additional absolute errors in exterior payment and stored price on the same scale. The all-orders sign survives $e_o<256$. The stronger fraction survives $e_o+0.31e_s<3.35$ because $256-0.31\cdot815=3.35$. Under equal weights the exterior payment still exceeds storage if $e_o+e_s<224$. These are error budgets. The replay uses expected records without sampling or imperfect gates.

## Why order matters

In the notation of the transfer put $F=f(K/36)$ with
$$
 f(x)=\frac{\arcsin\sqrt x}{\sqrt{x(1-x)}}=\int_0^1\frac{dv}{1-(1-v^2)x},\qquad f(0)=1.
$$
This is the positive-angle branch $\theta/\sin\theta$ for a mode with $x=\sin^2(\theta/2)$. It leaves the specified stationary price unchanged. For a parked electric write $u$ the price is
$$
 u^\top F(2E+u-CB/3)/36.
$$
Indeed each mode's conserved quadratic is multiplied by its own clock factor, so its electric and mixed terms pick up the same multiplier. The common stationary gradient contributes zero when summed over each closed circuit. The final displacement is confined to $Kd=6d$, giving total price $722f(1/6)$.

Let $P$ mask the inside contacts. For a block $u$ give the outside its share by replacing only the left $u$ by $(I-P)u$. This symmetrized price is realized by averaging the two orders. Doing the inside first increases the outside price by $(Pu)^\top F(I-P)u/36$ relative to that average. Doing it last changes the sign of this correction. Both operations lead to the same fields because there is no free advance between them. In the quadratic comparison $F=I$, so every such correction vanishes.

Write $e_t$ for the displacement just after block $t$, with $e_{-1}=0$. The free update implies $2E+u-CB/3=e_{t-1}+e_t$ on the displacements. The four successive $e_t$ are
$$
 9a,\quad -9a+9b,\quad -9b+md,\quad (m/3+n)d.
$$
Substitute the four drives and $L=K-18I$. Terms involving $a^\top Fd$ cancel. Both $b$ and $PLb$ are perpendicular to $d$, which is an eigenvector of $F$. The [four-block identity](Clock.lean) yields the symmetric payments
$$
 W_{\rm out}=\frac{a^\top FPLb-(PLa)^\top Fb}{4},
 \qquad W_{\rm in}=722f(1/6)-W_{\rm out}.
$$
Taking $F=I$ recovers 722 outside and zero inside. Reversing $b$ negates the symmetric exterior result. Setting $b=0$ gives zero symmetric exterior payment even though some compensating writes can be outside. Setting $m=n=0$ leaves the symmetric exterior result unchanged and the final field empty.

## A bound with no chosen exterior

The [finite phase calculation](../../../../../../opening/dilation/NOTE.md) uses $0\le K\le9I$. Expand the integral in powers of $x$. The coefficient at $k$ is $4^k/[(2k+1)\binom{2k}k]$ and the uniform tail after degree 24 is at most $1/(3\cdot4^{24})$. For $Y=2K/9-I$ substitute $x=(1+Y)/8$. At $Y=\cos t$ the coefficient of $\cos(jt)$ in $x^k$ is $(2-\mathbf 1_{j=0})\binom{2k}{k+j}/16^k$. These coefficients are nonnegative.

For a given vector compute the Chebyshev vectors $T_j(Y)v$ only while the next multiplication has known face incidences on every nonzero seam. If two lists reach degrees $r,s$, their pairings determine the mixed moments through $r+s$ by $2T_iT_j=T_{i+j}+T_{|i-j|}$. The remaining cosine coefficients and the uniform tail, multiplied by the two norms, bound all omitted terms since $\|T_j(Y)\|\le1$. The receipt uses rational arithmetic throughout. Separate numerical tests evaluate the full priced sequence on two finite matrix controls.

## Even if individual swaps interleave

For each pair of unit circuits on opposite sides in the same block, with signed electric totals $v,w$, either order shifts the symmetric exterior payment by at most $|v^\top Fw|/36$. Sum those bounds over all such pairs and blocks. The three inside and four outside circuit columns give twelve cross terms. Include the last block even though $d^\top Fb=0$, since its two inside circuits can be separated.

When two circuits overlap in time, bound each pair of individual writes instead. The only coupling between sides in $K$ comes from face 77339. Writing $h=PC_2$, $o=(I-P)C_2$ gives $K_{IO}=ho^\top/19$. Each row of $K$ has absolute sum at most 12. A seam meets at most two faces and each has at most six times its weight in nonzero incidences. For $s=(1-v^2)/36$ let $R=(I-sK)^{-1}$. The full and restricted resolvents have absolute row sums at most $3/2$ by the geometric series. Block multiplication gives
$$
 R_{IO}=\frac{s}{19}(I-sK_{II})^{-1}h\,o^\top R_{OO}.
$$
By symmetry the same bound holds on column sums. Integrating bounds each cross entry of $F$ by $(3/2)^2/(54\cdot19)=1/456$. Thus a pair of overlapping circuits with absolute write sums $l,k$ costs at most $lk/(456\cdot36)$ in deviations from the symmetric allocation.

Charge an overlapping pair to the later circuit start. Each start can meet at most one unfinished circuit on the other side. The seven absolute write sums including staging and return are $12,12,16$ inside and $48,14,26,20$ outside. Add the conservative overlap bound to the whole-circuit bound, retaining both allowances even where a pair is counted twice. The resulting lower bound exceeds 256 on each ticket. Extra cancelling circuits, changes of the programme during a circuit or inserted free waits fall outside this estimate.

A positive net field payment addresses the supply side of the experiment. The equipment may also dissipate or store energy. A complete gravitational source needs those contributions and support stresses included or bounded. The two clock conventions already disagree on the exact amount of work even with identical observer records.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.clock
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Clock.lean")
~~~
