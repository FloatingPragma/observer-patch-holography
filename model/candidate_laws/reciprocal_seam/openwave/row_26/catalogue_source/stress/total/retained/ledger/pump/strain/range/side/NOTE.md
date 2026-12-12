# One exterior turn weighs the three magnetic faces

**An exterior pulse and three waits recover the two magnetic weights and the three electrical gains of the symmetric interior.** The owners predict the independent pressure ticket even though their pulse never excites the stored difference mode. With asymmetric changes the predicted first variation remains exact. A pair of controls proves why one must keep interior readings even when observers can follow every exterior mean and the net inward work for every wait.

[Replay](read.py) · [Receipts](readings.json) · [Tangent and exterior tests](test_side.py) · [Scalar proofs](Side.lean) · [Two-probe comparison](../NOTE.md) · [Work derivative](../../NOTE.md)

## What the owners compare

Use the same powered assembly and clock copies as the two-probe comparison, release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are computed experiments with fresh launches on the archived contacts. Keep the signed delivery and its matched blank. After delivery add just one positive [exterior turn](../../../readings.json) around 77347. Split the hands after the turn, then let the field run freely to the chosen stop. Use matched c3 and c6 counts and the same hands at 1374 and 1312. Subtract the otherwise identical trials without the turn. This contrast is linear and independent of the stored sign and ticket. For a quadratic work reading take half the sum of opposite turns minus the zero-turn control, using fresh copies.

Take measured magnetic means $B$ as in the electric update. At the shared face 77339 call them $w_n$. Inside, form the column $y_n$ of the average of the two end readings on 77348 and 77458, then the middle reading on 77352. At the first wait also keep $F$, the sum over exterior contacts of their signed electric means oriented by the shared face.

| Wait | Shared | Ends | Middle |
|---:|---:|---:|---:|
| 1 | $4/57$ | 0 | 0 |
| 2 | $1385/19494$ | $20/513$ | $16/513$ |
| 3 | unused | $5551/58482$ | $7178/87723$ |

The pulse initially writes no interior contact. The recorded face neighbours suffice for these waits. Further exterior neighbours can first change the third interior reading only through one of the two measured shared readings.

## Use the energy current to set the absolute scale

Test positive diagonal gains on the same contacts. Keep the exterior fixed. In the [reciprocal updates](../../NOTE.md) use electric gains $a$ at each end-to-middle contact, $b/5$ at each of five contacts from either end to the shared face and $c/4$ at each of four such middle contacts. Write $u,v$ for the magnetic weights at each end and at the middle respectively. The magnetic gains are their reciprocals. At the registered setting $a=u=v=1$, $b=5$, $c=4$. Other settings are virtual instrument controls.

The first contrast on each of the fourteen inside contacts bordering the shared face is $C_{j2} w_1/3$ since only its shared neighbour responds. Thus the next magnetic step and the [face-to-seam current](../../../../NOTE.md) give
$$
 k=2b+c=3[-57(w_2-w_1)-F]/w_1,\qquad
 J_{\rm inside}=k w_1^2/324 .
$$
The factor 57 is three times the shared magnetic weight. For the current, weight each inner electric product by its gain and use the vanishing initial interior displacement. The replay finds $F=-43/114$, $k=14$, $J_{\rm inside}=56/263169$. This is the pulse's work on the first step. It is separate from the stored energy.

Eliminating the internal electric readings gives
$$
 -9(y_{n+1}-2y_n+y_{n-1})=Z(y_n-\mathbf1 w_n),\quad
 Z=\begin{pmatrix}(a+b)/u&-a/u\\-2a/v&(2a+c)/v\end{pmatrix}.
$$
Recover all four entries without inserting these gains,
$$
 Z=[9y_2,\ 9(2y_2-y_3)]\,[\mathbf1 w_1,\ y_2-\mathbf1 w_2]^{-1}
 =\begin{pmatrix}6&-1\\-2&6\end{pmatrix}.
$$
The input determinant is $-w_1^2/9$. Write $(f,g)^T=Z\mathbf1$ and $r=2Z_{12}/Z_{21}$ in one-based indexing. Reciprocity yields
$$
 u=k/(2f+rg),\quad v=ru,\quad a=-uZ_{12},\quad b=uf,\quad c=vg .
$$
Without $k$ all five coefficients can scale together. Two waits leave $a$ invisible even with $k$. These statements concern exact means, with no claim of sampling precision. [Lean](Side.lean) checks the determinant, absolute normalization and net payment reductions.

The difference of the end faces has eigenvalue $Z_{11}$ under the full three-face recurrence. It does not couple to the shared or middle faces. The pressure ticket therefore has $X_2/X_1=2-Z_{11}/9=4/3$. The replay checks the held ticket by actually launching its independent initial magnetic displacement. In the clamped class of the work derivative, the field pressure from a physically identified logarithmic strain is $-361 Z_{11}'/5$ on the additive clock.

The result holds to first order under **all** independent gain changes on the sixteen interior field contacts and three faces. Each parallel group enters the magnetic recurrence by its sum. Split the perturbation into parts even and odd under swapping the two ends. Both the averaged readings and the ratio on the sign-reversing pressure ticket are invariant under that swap. Their derivatives kill the odd part. On the even part the calculation is exact. The tests check all eight aggregate directions symbolically. Finite asymmetry can mix the modes.

## Why the outside alone misses the response

Put $W=\operatorname{diag}(2,1)$ and let $Z_0$ be the registered two-by-two matrix above. Define
$$
 Q=\frac1{1+2t^2}\begin{pmatrix}1-2t^2&-2t\\4t&1-2t^2\end{pmatrix},\quad
 D=\operatorname{diag}(Q\mathbf1),\quad S=D^{-1}Q .
$$
Take the magnetic weights from $D^2$ and the new $Z=S Z_0 S^{-1}$. Read $a,b,c$ back from $D^2 Z$ by the displayed stencil. These give positive diagonal gains near zero. Since $Q^TWQ=W$, $S\mathbf1=\mathbf1$ and $(2b,c)S=(10,4)$, every response to an exterior launch starting with zero interior contrast has $y_n=S y_n^{(0)}$ and exactly the old shared response. Indeed the shared recurrence receives only $(2b,c)y_n-k w_n$, which is unchanged. Induction gives identical exterior electric and magnetic mean contrasts at every wait. The weighted interior sum entering the shared magnetic update is therefore unchanged. Its two successive values multiplied by the shared magnetic reading determine the same total inward pulse work. This argument concerns mean displacements and their quadratic pulse work. It does not identify each interior payment or an arbitrary noise or support measurement.

The first possible front times also persist. The gains stay positive on the same face adjacencies and the first nonzero contributions along shortest face paths have the same sign for a one-face magnetic impulse. Nevertheless $Z_{11}'(0)=8$ with respect to $t$. The ticket slope is $-8/9$. Even the total magnetic weight $2u+v=3$ stays fixed. The tests compare 24 successive exterior drives at $t=0,\pm1/64$. The interior records distinguish all three.

## Which area is calibrated?

On the [registered chart](../../../../../../../../../../../SPEC.md) c2 specifies the magnetic weights by counting corners in sixths. The electrical measurements independently recover those weights here. This chart is unchanged by the supplied launches. Its weights do not vary continuously with the stocks. The quoted long-wave calibration assumes a fully enrolled triangular region away from pentagons. The merged 114-corner face of this experiment has different neighbours. No measured correspondence here makes a change in the recovered magnetic weight a change of proper area enclosing a fixed volume, or supplies the omitted support work. The negative control varies local coefficients in the virtual strain class. It is no alternate registered run.

From RER with the adjacent Collider and mounted archive run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.strain.range.side
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --verify --full
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Side.lean")
~~~
