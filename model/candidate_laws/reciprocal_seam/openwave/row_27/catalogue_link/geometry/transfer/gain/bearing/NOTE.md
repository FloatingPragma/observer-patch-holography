# Which way did the energy of the opening go?

**Three receivers see the same 1054 release change direction.** Receiver 1049 measures a turn of **120°**. Receivers 916 and 919 each measure **13.8979°** on the next record. The angles use a local metric calibrated with electric turns on each receiver's own contacts. A neutral occupation change at fixed initial field reproduces all three turns. It changes which way the pulse **leaves** 1054. Sending through the same exit on both sources gives identical bearings.

[Opening and ballots](../../../../../../row_26/catalogue_source/transfer/support/static/release/NOTE.md) · [Free propagation](../../../../../../../SPEC.md#declared-construction) · [Replay](read.py) · [Receiver records](readings.json) · [Tests](test_bearing.py) · [Lean](Bearing.lean)

## Identify one mark

Keep the two 916/924 preparations and compensators of the linked release. These are simulated comparisons on archived contacts of footprint 79044661257994, release **20261203-electric-seams-v1**, level202-r7904, blocks 1485 and 1486, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Add 1553752000 to short addresses. The stationary source contributes an extra $1/6$ on the high preparation.

In one primary pass the double at 1054 meets 1042 on low and 1055 on high. Compare the mean fields conditioned on **the record at 1054** that the charge moved versus stayed. Both groups have probability one half. Keep the other openings unsorted. The [test](test_bearing.py) sums all 256 joint alternatives for each of two supply settings, then advances the two conditional means separately. Their difference starts with a three-unit write to the chosen neighbour. All common incident signals cancel. We compute the conserved energy flow of this **difference signal**. Subtracting the two total energy flows instead would include interference with the background.

Each receiver compares its three outward electric readings and three surrounding magnetic readings on separate copies. Use the first local c6 record with a nonzero difference, under the c3 correspondence. The [replay](read.py) checks both sides of every active edge through the two advances. No unresolved exterior choice enters. These are first changes of conditional means at known appointments. A single-shot alarm or an elapsed proper time would need additional calibration.

## A local energy balance

Give each face its magnetic term and half the electric square on each boundary contact. In units of $1/36$ the resulting share of the c2 quadratic is

$$
 U_f(n)=A_f B_f(n) B_f(n+1)+\tfrac12\sum_{j\in\partial f}E_j(n)^2.
$$

Indeed $AB(n+1)=AB(n)-h C^\top E(n)$ supplies the mixed term of the [conserved form](../../../../../../../../../../Lean/Screen/AreaWeightedFaceStep.lean#L287). Orient a contact with positive incidence on $f$ and negative on $g$. Write $u,v$ for its successive electric readings and $x,y$ for the two magnetic readings on the later record. Then $v-u=h(x-y)$. This edge contributes $-hx(u+v)$ to the change of the magnetic term on $f$. Including the electric share gives

$$
 \Delta U_f\big|_j=(v^2-u^2)/2-hx(u+v)=-J_{fg},\qquad
 J_{fg}=\tfrac h2(u+v)(x+y)=-J_{gf}.
$$

The [finite identities](Bearing.lean) check these signs. The [replay test](test_bearing.py) verifies the balance on all 100 faces for both advances. This allocation is symmetric in the two owners of the shared electric term. A different local allocation can change the current.

At the front $u=0$, so $J_{fg}=(x^2-y^2)/18$. Around any trivalent receiver the three cyclic flows sum to zero. The magnetic readings alone then predict the same current as the joint electric and magnetic measurement.

## Which metric is measured?

Order the receiver's faces cyclically so the positive and negative incidences on each outward contact are consecutive. On separate calibration copies replace the doubles with same-charge lowers to silence primary release. Use one signed turn on each of faces 27, 28, 54, 57, 58 and 79, shared among the three receivers. Exchange neighbours differing by a unit charge and exchange them back around the rest of the rim. The saved words specify the rim and order. The replay checks both signs, the restored tags and the three local replies at every receiver.

Each receiver sees three pilot columns of the form $(1,-1,0)$ and its cyclic permutations, up to order. Their Gram matrix in the declared equal electric work units is $3I-\mathbf1\mathbf1^\top$. Project any current onto these three measured columns. The dot product of the projections divided by three equals the original dot product on the zero-sum plane. This gives a two-dimensional comparison without fitting coordinates to the pulse. Equivalently take orthonormal axes $(1,-1,0)/\sqrt2$ and $(1,1,-2)/\sqrt6$. The two currents $p,q$ give the signed turn

$$
 \theta=\operatorname{atan2}\left(\mathbf1\cdot(p\times q)/\sqrt3,\ p\cdot q\right).
$$

| Receiver | Face order | First record after opening | Low current | High current | Common multiplier |
|---|---|---:|---|---|---:|
| 1049 | 58, 27, 28 | 1 | $(-1,1,0)$ | $(0,-1,1)$ | $1/18$ |
| 916 | 79, 58, 54 | 2 | $(-4,4,0)$ | $(-4,3,1)$ | $1/5832$ |
| 919 | 58, 79, 57 | 2 | $(4,-1,-3)$ | $(4,0,-4)$ | $1/5832$ |

At both later receivers the scaled dot product is 28 and the oriented triple product is 12. Thus $\tan\theta=\sqrt3/7$. A common nonsingular linear change of receiver coordinates preserves non-collinearity. Its determinant gives the orientation change. Reporting a sign requires keeping the stated handedness.

**Resolution.** If each input difference is accurate to $\epsilon=10^{-5}$, the error in one crossing current is at most $(2\epsilon/6)(|x+y|+|u+v|+2\epsilon)$. The Euclidean norm of the three bounds divided by the current norm gives a sine bound. The test puts the error below $0.08°$ per direction and $0.16°$ per turn at the specified records, with exact pilot and gain calibration. An electric threshold of $10^{-3}$ separates earlier zeros from the detected maxima of at least $1/27$.

## Why the launch matters

At fixed low field a neutral upper at 1042 blocks that exit. All three records become the high records. An upper at 936 instead changes another opening and leaves these three records unchanged. On fresh quiet copies, direct full exchanges through each possible exit with the measured charge normalization reproduce that exit's readings on **both** source preparations. The launch choice accounts for the whole change on this instrument.

The measured metric compares energy transfer through a receiver's local cuts. As with the [surface direction test](../../../../../../row_29/surface_direction/README.md), identifying it with a physical sky requires a separate correspondence. These results isolate a source-dependent emission direction. A gravitational bending inference needs transport of a matched input direction on the reconstructed geometry.

From RER, omit the Collider switch for the pinned fixture.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.transfer.gain.bearing
d=$(printf %s "$m" | tr . /)
export PYTHONPATH="$PWD:$PWD/../large-defect-collider"
python3 -B -W error -m "$m.read" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Bearing.lean")
~~~

