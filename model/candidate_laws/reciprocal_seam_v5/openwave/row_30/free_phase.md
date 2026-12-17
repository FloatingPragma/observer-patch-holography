# OW-30 · Three unnamed phase settings and a fourth prediction

**2a · Can the moving and reference waves be compared without setting their
relative angle?** Yes, on the [two World receivers](cross_pitch.md). Neither
the angle, its spacing between settings nor the common arm ratio enters the
decoder. The source must repeat each setting across both seat preparations and
fresh stops. A drift between stops can exactly impersonate the desired signal.

[Experiment](free_phase.py) · [Controls and bounds](test_free_phase.py) ·
[Earlier one-pitch measurements](wave.json)

## Use one otherwise unreachable cell

Keep the [same admitted origins and clocks](README.md#which-records-set-the-ruler)
of v5 shot 0. On prepared copies 1597150790 and 1597150796 ask the same
charge question at 1, 4 and 7 writes. Use the same inverse first layer,
gauge and staggered carrier as [before](cross_pitch.md). For cells 1 through
5 the moving and reference profiles are $e^{ik(j-3)}$ and $1$. In cell 0
only give them amplitudes $-\sqrt s$ and $+\sqrt s$ respectively, where
$s=1+2\cos k+2\cos(2k)$. Their overlap vanishes exactly. This real
amplitude adjustment uses the supplied spatial profile. It ensures the
normalization of their sum with relative coefficient $r e^{i\theta}$ is
independent of $\theta$ for fixed $r$. From the first A, cell 0 lies three
intercell B contacts away. Only two occur before the final stop.

## Infer the common drift

Let $x$ be the mean of the two count-1 rates, $u$ the mean at $3n+1$,
$v$ half the even rate minus half the odd rate. Use the same short
two-component description as in [the calibrated comparison](cross_pitch.md).
Write $R+iI$ for the even diagonal return product with common phases removed.
The odd product is its conjugate. For relative centre phase $D$ per return,

$$
x=a+b\cos\theta,\quad u=c+b R\cos(\theta-nD),\quad
v=b I\sin(\theta-nD).
$$

Here $a,b,c$ are setting-independent. The identities survive averaging over
unobserved angles within each setting. Mixtures of whole menus with different
ratios also work if their mixture weights are common across the menu.
Subtract setting one from settings two and three, forming two-vectors.
Then

$$
\Delta x = \frac{\cos(nD)}R \Delta u-\frac{\sin(nD)}I \Delta v.
$$

A nonzero measured determinant of the columns rules out zero visibility
or $I=0$. On the short band $R>0$ and
$|I|\le\sin(n(\omega_k+\omega_0))$ by multiplying the two diagonals.
Thus a **positive first coefficient and zero second** force zero drift
modulo one turn at $n=1$. No angle calibration is used. At $n=2$ the
smaller angular error tightens the same inference.

For rate errors $e$ a determinant of columns $a,b$ moves by at most
$2e(\|a\|_1+\|b\|_1)+8e^2$. With $e=10^{-9}$, all 16 comparisons
give positive first coefficient and absolute second below $3.5\times10^{-6}$.
Using the earlier frequency errors bounds $|D|$ modulo a turn below
$3.6\times10^{-7}$ radians. The individual short branches retain the
.026% small-gradient agreement and the greater than .48% large-gradient miss.

## Fourth setting held out

Zero drift predicts $u$ affine in $x$. Use the first two settings and the
fourth initial rate to predict the fourth later mean. With source ratio
.71 and angles .4, 2.3, 4.7, 1.56 radians withheld from the decoder, all
32 predictions agree within $10^{-12}$. Removing the cell-0 adjustment
breaks each by over $4\times10^{-7}$. A dark initial setting also works.
Changing the preparation angle by $-nD$ only on later copies perfectly
mimics a centre shift $D$ at fixed launch readings. The test includes that
control. Consistency of the preparation, the spatial phase pattern, the
original single-pitch frame calibration and the isolated route remain
supplied. No absolute frequency or new 3D length calibration follows.

Run `python -m pytest model/candidate_laws/reciprocal_seam_v5/openwave/row_30/test_free_phase.py`.
