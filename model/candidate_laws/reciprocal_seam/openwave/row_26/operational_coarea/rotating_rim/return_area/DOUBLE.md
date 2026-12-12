# When two closures meet at a corner

**The loss tends to two ordinary optical area units.** The three incident faces form an elementary triangle in the regular angular chart. Closing any two of its sides identifies all three face values. The remaining material contact is a bridge. Its circulation row vanishes because it sees the same face on both sides. The three corner weights add to three.

[Pulse replay](double.py) · [Signed arrivals](double.json) · [Checks](test_double.py) · [One join](SPEED.md) · [All seven offers](all_offers.py)

## Two constraints and the angular speed

Use the same period and wave calibration as in the [one-join calculation](SPEED.md#derive-the-long-wave-response). There are $N=L^2$ original faces. Orient the two locked bonds from a common vertex along unit vectors $u_1,u_2$ at 60°. Write $U$ for the matrix with these two rows. Let $P$ be the projection onto periodic bond gradients and $z_i=Pe_i$ for the unit bond coordinates $e_i$. On the open periodic graph each squared norm is $R=(N-1)/(3N)$ by the trace and symmetry argument.

The difference of the two drops is the drop across the third side. Thus $z_1-z_2$ is the projected coordinate of that side up to sign, and also has squared norm $R$. The Gram matrix is

$$
 G=R\begin{pmatrix}1&1/2\\1/2&1\end{pmatrix}=R U U^\top .
$$

For an imposed gradient $p$ the correction $v$ must satisfy $\langle z_i,v\rangle=-(Up)_i$. The solution $v_*=-\sum_i (G^{-1}Up)_i z_i$ is a periodic gradient. Any other solution differs from it by a vector orthogonal to both $z_i$. Hence the least extra energy is

$$
 \|v_*\|^2=(Up)^\top G^{-1}Up=|p|^2/R .
$$

The mixed term with the affine gradient again vanishes by periodicity. The denominator still counts all $N$ old weights. The Bloch expansion with both equalities imposed therefore gives

$$
 D_2=\frac{h^2}{N}\left(\frac{3N}{2}+\frac1R\right)I
     =\frac16\left(1+\frac{2}{N-1}\right)I,\qquad h=1/3 .
$$

Both squared speeds now rise equally. From $D_0=I/6$ the density ratio is $\sqrt{\det D_0/\det D_2}=(N-1)/(N+1)$. The loss per period is $2N/(N+1)$. Take the long-wave limit at fixed period first, then increase the period. The finite angular loss differs from twice the one-join value because mode density depends on the determinant.

## Read the pulses

On fresh copies each central port launches a unit loop. The centre and eight adjacent periods record the signed magnetic arrivals one c2 comparison later. For the merged weight-three port the elementary gain is $1/9$. The [record](double.json) therefore stores integer ninths. The replay uses these gains directly in the Fourier matrix and takes its lowest eigenvalue. Its spectrum is real by diagonal similarity to the normalized Hermitian stiffness. The [unchanged calibration](angular.json) uses the same Collider step, pitch, phase settings 0.08 and 0.04 across a period, three measured directions and held −45° direction.

| Side | Independent ports | Both diagonal entries | Off-diagonal entry | Loss |
|---:|---:|---:|---:|---:|
| 4 | 14 | 0.1888889 | 0.0000000 | 1.88235 |
| 8 | 62 | 0.1719577 | 0.0000000 | 1.96923 |
| 12 | 142 | 0.1689977 | 0.0000000 | 1.98621 |
| 16 | 254 | 0.1679739 | 0.0000000 | 1.99222 |

The shear is zero at displayed precision. The replay checks the held squared speed within $5\times10^{-9}$, each tensor entry within $4\times10^{-9}$ and the loss within $10^{-4}$. The independent checks reconstruct every transfer for each pair of closures from the six neighbours of each original face and compute the dipole Gram from the open Fourier modes. These are simulated means on regular periodic charts.

## The trace for one isolated corner

There is a stronger identity for the [return filter](LIMIT.md#plane-calculation) on the regular plane. With $d_1,d_2$ the two face dipoles from the shared vertex, put $B=[d_1,d_2]$. Let $g(s)$ be the single-bond return $d_1^\top(H+sI)^{-1}d_1$. The two dipoles and their difference are ordinary nearest-neighbour dipoles. Symmetry at **every** positive width gives

$$
 B^\top(H+sI)^{-1}B=g(s)
 \begin{pmatrix}1&1/2\\1/2&1\end{pmatrix}.
$$

The determinant is $3g(s)^2/4$. Its second logarithmic derivative is exactly twice that of $g$. Thus the loss of the double join equals twice the single loss at every width on the plane. This compares the trace of a finite-rank difference, with no subtraction of divergent absolute traces. The same identity holds on a regular periodic torus. The tests independently compress the whole Laplacian on sides 4 and 8 and compare the two trace losses at all three [filter settings](pulse.py).

On growing spheres use the [finite record sequence](LIMIT.md#finite-records-and-the-order-of-limits) for all three ordinary dipoles. The cross return is half the sum of the first two minus the third by polarization. All entries and their derivatives obey the same tail bounds. The limiting Gram is invertible since $g\to1/3$. Hence the filtered loss tends to two on that sequence as well. On a fixed sphere the width-first limit is zero. At a general enrolled corner the three dipole returns can differ, so the [seven-mask replay](all_offers.py) uses the actual determinant.

## What the seven masks imply

For zero, one or two refused central contacts the regular limiting losses are respectively 0, 1 or 2. The multiplicities are one, three and three. The all-refused case has no surviving central contact to serve the specified birth. On the seven retained masks a change of the mean **per-mask** optical loss thus follows the change of mean refusal count in this limit. Averaging before taking a determinant defines another instrument. The angular calculation alone does not identify a proper boundary at fixed volume or the amount of material stress.

From RER with the sibling Collider checkout run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area
d=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/rotating_rim/return_area
python -B -m "$m.angular" --verify
python -B -m "$m.double" --verify
python -B -m pytest -q -p no:cacheprovider "$d/test_double.py"
~~~
