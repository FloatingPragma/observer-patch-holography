# Do three bearings change when the disk gains energy?

**A, B and C each see a 60° corner.** This stays true for a positive-work pulse, even in a control where its magnetic signal overlaps the pilot. If those corners measured a convex triangle of light rays in an equatorial patch of a positive-mass spherical vacuum exterior, their sum would be **less** than 180°. No absolute area or gravitational strength is needed for the sign test.

[Signed replay](angles.py) · [Readings](readings.json) · [Integer and curvature checks](test_angles.py) · [Mobile matter experiment](../NOTE.md)

## Use the very same source

Take the [disk experiment](../../../../../row_26/vacuum_release/retarded/cold/region/disk/read.py) on the regular triangular chart of period 384. Use axial coordinates with $d^2=x^2+xy+y^2$. At the midpoint prepare the c5 blank with probability $1-p$, or an electric shift of either sign with probability $p/2$ each. In units of $\sqrt{18}$ the shift is $Cw$, with oriented face incidence $C$ and
$$
 w=(1-d^2/s^2)_+^{m-1/2}.
$$
There is no magnetic shift at that instant. Forget the choice before comparing the ensemble. The independent excess conserved work per unit probability is $w^\top C^\top Cw/6$. The tests check all four values against the [regional records](../../../../../row_26/vacuum_release/retarded/cold/region/disk/readings.json). These are the disk streams. The [interval experiment](../../../../../row_26/vacuum_release/retarded/cold/source/diamond/line/NOTE.md) uses a different finite stream and obtains its exact entropy relation in the scaling limit.

Keep the source at $(0,0)$. Put A, B and C at $(96,0),(120,0),(96,24)$. Each emits an electric pilot on separate copies at the midpoint. Use the stream $v=(1-d_{\rm sender}^2/64)_+^4$ centred on the sender. Repeat with reversed pilot sign. Each receiver compares magnetic means on its own face and six neighbours from launch through local c3 comparison 73. Use c2 throughout, without material exchanges or changing the chart. The latest backward dependency cone meets no periodic copy of any pulse. The pilot sign is the tag. Observers need no report of the source sign.

Write $H=C^\top C$, and $z_n$ for the flux mean in the same units. With source sign $a\in\{-1,0,1\}$ and pilot coefficient $b$,
$$
 z_0=0,\quad z_1=-H(aw+bv)/3,\qquad
 z_{n+1}=(2I-H/9)z_n-z_{n-1}.
$$
By linearity, $(z_n(a,b)-z_n(a,-b))/(2b)=z_n(0,1)$ for each arm separately. Thus the tagged trace and every function of that trace are independent of $p$. This is exact at any nonzero pilot amplitude. One can take the weak pilot limit to avoid attributing probe energy to the disk. The calculation makes no claim that untagged powers or quantum fluctuations stay fixed.

## Bearings and times on the same record

Let $z$ now denote that tagged trace at a receiver. For $n=48,\ldots,72$ take
$$
 T=\frac{\sum n z_n^2}{\sum z_n^2},\qquad
 V=\sum_n \frac{z_{n+1}-z_{n-1}}{2}\,
     \frac{\sum_j e_j z_n(x+e_j)}{3},
$$
where $e_j$ are the six unit step directions in the receiver's chart. For a locally planar profile $F(t-e\cdot x/c)$ the derivative times the gradient points back toward the sender, along $-e$. At each receiver compare the smaller angle between the two $V$ vectors. A common rotation or reflection of that station's compass cancels. Each record key gives the receiver first. Timing uses a paired count from launch. Only the angle comparison is independent of a shared timing origin once the packets are identified.

Every leg gives $T=59.828982$ comparisons and $|V|=0.00438236$. This is a finite-window centroid. It differs from both the earliest adjacency mark and the blank long-wave duration $24\sqrt6$. Delaying emission by one comparison gives 60.441902 in the unchanged window. Moving A by $\pm(1,-2)$ turns the B reading by $\pm4.1268^\circ$. Both channels resolve the controls.

**Exact sign.** Reflection about AB kills the perpendicular component. An independent [integer test](test_angles.py) scales the A-to-B flux at count $n\ge1$ by $3\cdot64^4\,9^{n-1}$. The resulting integers satisfy $I_{n+1}=12I_n+\mathrm{Adj}(I_n)-81I_{n-1}$, where $\mathrm{Adj}$ sums the six neighbours. The test gives $V_x<-0.004$ and $59.828<T<59.829$ by integer comparisons. Translations and the six rotations fix every other orientation. Hence the three measured corners are exactly $\pi/3$ in this chart, independent of source amplitude and shape.

**Overlap control.** In the exterior placement even the source's adjacency cone has yet to arrive. Move the three stations together to $(-12,0),(12,0),(-12,24)$ so that AB crosses the centre. Propagate each combined input through the recurrence, with both source and pilot signs. The last two columns use calibration copies of the positive source arm without the pilot. They give the maximum absolute flux and the maximum absolute product of source and pilot fluxes at one receiving face at the same count in the timing window.

| $s$ | $m$ | Work | Source peak | Overlap |
|---:|---:|---:|---:|---:|
| 9 | 3 | 1.120690 | 0.05804 | 0.00245 |
| 9 | 4 | 1.043893 | 0.06204 | 0.00213 |
| 15 | 3 | 1.128927 | 0.04502 | 0.00270 |
| 15 | 4 | 1.052923 | 0.04809 | 0.00266 |

The signed trace differs from the blank by less than $7\times10^{-16}$ in the replay. The overlap rules out causal separation as the reason for the general cancellation. Only the exterior placement is a candidate for the following geometry test.

## A necessary test of the common exterior

Suppose the observers are static on an open part of the [ordinary spherical exterior](../../../../../experiments/static_exterior/README.md) with mass length $\mu>0$, negligible cosmological term and $f=1-2\mu/r>0$. Suppose the observed paths lie in **one plane through the centre**, are reversible, and trace a simple nondegenerate geodesic triangle in a convex vacuum region of that plane. This excludes winding rays, multiple images, boundary refraction and a path through matter. Only the plane extends to the centre. The triangle and its interior must stay outside the source. Assume the calibrated bearings equal the local ray angles. On an equatorial slice the optical spatial metric is, up to a constant reference clock normalization,
$$
 d\sigma^2+u^2d\phi^2,\qquad d\sigma=dr/f,\qquad u=r/\sqrt f.
$$
The static local spatial metric differs by a positive scalar, so its angles agree. Differentiating in $\sigma$ gives
$$
 u'=(1-3\mu/r)/\sqrt f,\qquad
 K=-u''/u=-\frac{\mu}{r^3}(2-3\mu/r)<0.
$$
Gauss–Bonnet gives $\alpha+\beta+\gamma-\pi=\int_\triangle K\,dA<0$. The sign needs no area conversion, radial offset, synchronised clocks or assumption about the source's interior moment. For a small equilateral triangle of optical side $\ell$ in the weak field the leading deficit is $\sqrt3\,\mu\ell^2/(2r^3)$ radians. To distinguish a specified deficit experimentally, the summed errors of bearing calibration, station motion, geometry and sampling must be smaller than the deficit. The exact arithmetic covers the stated chart detector. It supplies no such physical error budget.

**Geometric controls.** On supplied metrics take A at $(r,\phi)=(8,0)$, B and C at $(10,\pm\varphi)$, with BC turning at $d=9.98$. For impact $p=u(d)$ integrate $p/(r^2\sqrt{1-p^2/u^2})$ from $d$ to 10 to obtain $\varphi$. Solve for the impact $q$ of the monotone ray from 8 to 10 with the same angular sweep. The local angles are $\alpha=2\arcsin(q/u(8))$ and $\beta=\gamma=\arcsin(p/u(10))-\arcsin(q/u(10))$. For $\mu=0,0.1,1$ the deficits are zero to $10^{-13}$, 0.000323969 and 0.004534111 radians. A separate integral of $-K$ over each curved triangle checks the angle calculation. These controls validate the geometric discriminator. They are independent of the simulated disk.

## Can moving the receivers or changing the clock restore the whole cone?

There is a separate continuum test when every local pilot direction is identified with the physical cone on an open equatorial patch. For graph momentum $k$ the free phase is $2\arcsin(\sqrt{\lambda}/6)$ with $\lambda=4\sum_{j=1}^3\sin^2(k\cdot e_j/2)$ for the three unoriented axes. Since $\lambda=3|k|^2/2+O(|k|^4)$, long waves give the cone of $-c^2dt^2+dx^2+dy^2$, $c=1/\sqrt6$. This follows by scaling $k$ down and the paired duration up by the same factor on bounded rescaled frequency bands. The exact signed subtraction survives this limit. This cone describes wave propagation, independently of the faster adjacency front.

A smooth identification of the full cone would make the equatorial spacetime metric conformally flat. In flat coordinates with $ct$ as the time label, evaluating the proposed metric on $(1,\cos\theta,\sin\theta)$ for every $\theta$ forces the time-space terms to vanish and the spatial block to be a scalar identity opposite the time coefficient. A positive factor is all that remains.

Divide the equatorial spacetime metric by its lapse squared and absorb the constant time normalization. This representative is $-dt^2+d\sigma^2+u^2d\phi^2$. In three dimensions put $P_{ab}=\mathrm{Ric}_{ab}-\mathcal R g_{ab}/4$ and $C_{abc}=\nabla_c P_{ab}-\nabla_b P_{ac}$. The Cotton tensor $C$ vanishes on any metric $e^{2\psi}\eta$ with $\eta$ flat. Indeed $P_{ab}=-\psi_{ab}+\psi_a\psi_b-\eta_{ab}|\partial\psi|_\eta^2/2$, and substituting $\Gamma^d_{ab}=\delta^d_a\psi_b+\delta^d_b\psi_a-\eta_{ab}\psi^d$ cancels the antisymmetrized derivative. For the time product above $\mathcal R=2K$, $P_{tt}=K/2$ and hence
$$
 C_{tt\sigma}=\tfrac12\,\partial_\sigma K
             =3\mu f^2/r^4\ne0 .
$$
No smooth relabeling of the regular chart or change of clock alone can give that entire equatorial cone. This requires the continuum of directions on an open patch. Three receivers alone do not measure a Cotton tensor.

## Scope

The [proper and optical area comparison](../../../../../row_26/operational_coarea/rotating_rim/return_area/lapse/NOTE.md) needs both measurements on a common geometry. These tests reject one proposed identification of the light records with that geometry. The radial pulse has positive work in the regular chart and evolves after the midpoint. Its energy and entropy readings alone do not imply a three-dimensional mass, a stationary source, an empty spherical exterior or a calibration of the chart as a radial plane. An angular screen at one radius, a different light channel, a nonempty exterior or a different reconstruction need separate comparisons. The tests do not decide the physical release or clock law.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.direct.triangle
python3 -B -W error -m "$m.angles" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/direct/triangle
~~~
