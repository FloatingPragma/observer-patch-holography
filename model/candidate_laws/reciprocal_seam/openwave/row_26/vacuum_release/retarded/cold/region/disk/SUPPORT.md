# Every electric stream on 61 central faces

**The two-disk measurement bounds the energy of every real stream on the tested support.** In units of energy determined by the free mode clock it gives a fraction between 0.965904 and 1.010885 on cuts 8 and 16 on both periodic charts. Cuts 6 and 12 miss the 5% test. The alternative local work differs by up to about 21% on these comparisons.

[Design and follow-up](DESIGN.md) · [Thermal response](NOTE.md) · [Calibration](calibrate.py) · [65 comparisons per period](calibration.json) · [Bounds](support.py) · [Near cuts](support.json) · [Wide cuts](wider.json) · [Independent tests](test_support.py)

## What counts as energy?

The [disk comparison](NOTE.md) uses the step's conserved quadratic work. In a Fourier mode of the triangular Laplacian with eigenvalue $\lambda$, the two successive flux reports follow a rotation of angle $\theta=2\arcsin(\sqrt\lambda/6)$. Two quadratures determine the direction of rotation. The measured recurrence has trace $2-\lambda/9=2\cos\theta$. The chosen clock branch takes the continuous positive frequency from zero, with no extra full turns between comparisons. The work coefficients on occupation number in action units are then
$$
 H_{\rm quadratic}:\quad\sin\theta=\tfrac13\sqrt{\lambda(1-\lambda/36)},\qquad
 H_{\rm phase}:\quad\theta .
$$
Both have the same vacuum and both are conserved. One is the step's local quadratic form. The other generates the observed phase advance with this branch convention. For a pure electric stream $f$ in the units of the disk experiment, the latter gives
$$
 W_\theta(f)=\frac16\sum_k\lambda_k|\widehat f_k|^2\frac{\theta_k}{\sin\theta_k}
$$
with a unitary Fourier transform. The squared stream differences give the former without the last factor. This finite phase generator is spatially nonlocal. Inside the tested support the observers can infer its work from the prepared stream and independent blank mode calibration. Identifying a local stress tensor for it requires more than measuring this total.

The single-face control in the disk experiment prompted the second calibration. The factor is 1.15589 for that control. It follows entirely from the mode clock and the preparation. No fitted coefficient enters. For the 65 radial comparisons on period 384, dividing the entropy estimate by this work gives 0.98925 to 1.00331. On period 192 it gives 0.99902 to 1.03292. A separate trial weights each phase energy by its squared group velocity divided by $c^2$. It misses the three-time reading by up to 25% on the shorter period. The work calibration does not explain all finite effects.

## A bound over a space of preparations

Allow **every** $f$ supported on the 61 faces within four pitches. The magnetic displacement at the midpoint is zero. The stream can have either sign anywhere. This includes asymmetric patterns and displacements away from the centre. The measured response is quadratic in $f$ because the blank modular generator is quadratic and the source is a signed mixture. Use the same area-equivalent radii for all preparations and write
$$
 f^\top M f = \frac{c}{\pi}\frac{b S'_b(f)-a S'_a(f)}{b^2-a^2}.
$$
Both work readings are positive definite on this support. The only zero of either form on the torus is a constant, and a supported constant vanishes. For a proposed lower and upper bound $l,u$ on the ratio to a work form $W$, test $M-lW>0$ and $uW-M>0$. This tests every amplitude at once. It also bounds the mean response of mixtures independent of the blank.

The two covariances, both cut operators and both work forms commute with the rotations by 60 degrees and the reflections. Split by angular label $j=0,1,2,3$ using the cosine projector, then by reflection parity. The integer orbit bases are exactly orthogonal. Both parities matter at 0 and 3. For labels 1 and 2 let $U$ be the one-sector rotation. The map $(U-U^{-1})/\sqrt3$ exchanges parities isometrically, since $U+U^{-1}$ is respectively $1$ or $-1$. It preserves every form, so one parity suffices. The six retained block sizes are $9,2,10,10,4,6$, counting the two tens twice. Only the constant angular sector requires conditioning on the central flux.

The [replay](support.py) forms the two response matrices at 120 or 165 decimal digits with Arb ball arithmetic. Approximate eigensolutions propose rational bounds and sample extremal vectors. The bound check uses positive interval pivots of the two symmetric matrix differences after clearing denominators. The saved vectors witness how close particular preparations come to the ends. A positive result here depends on the stated exact covariance calibration, operator algebra and clock. It is a computer-assisted inequality separate from the Lean algebra in [Disk.lean](Disk.lean).

| Period | Nominal cuts | Fraction of phase energy | Fraction of local work |
| --- | --- | --- | --- |
| 192 | 6, 12 | 0.942549–1.010493 | 1.021392–1.207685 |
| 384 | 6, 12 | 0.942467–1.009110 | 1.016854–1.206564 |
| 192 | 8, 16 | 0.967071–1.010885 | 1.027648–1.204781 |
| 384 | 8, 16 | 0.965904–0.999612 | 1.015819–1.201377 |

The wider pair was tested after the first pair missed the target. The 5% tolerance is a diagnostic of the energy meter. It is no OpenWave threshold. The finite comparison supplies no extrapolation to static mass or universal release. [Replay commands](NOTE.md#replay)
