# Can perfect optical timing fix the area at equal volume?

**A finite network of clocks and light paths can miss a change
in this area even when one proper volume is known exactly.**
The following example also preserves the electrical readings
of an ideal exterior Maxwell instrument. It tests the implication
from those particular measurements to the area. A physical
identification of Thread's instruments with such probes would
itself require evidence.

## 2a · Two descriptions with the same specified readings

Let one observer stay at the origin and all other instruments
stay outside $2R$. Give the centre a clock and pointlike
detectors. Begin with the flat line element

$$
 g=-dt^2+dr^2+r^2 d\omega^2 .
$$

For $s=r/R$, put $h(s)=5s^2-21s^4+18s^6$. Let a smooth cutoff
$\chi$ equal one through $s=1$ and zero at and beyond $s=2$,
with $0\le\chi\le1$. Use

$$
 \widetilde g=\Omega^2 g,\qquad
 \Omega^3=1+\epsilon h(s)\chi(s),\qquad |\epsilon|\le 1/5000 .
$$

On the support, $|h|\le 5\cdot4+21\cdot16+18\cdot64<5000$.
The rescaling is regular, time independent and positive.
The centre and exterior clocks see $\Omega=1$ and $d\Omega=0$.
The central observer stays freely falling. The local frames
can be matched there and at the exterior instruments.

* Both metrics give the same causal order. For the same null
  velocities the connection change along a null ray adds
  $2k(\log\Omega) k$ to its acceleration. It changes the
  parameter alone. All light trajectories and their clock
  times between these stations agree. This includes beams
  crossing the interior obliquely. Emission and reception
  angles, frequency ratios and the endpoint area of a bundle
  on the same exterior target agree. The affine parameter
  normalized at the centre changes by
  $d\widetilde\lambda=\Omega^2d\lambda$ along the ray.
* Take a classical Maxwell two-form $F$ with $dF=0$,
  $d(\star F)=J$, using the same prescribed current three-form
  and compatible initial and boundary data. In four dimensions
  the volume factor $\Omega^4$ in $\star$ cancels the two
  inverse metric factors $\Omega^{-2}$ on two-forms.
  The same $F$ solves both equations, including the case
  of a source-free interior. The specified point readings of
  $F$ in matched frames agree. This statement uses a vacuum
  constitutive relation. A medium tied to proper lengths,
  a moving massive source or underived identifications of
  other detector outputs with $F$ fall outside the argument.

## 2b · The transverse survey that separates them

Each constant-time slice has zero extrinsic curvature. Its
central spatial geodesics are radial. Since $\Omega$ depends
only on $r$, the coordinate sphere $R$ bounds a geodesic ball
in each rest slice. Its proper radius in the second description
is $\int_0^R\Omega\,dr$. Its proper volume is exactly the flat
value because

$$
 \int_0^1 s^2h(s)\,ds=5/5-21/7+18/9=0,\qquad
 \widetilde V(R)=4\pi\int_0^R \Omega^3 r^2dr=4\pi R^3/3.
$$

But $h(1)=2$, so the sphere's area is

$$
 \widetilde A(R)=4\pi R^2(1+2\epsilon)^{2/3}.
$$

The proper circumference of its equator is
$2\pi R(1+2\epsilon)^{1/3}$. A stationary clock at that rim
compared with the centre would also read a rate ratio
$(1+2\epsilon)^{1/3}$. Either is an independent prediction
once that location is identified. Neither instrument belongs
to the unchanged station data. A free relative acceleration
measurement near the centre would also distinguish the two.
In Cartesian coordinates $\log\Omega =
5\epsilon |x|^2/(3R^2)+O(|x|^4)$, so a probe released from
rest has leading coordinate acceleration
$-10\epsilon x/(3R^2)$ on the central clock.

The intrinsic scalar curvature at the centre of the rescaled
slice is $-4\Delta\log\Omega=-40\epsilon/R^2$. Indeed in
Cartesian coordinates the spatial connection is
$\Gamma^k_{ij}=\delta^k_i f_j+\delta^k_j f_i-\delta_{ij}f_k$
for $f=\log\Omega$. At the centre $f=0$ and $df=0$, hence
the trace of the Ricci tensor is $-4\Delta f$. The Gauss
equation then gives $\widetilde G_{uu}=-20\epsilon/R^2$.
For this profile even the exact first derivative of area at
the chosen volume satisfies

$$
 \left.\frac{d\widetilde A}{d\epsilon}\right|_0
 =\frac{16\pi R^2}{3}
 =-\frac{4\pi R^4}{15}\frac{d\widetilde G_{uu}}{d\epsilon}.
$$

This equality at $R$ uses the chosen profile. The
[spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
in “A short rim means curvature” gives the leading small-ball
term for a fixed smooth geometry. The [Lean premises](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean)
keep that expansion and its errors explicit. [Arithmetic](Commute.lean)
checks the moment and coefficients here.

This example does not impose Einstein's equation with the same
fixed stress, or a rule identifying a count with proper volume
on every subregion. Either extra condition could distinguish
the descriptions. The example supplies no embedding of the
[contact tables](README.md) as light arrivals. It shows why
correcting their timing alone would leave an ambiguity for the
[conditional electrical source](../compass/LATE.md) if the
interior is unsampled. To close the area premise one needs
an independent survey sensitive to this change or an implication
from a measured quantity that excludes it.
