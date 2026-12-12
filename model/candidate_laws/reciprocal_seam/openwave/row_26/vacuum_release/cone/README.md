# Released motion toward a pentagonal face

On a fully enrolled sphere, **both charged probes accelerate toward the same pentagon at every tested hexagon**, six on Level 3 and 32 on Level 4. This uses a symmetric release with no alignment choice for the tag. On the Level 4 bisector the signed shift of a weak lower at face 9 is \(6.206\times10^{-9}\) face spacings in \(1/32\) of an exchange exposure. The uncharged vacancy is mobile and has zero initial response.

The [mesh limit](../mesh_limit/README.md) gives an inward inverse-square term for the same interference measurement on a sequence of fully enrolled spheres. The angular deficit sets its size without a fit. It is a result for a geometric defect of the optical screen. The pentagon is fixed by the wiring. This gives no rule by which a change of independently measured ordinary mass produces such a defect. **OW-26 stays open** on the link to mass, shared response of bodies and strength in physical units.

[Preparation and field account](../README.md) · [Measurements](measurements.json) · [Whole-sphere and angular replay](measure.py) · [Direct count predictions](histogram.py) · [Regulated cones](lattice.py) · [Finite identities](Cone.lean) · [Independent checks](test_cone.py)

## The observation

Use the complete, fully enrolled Level 3 and Level 4 charts with seed 2026120113 of [release 20261203-electric-seams-v1](../../../../RUNS.md). The run manifest SHA-256 is **dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a**. The replay checks the sphere hashes. These are commissioned predictions on the archived wiring. The archive contains no releases of this probe.

Take pentagonal face 0 as the pole. The first adjacent pair of coarse pentagons is 15, 29 at Level 3 and 45, 89 at Level 4. Let \(K=2^{\rm level}\) and \(d=\sqrt3/2\). In the sector they span, the centre of a regular face has coordinates
\[
  x=(D_{\rm left}-D_{\rm right})/2,\qquad y=dD_0,
\]
where each \(D\) counts face contacts along a shortest path to the indicated pole. In particular the range along the bisector is \(R=dD_0\). Off the bisector use \(R=\sqrt{x^2+y^2}\). Use the mean of the three surrounding face positions for an owner. The central sector has measured opening \(60^\circ\). Five such sectors close around the pole. These comparisons calibrate a local, developed screen in face spacings. They do not by themselves survey a proper spatial volume.

The first pilot of the [four-position packet](../README.md) showed both signs near the intact pole. The six-site test is a follow-up chosen to average over every corner of one regular hexagon. It includes every centre in the open sector with \(R<K/2\), keeping the other pentagons outside the immediate neighbourhood. It is exploratory.

* At one of the six owners place a weak lower \(q=-3\), a colour \(q=1\) or a vacancy \(q=0\) against an upper single background. Use the same distant compensators, minimum electric Gauss dressing, c5 radiative preparation and material generator as in the [four-site release](../README.md). The six alternatives have equal, real amplitudes \(1/\sqrt6\). The charge is measured in thirds. The electric transfers follow each swap.
* The first packet owner compares the other five preparations and terminal receivers using the separately calibrated unit-gap exchange hand. During the commissioned material exposure all available outgoing exchanges act on the probe. The separate c2 field advance is parked. No final record is selected by photon occupation. The hand sets exchange exposure, with the conversion to c6 physical time still open.
* Each owner reports the tag if received. The centres of the terminal histograms determine both components of its displacement across independent replicas. The initial radial component is measured along the direction toward the pole. An independent linear phase kick calibrates radial recoil through the second derivative of the exchange work.

## First response from the shared electric records

Put \(b_j=(\cos(j\pi/3),\sin(j\pi/3))\) and \(v_j=(b_j+b_{j+1})/3\). Indices wrap modulo six. The reported packet is ordered counterclockwise with positions \(x+v_j\). The hop into site \(j\) crosses the dual bond from \(x\) to \(x+b_j\). Its signed field difference, up to a common sign, is \(\delta_x-\delta_{x+b_j}\). The two-hop difference through \(j\) is
\[
 P_j=2\delta_x-\delta_{x+b_j}-\delta_{x+b_{j+1}}.
\]
For \(M=A^{-1/2}C^\top C A^{-1/2}\), define the variance cost of any such difference \(P\) by
\[
 K(P)=P^\top A^{-1/2}M^{-3/2}(1-M/36)^{-1/2}A^{-1/2}P,
\]
with the constant mode omitted. The [single crossing normalization](../../../row_02/dressed_charge/ECHO.md) gives the path overlap \(F(P)=\exp[-\alpha K(P)]\), where \(\alpha=q^2/(4\kappa)\) and \(\kappa=18\). This follows by summing the signed electric kicks before taking the norm. The vacuum response thus enters even with the field unread.

The initial current vanishes. In the double commutator for the position, each return cancels against the others from the same site by harmonicity of local position. The only two-hop paths between distinct occupied sites go around a hexagon corner. Both directions together give the coefficient \(-(v_{j-1}+v_{j+1}-2v_j)/12=v_j/12\). With \(n=x/R\) and \(n_\perp\) rotated by \(90^\circ\),
\[
 \ddot X=\frac1{12}\sum_j v_j F(P_j),\qquad
 B=\frac1{18}\sum_j (b_j\cdot n_\perp)^2 F(\delta_x-\delta_{x+b_j}).
\]
Here \(B\) is the radial inverse recoil inertia. A vacancy has \(B=1/6\) and \(\ddot X=0\). A sharp site alone has no such two-path term. The six coherent alternatives, their relative phases and the prepared radiative vacuum matter.

### Direct finite comparison

The [independent path calculation](histogram.py) retains 2,292 final owner and electric history pairs through seven hops at each Level 4 bisector launch. It sums all arriving histories with common endpoint using their exact c5 interference, before forming a position average. The same unitary remainder bound as in the [four-site calculation](../README.md#direct-count-prediction-at-nonzero-exposure) gives a truncation error at most \(4.81\times 10^{-14}\) in each reported shift. This excludes floating and sampling error. These are expected readings. Single-trial motion at this scale is unresolved.

| Face | Owner order | \(R\) | Lower shift | Colour shift |
|---:|---|---:|---:|---:|
| 4 | 14, 15, 12, 1, 3, 2 | \(\sqrt3\) | \(2.71506\,10^{-8}\) | \(3.20009\,10^{-9}\) |
| 9 | 57, 62, 50, 5, 13, 10 | \(2\sqrt3\) | \(6.20590\,10^{-9}\) | \(7.31868\,10^{-10}\) |
| 43 | 53, 55, 54, 60, 63, 61 | \(3\sqrt3\) | \(2.28377\,10^{-9}\) | \(2.69365\,10^{-10}\) |
| 21 | 228, 248, 200, 20, 52, 40 | \(4\sqrt3\) | \(8.39637\,10^{-10}\) | \(9.90342\,10^{-11}\) |

All shifts are positive toward the pole. The direct predictions \(2\Delta X/t^2\) agree with the initial inward acceleration within 0.02% for both charged tags at all four centres. The vacancy shifts have magnitude below the truncation bound.

**Ruler control.** The initial raw comparison projected every final owner's three incident faces by \(dD_0\). At face 4 a first hop can leave the \(60^\circ\) sector. Graph depth then ceases to be the straight projection. This reader gives a large **outward** vacancy shift of \(2.34934\times10^{-5}\). Its weak lower gives \(2.34663\times10^{-5}\) outward. The difference points inward even there.

The corrected comparison develops the two neighbouring sectors by their measured \(60^\circ\) turns, **before** observing any tag. In each adjacent sector the projected face height divided by \(d\) is \((D_0+D_{\rm outer}-D_{\rm shared})/2\), by rotation of that sector's triangular coordinates. The survey assigns zero projected distance to readings outside the forward three sectors. Every such reading still counts. It checks that the three neighbours average to the launch coordinate at every occupied owner. The two rulers agree to \(10^{-12}\) on the charged shifts at the other three launches. Both results are kept. The direct histograms use bins of \(d/3\) toward the pole.

## Finite boundaries and the isolated cone

The sector calculation retains the c2 areas \(5/6\) at the centre of a five-sector fan and 1 at ordinary faces. Set the exterior face values to zero on ring \(L\) of an otherwise regular fan. The six-sector control has no deficit. The angular characters give separate finite Hermitian stiffness matrices. A shared boundary vertex between sectors carries the relative phase \(e^{2\pi i m/N}\) for character \(m\) of \(N\) sectors. The tip appears only for \(m=0\). Its normalized coupling to the nearest ring is \(\sqrt{N}/\sqrt{N/6}=\sqrt6\). The [test](test_cone.py) checks the full spectrum and all twelve path costs for a small fan against a direct construction from cyclic rings. These remote walls are regulators and do not belong to the whole sphere.

The table gives \(10^6 R^2(-n\cdot\ddot X)\) for the lower. The wall is in graph rings. The bisector ranges increase by \(\sqrt3\) per column.

| Chart | \(\sqrt3\) | \(2\sqrt3\) | \(3\sqrt3\) | \(4\sqrt3\) |
|---|---:|---:|---:|---:|
| Level 4 whole | 166.835 | 152.536 | 126.299 | 82.550 |
| Five sectors, wall 20 | 151.841 | 121.138 | 91.833 | 71.304 |
| Five sectors, wall 32 | 161.366 | 143.353 | 124.177 | 105.316 |
| Five sectors, wall 48 | 165.965 | 154.828 | 142.696 | 130.128 |
| Six sectors, wall 48 | −0.001 | −0.006 | −0.013 | −0.006 |

The intact sphere gives a significant radial change in the scaled signal. Moving the wall also matters. There is no single exact inverse-square coefficient on these finite charts. The next calculation is a prediction for a separate long-wave limit. It does not average or fit the entries in this table.

## Analytic long-wave prediction

Use a flat cone of total angle \(2\pi/p\) with the regular heat flow at its tip and \(1<p<2\). Five equal sectors give \(p=6/5\). Keep the finite flat lattice cost \(K_2=0.543868239\) of the two-hop path from the [flat calibration](../boundary.py). Add to it the **difference** of the cone and flat long-wave covariances on the stencil. This is the hypothesis that the smooth angular correction controls the leading large-distance response, with the local flat normalization fixed independently. The [mesh theorem](../mesh_limit/LIMIT.md) proves that transfer on closed, fully enrolled subdivisions for a bisector launch with $R\to\infty$ and $R/K\to0$. A finite-level rate of convergence is still open.

### The smooth correction

The low wave number symbol is \((3/2)^{-3/2}|k|^{-3}\). With the cell area \(d\), the flat kernel on differences is \(-g|x-x'|\), where \(g=d/[2\pi(3/2)^{3/2}]\). Use polar coordinates \(r,s\) and angular separation \(\delta\) in a common local chart. For \(|\delta|<2\pi/p-\pi\), the correction is
\[
 H(x,x')=-g\int_0^\infty W(u,\delta)
          \sqrt{r^2+s^2+2rs\cosh u}\,du,\qquad
 W(u,\delta)=-\frac{p}{2\pi}
 \sum_{\pm}\frac{\sin[p(\pi\pm\delta)]}{\cosh(pu)-\cos[p(\pi\pm\delta)]}.
\]

For the derivation, the angular modes \(e^{imp\delta}\) reduce the heat equation at parameter \(t\) to the radial Bessel equation. The solution regular at the tip has kernel
\[
 \frac{p}{4\pi t}e^{-(r^2+s^2)/(4t)}
 \sum_{m\in\mathbb Z}I_{p|m|}(rs/(2t))e^{imp\delta}.
\]
Use the real integral representation
\[
 I_\nu(z)=\frac1\pi\int_0^\pi e^{z\cos v}\cos(\nu v)\,dv
 -\frac{\sin(\pi\nu)}\pi\int_0^\infty e^{-z\cosh u-\nu u}\,du.
\]
The first term sums to the ordinary flat heat kernel for the stated angle interval by the periodic delta comb. The second sums to the displayed weights by a geometric series, initially with an Abel factor. Integrating the resulting heat kernels with \(t^{1/2}/\Gamma(3/2)\) gives the inverse power. Subtracting a common constant makes the large-\(t\) integral convergent. It drops out of the stencil because \(\int_0^\infty W(u,\delta)du=p-1\) in this interval, as follows by the substitution \(z=e^{-pu}\). The Jacobian and low-frequency speed give \(g\). The correction is smooth at equal nonzero points and homogeneous of degree one.

### The six directions select a radial derivative

Set \(e_j=\sqrt3\,v_j\), a unit vector. The first two signed spatial moments of \(P_j\) are \(-\sqrt3\,e_j\) and \(-e_j e_j^\top-I/2\). Expand the quadratic cost of \(H\) at \(x=x'\). The leading term \(3e_j^a e_j^b\partial_a\partial'_b H\) is even under \(e_j\to-e_j\) and of order \(R^{-1}\). It cancels from the acceleration, as does its square in the exponential. The next term is
\[
 \sqrt3\, e_j^a(e_j^b e_j^c+\delta_{bc}/2)
 \partial_a\partial'_b\partial'_c H.
\]
All higher terms contribute \(O(R^{-3})\) by homogeneity and smoothness. The second and fourth moments of the six unit vectors are \(3I\) and \(3/4\) times the sum of the three Kronecker pairings. Hence
\[
 -n\cdot\ddot X =
 \frac{\alpha e^{-\alpha K_2}}{12}
 n_a\left(\frac94\partial_a\Delta'
       +\frac32\partial_b\partial'_a\partial'_b\right)H
 +O(R^{-3}).
\]
The [Lean check](Cone.lean) proves the even cancellation, contraction of the third derivatives, and scalar projection and sign below.

For this contraction one can use a pair of complex rotation images of angles \(\theta=\pi\pm iu\) with weight \(W(u,0)\). Indeed the weight is harmonic in \(u,\delta\) and even in both. Its second angular derivative at zero can be moved by two integrations by parts to minus the second \(u\) derivative of the distance. The boundary terms vanish by evenness and decay. This is the second angular derivative of the symmetrized image distance. Odd angular derivatives vanish in both descriptions. Radial derivatives commute with these operations. This justifies the image calculation through the required order, without an image rule at arbitrary separation.

For a real rotation \(O_\theta\) differentiate \(-g|x-O_\theta x'|\) and then continue the expressions in the angle. At \(x=x'=Rn\), the two contracted derivatives in order are
\[
 \frac{g}{4R^2\sin(\theta/2)},\qquad
 -\frac{g\cos\theta}{4R^2\sin(\theta/2)} .
\]
For example \(\Delta'(-g|x-Ox'|)=-g/|x-Ox'|\), while the mixed trace is \(g\cos\theta/|x-Ox'|\). Substitute \(\sin(\theta/2)=\cosh(u/2)\) and \(\cos\theta=-\cosh u\) to obtain
\[
 \lim_{R\to\infty} R^2(-n\cdot\ddot X)
 =\frac{\alpha e^{-\alpha K_2}g}{192}
   \int_0^\infty \frac{-p\sin(p\pi)}{\pi[\cosh(pu)-\cos(p\pi)]}
                \frac{9+6\cosh u}{\cosh(u/2)}\,du .
\]
The integrand is positive for \(1<p<2\), zero for \(p=1\), and decays as \(O(e^{-(p-1/2)u})\). At \(6/5\) the integral is 3.71665906. The [independent check](test_cone.py) evaluates the full angular kernel on all pairs of points in the stencil at \(R=120\), before expanding in the distance. The resulting scaled responses agree within \(10^{-4}\) relative for both nonzero charges. This checks the continuum algebra. It gives no error bound for replacing the finite graph.

| Tag | Coefficient in pitch and exposure units | Flat mobility |
|---|---:|---:|
| Colour | \(2.00195\,10^{-5}\) | 0.166248 |
| Lower | \(1.69610\,10^{-4}\) | 0.162932 |
| Vacancy | 0 | 0.166667 |

A [neutral collection of separated single substitutions](../README.md#which-neutral-probes-share-this-reading) at common range has coefficient \(5.79848\,10^{-5}\) by inertial weighting. This follows from the forced three colours per lower and commutation of disjoint exchanges through the second derivative. Adding a mobile vacancy to a four-tag group changes it to \(4.64581\,10^{-5}\). There is no asserted binding mechanism.

The [independent optical energy comparison](../energy/README.md) measures a positive c5 excess around the same pentagon without the tag. When the number of sectors changes, this excess and the response change by different factors. The allowed probe family, the connection of ordinary mass to angular deficit and the conversion between exchange exposure and proper clock readings remain open.

## Replay from RER

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
D=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/cone
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.cone.measure --verify
python -B -m pytest -p no:cacheprovider -W error -q "$D"
(cd Lean && lake env lean -DwarningAsError=true "../$D/Cone.lean")
~~~

Omit the verification flag to print the numerical bank. The release algebra and continuum derivation are written above. The Lean file covers the indicated finite identities.
