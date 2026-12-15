# What the signed station ranges can detect

**2a · Observer comparison.** At C, the [focus pilot](spot_counts.md)
measures signed responses from ABCDF at cuts 1 and 6 by interference
at cut 11. Use the [named stations](pair_flat.json) and a common table
of squared ranges \(D_{ij}\) for every pair of launches at one source
setting. The port chart supplies a Euclidean reference. A physical test
would require an independent survey at each source setting.

## Which changes leave the comparison flat?

For real weights \(u,v\) summing to one separately, use independent
copies to form \(Q(u,v)=u^TDv\). Subtract the two measured offsets.
For symmetric D the corrected squared range is

\[
 C(u,v)=Q(u,v)-Q(u,u)/2-Q(v,v)/2
       =-\tfrac12(u-v)^TD(u-v).
\]

If \(D_{ij}=\|X_i-X_j\|^2\), the pure norm terms vanish since
\(\sum_i(u_i-v_i)=0\). Hence
\(C(u,v)=\|\sum_i (u_i-v_i)X_i\|^2\). This [Lean identity](PairFlat.lean)
(`range_eq`) requires no positivity or vanishing offsets. For a smooth
three-dimensional focus of rank three with \(X_i\) in Euclidean
three-space, \(\mu(x)=\sum_i w_i(x)X_i\) gives local coordinates
by the inverse function theorem. In these coordinates every corrected
squared distance is Euclidean. **Every such patch is intrinsically flat**,
even if the source changes all the weights and moves the stations within
three-space. At deficient rank this argument supplies no 3D chart.

A second identity needs symmetry alone. If \(w=a u+(1-a)v\), then

\[
 Q(w,w)-aQ(u,u)-(1-a)Q(v,v)=2a(1-a)C(u,v).
\]

Thus for \(a\ne0,1\), all three offsets can vanish only if the
endpoints have zero corrected separation (`mixture`, `three_zero`).
This is a [finite test of refocusing](rim_refocus.md).

## Six ranges determine the first curvature variation

At the pilot reference \(X_B=0\), \(X_D=X_C-X_A\) and
\(X_A\cdot X_C=-1/\sqrt5\). Set \(c=(1,-1,-1,1,0)^T\) on ABCDF,
\(h=\sum c_i\|X_i\|^2=2(1+1/\sqrt5)\), and measure

\[
 L=-c^TDc/2=D_{AB}+D_{AC}-D_{AD}-D_{BC}+D_{BD}+D_{CD}.
\]

Let the symmetric hollow table D and the normalized weights vary smoothly
with the source, keeping one D across the focus region at each setting.
At the reference the pilot reproduces \(1,x,|x|^2\), so its weight
vector has the form \(w(x)=w_0+M x+c|x|^2/h\).
In the positive local metric induced by the corrected squared ranges,
the intrinsic scalar curvature satisfies

\[
 \boxed{\dot R=24\dot L/h^2}.
\]

To see this, the metric is the product of the weight derivatives with
the form \(-D/2\) on zero-sum vectors. At the reference it is the identity.
Varying the weights alone contributes
\(\partial_i V_j+\partial_j V_i\), with \(V=\sum\dot w_i X_i\).
This is a change of coordinates. Varying the table contributes constant
and linear terms in x plus \(4x_i x_j\dot L/h^2\). The flat scalar
variation \(\sum_{ij}\partial_i\partial_j\dot g_{ij}
-\Delta\sum_i\dot g_{ii}\) kills the coordinate term and the affine
terms. The quadratic gives \((48-24)\dot L/h^2\). Errors bounded by
\(\epsilon\) per squared-range slope cost at most \(144\epsilon/h^2\)
on the inferred slope. Finite differencing needs its own bias bound.

**Two-sided control.** At the reference \(L=0\). Any Euclidean realization,
even in higher dimension, gives \(L=\|\sum c_iX_i\|^2\ge0\). If it
exists on both sides and L is differentiable, \(\dot L=0\)
(`two_sided`). A nonzero two-sided slope challenges that interpretation
of the independent survey.

## Controls and scope

The [executable checks](pair_flat.py) perturb each of the ten squared
ranges separately while varying the weight derivatives. A Gauss
contraction reproduces the six nonzero coefficients and four zeros.
Two supplied controls separate finite range changes from curvature.

* Add \((x_1-x_{*1})^2\) to A's weight and subtract it from B's.
  At the centre the Jacobian stays fixed. The chordal tetrahedron from
  the centre and three positive .018 axis steps gains **1.8%** in volume.
  Intrinsic curvature remains zero.
* Lift each station by a fourth coordinate \(\sqrt t\|X_i\|^2\) for
  \(t\ge0\), keeping the pilot weights. The reconstructed graph is
  \((x,\sqrt t|x|^2)\). With \(z=4t|x|^2\), its scalar is
  \(8t(3+z)/(1+z)^2\), giving 0.220601 at the centre for \(t=.01\)
  and right derivative 24 at zero. Here \(L=t h^2\), so the
  independent contrast detects the change.

**2b · Limit.** These controls concern the defined range comparator.
Intrinsic curvature requires evidence beyond a common three-dimensional
Euclidean table and product weights, for example joint responses that
do not factor. Spatial flatness alone leaves lapse gradients and the
extrinsic curvature of a slice undetermined. Independent clock or motion
records can distinguish spacetime responses invisible to this test.

```sh
python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.pair_flat
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/PairFlat.lean
```
