# Which records do the two sides of an area comparison keep?

Two adjacent Level 202 homes give **opposite second variations** of
conditional entropy on the same preparation. When each cut conditions
on its own electric boundary there are two independent directions of
decrease. A round de Sitter waist permits only one. Keeping the same
outer electric comparison throughout restores the required signature.
Both choices give exactly zero first variation.

[Calculation](measure.py) · [Receipt](record.json) · [Tests](test_complement.py) ·
[Coupled field and stock spectrum](../joint_cut/README.md)

## What would identify a horizon?

Take a round geodesic sphere at proper radius χ on a time-symmetric
de Sitter slice of radius R, with Λ=3/R². Its area is
4πR² sin²(χ/R). For normal speed f the first area variation is

    δA = (2/R) cot(χ/R) ∫ f dA.

This follows by differentiating the angular length R sin(χ/R). A
stationary area and **one motion with nonzero mean normal speed**
would therefore force χ=πR/2 and ΛA=12π. The physical speed need
not be measured in absolute units for this implication. It must move
the surface in the mean. A change of the observers admitted to a
comparison has no such guarantee.

Here is a necessary test independent of any assignment of velocities.
At that equator the second variation along f is

    Q(f) = ∫ (|∇f|² − 2 f²/R²) dA.

Indeed, for the normal graph χ=πR/2+t f the angular metric factor
is cos²(tf/R) and the radial term in the metric adds t² df ⊗ df.
Expanding the area density gives the formula. The eigenvalues of
the negative Laplacian on the round sphere are ℓ(ℓ+1)/R². Only
the constant mode makes Q negative. In any plane of settings one
linear combination has mean-zero normal velocity, hence Q≥0.
This remains true with arbitrary mixing of controls and unknown
gains, even if the velocity map has a kernel. Nonlinear accelerations
of the surface drop out by stationarity.

On the weaker [time-symmetric Einstein vacuum branch](../moving_surface/PAIR.md#proof-in-a-local-frame)
with intrinsic round radius R and spatial second fundamental form
zero, replace 2/R² by Λ−1/R², using the trace of the shape variation.
Two negative directions would require ΛA>12π on that branch.
Allowing timelike motions, shear or variations of the ambient metric
changes the test.

## One common experiment, two ways of handling the shared seam

Use homes A = 1597172492 and B = 1597172495 and call the remainder C.
Both homes opened vacant. Their mutual link is quiet. Each has one
strict write to C, on different links. The port and sharp-change
reports agree in both radius surveys. Use the [same c2–c5 preparation
and coupling](../joint_cut/README.md#which-comparison-is-being-made)
immediately after those writes, before propagation. Fix the opening
electric background with the held pairs at their own homes. The
conditional readings below are predictions. The archived sharp link
changes check the calibration. No absolute vacuum fluxes were sampled.

Condition on the outer vector of three absolute electric readings
from AB to C. Write x and y for the two bits denoting final charges
−3x, −3y. The total electric change is −3(x+y) in charge thirds,
because the opening fluctuations are circulations. At a given outer
reading the alternatives can only be 01 and 10, or a single word.
The measured outer incidence has rank two and the mean difference
of the two alternatives lies in that plane. Their vacuum likelihoods
overlap. The [uniform noise bounds](../joint_cut/README.md#two-owners-suffice-for-a-quantitative-test)
give mean remaining binary entropy

    0.155300195 < s < 0.269911785 nats.

The interior is a tree. With the outer reading fixed, the internal
electric value from A to B plus A's outward readings, less A's
opening divergence, is −3x. The internal value distinguishes the
two possible words exactly. Each stock also distinguishes them.
C sees the two complementary partner charges. The remaining field
and interior operations on C can change the conditional vectors there
without destroying this distinction.

* **Condition each cut separately.** At either singleton condition
  also on the internal seam, as it belongs to that home's boundary.
  No interior cycle remains. Both singleton entropies vanish.
  At AB condition only on its outer boundary, leaving s. The two
  sides of each pure conditional bipartition have equal entropy.
  Thus the three singleton values (A,B,C) are **(0,0,s)**.
* **Keep the outer comparison fixed.** At A and B retain the shared
  seam label instead of removing its uncertainty. At fixed outer
  readings each side of every nontrivial cut distinguishes the
  two branches whenever both occur. The conditional pure vector has
  orthogonal branch supports on A, B and C separately. Assigning the
  oriented link to either endpoint works because both charges already
  fix the label. The three values are **(s,s,s)**. There is no extra
  entropy for duplicating a charge sign.

No measurement of the whole exterior is needed for the inferred C
entry. The two protocols differ in which information is conditioned
away. The first uses a different centre for each cut, so ordinary
subadditivity for a single tripartite density need not hold.

## A finite stationarity and compatibility test

On matched copies include each whole group independently with
probabilities p,q,r. Retain the choices and average the entropy
conditional on them. This is a supplied comparison of eight masks,
obtainable by reweighting three numbers. There is no entropy term
for the choice itself. Empty and complete masks have value zero.
Let a,b,c≥0 be the three singleton entropies, each equal to that of
its complement. The mean F is unchanged by replacing every probability
by its complement. Thus **every first derivative vanishes at half
acceptance**, independently of geometry. The Hessian is constant,

    H = [   0     c−a−b   b−a−c ]
        [ c−a−b     0     a−b−c ]
        [ b−a−c   a−b−c     0   ].

Three conditions are equivalent at this order.

1. The three numbers obey all triangle inequalities.
2. A pure state on a tripartite tensor product has these three
   entropies. Necessity follows from subadditivity and purity. For
   sufficiency put independent pure pairs on each edge ij with
   entanglement −Hᵢⱼ/2. Their incident sums are the prescribed values.
   Any finite nonnegative entropy is attained using finitely many
   maximally entangled qubit pairs and a final partially entangled pair.
   This is an existence statement at the entropy level.
3. H has at most one strictly negative eigenvalue. Its trace is zero
   and determinant twice the product of the off-diagonal entries.
   A failed triangle makes exactly one of these entries positive
   and the others strictly negative. This gives two negative
   eigenvalues. With all entries nonpositive the determinant is
   nonpositive, allowing at most one negative eigenvalue.

Condition 3 is precisely compatibility **through second order** with
the area Hessian above, with a free reference value and positive
conversion. Necessity was shown above. For sufficiency diagonalize H,
use a rescaled constant normal velocity for the negative axis, orthogonal
degree-two harmonics for the positive axes and zero for any null axis.
This realizes the quadratic form. It does not supply such a motion
on the law. Two groups cannot give this obstruction, since their
Hessian has only one pair of opposite eigenvalues.

For the changing centre, F=s(pq+r−pr−qr). Its only stationary point
is p=q=r=1/2 and its Hessian eigenvalues are **−s,−s,2s**. The exact
minimum uniform change of a,b,c that would restore compatibility is
s/3, above 0.05176673 nats. Increasing both zeros and decreasing s
by that much saturates a triangle. No smaller correction can close
the gap. For the common record, F=s(p+q+r−pq−pr−qr) with eigenvalues
**−2s,s,s**. Along (p,q,r)=(1/2+t,1/2−t,1/2) the changes are exactly
−st² and +st² respectively. The sign needs only one nonzero offset.
A smooth increasing area calibration with strictly positive derivative
preserves the Hessian signature at a stationary setting.

## Why the first derivative alone cannot fix Λ

On the uniform line p=q=r=t, both protocols have the same normalized
response 4t(1−t). On a sphere of radius R the offset
R asin(2t−1) from the equator realizes it exactly. For any R′>R
the same absolute area curve is also realized near t=1/2 at

    χ(t) = R′ asin[(R/R′) √(4t(1−t))].

This second surface is interior and its velocity vanishes at the
middle. Even a complete scalar response along this line leaves
the two assignments indistinguishable if no inclusion order is kept.

## Does fixed-volume stationarity give the calibration?

There is an independent test if F is proposed as the **entire bulk
entropy** in the [saturated fixed-volume bound](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1027-L1041).
Suppose all three common-record controls vary a single smooth surface
in a fixed round spatial three-sphere, through a round geodesic sphere
of intrinsic radius a. Assume a twice differentiable family and a
nonzero enclosed-volume differential at the middle setting. The plane
of volume-preserving first variations intersects the two-dimensional
positive subspace of F in at least one nonzero direction. There is a local
constant-volume curve with this tangent by the implicit function
theorem. The first derivative of F is zero, so the second derivative
of F on that curve is positive.

On this same curve the normal speed f has zero mean. For a round
geodesic sphere with principal curvature h in ambient curvature K,
the second variation of area at fixed volume is

    ∫ (|∇f|² − 2(h² + K) f²) dA ≥ 0.

Indeed, subtract the constant mean curvature times the volume before
differentiating the area. The variation of mean curvature is
−Δf−(2h²+2K)f. The volume term is constant on the curve. The Gauss
equation gives h²+K=1/a², the first nonzero Laplacian eigenvalue is
2/a², and integration by parts gives the bound even away from the
equator. Therefore F+ηA for η positive would increase along the curve.
It cannot saturate the ceiling at the middle setting on this family.
This tests a stronger premise than first-order stationarity. The
separate proposal that F measures area still requires an independent
physical identification. Changes of the ambient geometry, additional
entropy terms or a restriction on the controls are outside this test.

## A sufficient ordering test with no speed measurement

There is a stronger positive implication. Give each group one independent
uniform number per trial. Admit it at every setting t above that number.
This realizes the same uniform mask probabilities, now with **nested
observer sets on every trial**. A fixed outer record can be retained
throughout. At settings 1/2−h, 1/2 and 1/2+h for 0<h<1/2 both side
means fall by the same fraction 4h². The reduction is exact.

Suppose this order carries over to nested physical regions with areas
increasing functions of these mean readings. Require the central surface
to be the round sphere at χ. The other surfaces may be nonround radial
graphs over it with signed radial changes of opposite signs and absolute
values at most d. Let a=|χ−πR/2|. If d≤2a, the graph displaced toward
the equator stays between χ and its reflection πR−χ. Its angular
length R sin(χ′/R) is nowhere smaller than on the reference sphere.
Slopes only increase the area density. This contradicts the measured
order of areas. Therefore, for 0<d<πR,

    a < d/2,      0 ≤ 1−ΛA/(12π) < sin²(d/(2R)).

With such nested graphs converging to the middle as h tends to zero
this forces the exact horizon identity. No rate of convergence or
nonzero velocity calibration is needed. The interior construction above
fails the two-sided order. The equatorial control obeys it.

Mask inclusion is a statement about information available to a group.
It does not by itself turn an ensemble mean into the area of a single
region or establish that the reconstructed radial graphs are nested.

The result concerns a proposed positive conversion of these conditional
entropies into the area of one smooth spatial surface. A mean over
unrelated physical surfaces would have a different Hessian. The
[OPH stationarity argument](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4492-L4557)
concerns transfers at fixed volume with independently calibrated geometry.
The common-record test passes. A link to the proper area of the
same screen, its absolute normalization and either the physical
nesting or the nonzero mean motion remain open.

## Replay from the RER root

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.complement_area
d=model/candidate_laws/reciprocal_seam/openwave/row_28/complement_area
python3 -B -m "$m.measure" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m "$m.measure" --archive "$archive" | diff - "$d/record.json"
~~~

The optional replay checks the two manifests, production kernels and
378 port and electric reports. The two surveys have a common seed.
