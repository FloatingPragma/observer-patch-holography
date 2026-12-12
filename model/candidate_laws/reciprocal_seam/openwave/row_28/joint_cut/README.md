# How much of a strict write does the electric field reveal?

[Keeping the outer comparison fixed](../complement_area/README.md) changes the signs of the area variation test on these same two homes. Both protocols have a stationary point.

Two neighbouring Level 202 homes can compare their settled charges
with all three absolute electric readings on their boundary. On the
declared vacuum preparation, the mean entropy left inside after that
comparison of electric readings is **between 0.155300195 and 0.269911785
nats**. Measuring only the total leaves 0.346573590 nats of stock
uncertainty. On the separately archived sharp-change instrument the
link changes recover both charges exactly.

[Record](record.json) · [Calculation](measure.py) · [Controls](test_joint.py)

## Which comparison is being made?

Hold the opening loads, ballots and service decisions fixed. Use the
[primary matching and private coin calculation](../reference_entropy/undriven/README.md).
Include the original singles with their local held references. Use one
fixed opening electric background independent of those local pairs,
the [c2–c5 field](../../../SPEC.md#declared-construction) and the
[charge-controlled shift at fixed face flux](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field/model.py#L1-L32).
Compare immediately after the disjoint primary writes with no intervening
field step. Both ends can read the same boundary E with opposite signs.
Call its absolute outward vector B. Take B as the shared centre and
retain full regional matrices on the compatible matter and interior
field degrees of freedom at fixed B. This specifies the algebra being
tested. The mixtures below are also predictions for observers ignoring
the boundary readings, by integrating each conditional probability
against its actual B distribution.

The archive fixes the graph and preparation and supplies a check on
sharp **changes**. No absolute c5 quadrature samples were archived.
An opening sharp electric measurement would disturb that preparation.

## Exact conditional spectrum for any finite cut on the sphere

Write C for signed seam by face incidence. Fluctuating electric readings
range over the circulation space im C. Every circulation splits into
circuits, and each simple circuit is the summed boundary of the faces
on one side, with interior seams cancelling. Omitted seams merge faces.
At fixed boundary readings the free variations are precisely circuits
inside plus circuits outside. Indeed a circulation zero on every crossing
restricts to a circulation on each side, and conversely.

For each crossing birth let xᵢ be one if the inside stock settles at
charge −3 and zero otherwise, and dᵢ one if it opened double. Word x
has prior 2⁻ᶜ for c crossings. Its outward shift Jₓ has entries
3(dᵢ−xᵢ) there and zero elsewhere. Write b₀ and Σ for the mean and
covariance of the opening B. Given the final b, the weight pₓ is
proportional to

    exp[−(b−b₀−Jₓ)ᵀ Σ⁺ (b−b₀−Jₓ)/2]

on b₀+Jₓ+range Σ and zero off it. This follows by translation of
the vacuum electric density. The inside density has spectrum

    ⨁ₓ pₓ(b) ρ_G,             S(inside | b) = S(ρ_G) + H(p(b)).

To see this, exterior stock words are orthogonal, so tracing them
kills every cross term. Inside words likewise have orthogonal supports.
At fixed x the opening Gaussian wavefunction is restricted to B=b−Jₓ.
In fixed inside and outside cycle coordinates this substitution changes
only constant and linear terms in its quadratic exponent. The real shift
of its mean and the remaining linear phase both factor into displacements
on the two sides. Thus the reduced Gaussian ρ_G has the same spectrum
in each branch. This argument permits a complex vacuum phase. Every
strict birth wholly on one side attaches orthogonal local stocks and
translates that side's electric coordinates, an isometry preserving the
spectrum. The private coin factors out. These operations commute with
the crossing translations on the disjoint matching.

Distinct words give distinct shifts. The parallel supports either
coincide or are disjoint. On common support, differences of log weights
are nonconstant affine functions, so ties occur only on null hyperplanes.
Consequently almost every b gives a unique maximum weight. The
[Gaussian also has a unique largest eigenvalue](../passive_field/README.md).
There is **no exact I/d tensor factor with d > 1** inside these b
sectors, including on the 412-crossing aperture of the primary receipt.
Resolving x as well leaves just the same Gaussian spectrum. Ignoring
the field altogether and retaining the crossing stocks alone gives
c fair bits, since the exterior stocks distinguish every word.

This fixes the within-sector term for this choice of centre in the
[finite entropy split](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L29-L65).
No differential entropy of a continuous centre has been assigned.
It gives no proper area normalization. Different centre projectors,
mixtures of opening backgrounds correlated with matter, finite resolution
and subsequent field propagation need their own comparison. No argument
here selects this cut as a horizon.

## Two owners suffice for a quantitative test

Owners 1597172492 and 1597172495 share one quiet link. Each opened
vacant and received a strict write from outside. One more outward seam
was quiet and one abstained. The interior has no cycle, hence S(ρ_G)=0.
The sharp shot gives outward changes (0,0,−3). The unmeasured vacuum
fluctuations have exactly zero outward sum and span the whole zero-sum
plane, by rank two of the measured boundary incidence T. Thus the
total resolves 00 and 11 exactly and only 10 versus 01 is ambiguous.
This pair has combined probability 1/2. A single strict birth would
always be resolved by the total.

Use the [vacuum covariance](../passive_field/README.md) with action
18. Put M=A⁻¹ᐟ²CᵀCA⁻¹ᐟ², Y=√(M−M²/36), L=T A⁻¹ᐟ² and W=L Y⁺ Lᵀ,
extending T by zero on all remaining faces. Then Σ=9W and the two
means differ by ±3d for d=(1,0,−1). Their squared separation in noise
units is δ²=dᵀW⁺d. The following bounds need only the three measured
faces in the receipt and 0 ≤ M ≤ 9I.

* δ² is the minimum of vᵀYv over Lv=d, by least squares on the positive
  modes (L kills the kernel). Take v=A¹ᐟ²z with z=(−3,7,−3)/10 on
  these faces. Tz=d. With s=vᵀv and m=vᵀMv, Cauchy–Schwarz twice gives
  δ⁴ ≤ s m − m²/36 = 11696/625.
* With y=Lᵀd, yᵀM⁺y ≤ 2 because C A⁻¹ᐟ² M⁺ A⁻¹ᐟ² Cᵀ is an
  orthogonal projector. On positive modes 1/(x−x²/36)=1/x+1/(36−x).
  Thus (dᵀWd)² ≤ ‖y‖²(2+‖y‖²/27), with ‖y‖²=23/12. Since
  δ²(dᵀWd) ≥ (dᵀd)², δ⁴ ≥ 62208/15433.

Hence 2 < δ² < 4.326. Within the ambiguous pair let p denote the
posterior and u=2√(p(1−p)). Its mean is the integral of the geometric
mean of the two Gaussian densities, exp(−δ²/8) by completing the square.
Binary entropy is g(u)=h((1−√(1−u²))/2) for h in nats. This function
is increasing and convex, with g″=(atanh x−x)/x³ for x=√(1−u²).
Jensen's inequality and the endpoint chord bound the mean entropy by

    g(exp(−4.326/8))/2  <  E_B S(inside | b)  <  log(2) exp(−2/8)/2.

These bounds are uniform in the unsurveyed exterior. They are predictions
on the stated preparation, with no sampling error. A numerical control
uses a reflecting perimeter on the local panel and independent Gaussian
quadrature. Its artificial perimeter never enters the bounds.

## Replay from the RER root

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/joint_cut
m=model.candidate_laws.reciprocal_seam.openwave.row_28.joint_cut
python3 -B -m "$m.measure" | diff - "$d/record.json"
python3 -B -m pytest -p no:cacheprovider -q "$d"
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m "$m.measure" --archive "$archive" | diff - "$d/record.json"
~~~

The optional archive command checks both run manifests, both production
kernels and the 378-owner port and electric panels. The large aperture
uses its own hashed deposition and [replay](../reference_entropy/undriven/README.md).
