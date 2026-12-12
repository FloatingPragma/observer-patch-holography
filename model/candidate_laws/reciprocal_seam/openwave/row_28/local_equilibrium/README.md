# Can the restricted modular clock set a shell temperature?

A [single launch](../record_ball/recovery/vacuum/temperature/README.md) excludes autonomous thermal rotation of this pair using just two later responses.

On the quiet Level 202 pair, the modular cost per unit work differs
by **more than 1.51%** between two conjugate local pulses. No common
clock gain reconciles them. A specific continuation into the exterior
does give a common conversion. Its inverse temperature would exceed
**3.8344 comparisons** if that conversion timed a stationary thermal
detector. The continuation requires an independent preparation test.

[Receipt](record.json) · [Exact bounds](measure.py) · [Controls](test_local.py)

## The observer comparison

Observer 0 and nine neighbours use unit faces 0 and 1 with the
[centred flux and seam comparison](../passive_field/README.md).
Use the c5 reference before births. Condition on the sum of the
centred fluxes. Read the difference of the potentials by the common
seam and the difference of the centred fluxes, each divided by √2
in action units. Matched replicas suffice. For each displacement
read the change of the **restricted** reference modular generator
K = −log ρ from the covariance of this pair. Compare with the work of
the full displacement, averaged over both signs to cancel linear terms.

A physical generator H at constant inverse temperature β on these
tests must give ΔK = β ΔH. This hypothesis is weaker than identifying
entire time evolutions. The [temperature theorem](../../../../../../Lean/Thermodynamics/CollarTemperatureReading.lean)
leaves that calibration open. The [earlier threshold](../clock_transfer/README.md)
tested detailed balance along the full field step. Here the restricted
reference can itself have a finite modular gap. There are no archived
vacuum samples. These are deductions from both Level 202 surveys and
the [declared field](../../../SPEC.md#declared-construction), with supplied
quadrature preparations.

## A test for any number of spatial contrasts

Use positive normal modes k of M=A⁻¹ᐟ²CᵀCA⁻¹ᐟ². In centred canonical
coordinates x,p, let Y be diagonal with y=√(k−k²/36). The vacuum
covariances are ½Y⁻¹ and ½Y with zero symmetric
cross term. Compare the work of coherent displacements using

    2H = xᵀ ΩY x + pᵀ ΩY⁻¹ p.

For the conserved energy take Ω=Y. For the unaliased step generator
take Ω=diag(θ), θ=acos(1−k/18)=asin(y/3), since 0<k≤9. Both increase
strictly with y. The same argument in potential-centred coordinates
uses y=√(k/(1−k/36)) with the original frequencies Ω.

Let V have orthonormal columns giving the same spatial contrasts
of x and p. Allow conditioning on other commuting fluxes orthogonal
to V. The covariances then satisfy 2X=VᵀY⁻¹V, 2P≤VᵀYV. For pulses
supported on these columns the work matrices are J=VᵀΩYV and
G=VᵀΩY⁻¹V. If any mode is pure, displacing it already costs infinite
relative entropy. Otherwise K is quadratic. A common finite positive
conversion for all pulses would fix both its Hessian blocks to βJ, βG
by polarization. Modular stationarity of the symmetric cross covariance
would therefore require GP=XJ. With Π=VVᵀ the trace gives

    tr(XJ−GP) ≥ Σᵢⱼ Πᵢⱼ² (yᵢ²−yⱼ²)(Ωᵢ−Ωⱼ)/(4 yᵢ yⱼ) ≥ 0.

Expand each product and exchange i,j to obtain the sum. Equality
requires Π to commute with Y. Those contrasts span invariant modes,
so the restriction is pure and the orthogonal conditioning does
nothing. Thus **no nonempty such aperture gives a finite scalar for
all these pulses**. This covers fixed linear contrasts with their full
canonical partners. It assumes neither autonomous cap dynamics nor
a particular exterior. It leaves room for different physical energy
operators, spatially varying weights and restricted pulse families.

## How well can two local pulses distinguish the rates?

Put u=(e₀−e₁)/√2 and w=(e₀+e₁)/√2 in the positive-mode basis, removing
the uniform mode. Then ‖u‖=1 and uᵀw=0. The following use centred flux.

    v=u−w (uᵀYw)/(wᵀYw),    R=uᵀY⁻¹u,    D=vᵀYv,
    k₀=√(RD),    η=√(D/R),    ε=log[(k₀+1)/(k₀−1)].

The pair has conditional variances R/2 and D/2. Its modular cost at
mean shifts q,p is ε(ηq²+p²/η)/2 by oscillator diagonalization.
The [passive bound](../passive_field/record.json) ensures k₀>1.
For separate local x and p displacements along u, the ratio of
the two proposed β readings is η²G/J. With spectral weights uᵢ²
write μ=E y² and V₂=Var(y²). For conserved energy J/G=μ. For
step phases J/G≥μ since asin(y/3)/y is increasing and weights
the squared frequencies toward larger values.

The measured incidence gives μ=2407/432 and V₂=6162977/5598720.
The receipt stores the nonzero components of
(CᵀC−CᵀCA⁻¹CᵀC/36)(e₀−e₁) and their corner counts. The seven
first-contact columns close within the panel, so no outside completion
changes either moment. Put a=√μ, b=√(27/4). Then

    μR−D ≥ μR−E y = E[(μ−y²)²/(ay(a+y))] ≥ c=V₂/[ab(a+b)].

The equality subtracts the zero mean of (μ−y²)/a. Since D≤E y≤a,
η²G/J ≤ a/(a+c) < 0.984896. Even independent relative errors of
0.76% in the two proposed β readings leave them unequal. The bound
uses exact chart inputs, with no assertion of vacuum sampling precision.

## Which exterior preparation can restore the comparison?

A positive-frequency wave packet of profile x has quadrature partner
p=Yx, a quarter turn of every mode in its own oscillator coordinates.
This is a second preparation, not a common elapsed time. Demand that
the observed means be q=1 and p=η on the respective trials, equal
radii on the measured modular ellipse, and leave the flux centre
unchanged. Thus

    uᵀx=1,     uᵀYx=η,     wᵀYx=0.

Minimize the total added coherent occupation xᵀYx/2. The unique answer is

    x* = (v + ηY⁻¹u)/(1+k₀),     x*ᵀYx* = 2η/(1+k₀).

Substitution verifies the constraints. Every allowed variation is
Y-orthogonal to x* by the same three equations, proving minimality.
The full works of the two phases agree for every Ω. The common ratio is

    β* = ε(1+k₀)/(2 Ω̄),     Ω̄ = (x*ᵀΩYx*)/(x*ᵀYx*).

Matching the ellipse imposes equal modular costs by design. The
quantitative prediction comes from the independent occupation minimum.
For step phases Ω̄≤π/3. The numerator decreases with k₀ because
log(1+2/(k₀−1))<2/(k₀−1). Its measured upper argument gives
β*>3.8344 comparisons. The [one-face placement](../thermal_scale/README.md)
requires 3.20120 Planck times. Combining them would require less than
0.83487 Planck time per proper comparison on that placement.

Another exterior excitation in the constraint kernel preserves all
initial cap means and covariances but can change the work. The finite
control demonstrates this ambiguity. Neither the minimum preparation
nor a physical time generator follows from the cap alone. A shell lapse,
horizon identification and Λ therefore remain open.

## Replay from the RER root

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.local_equilibrium
d=model/candidate_laws/reciprocal_seam/openwave/row_28/local_equilibrium
python3 -B -m "$m.measure" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m "$m.measure" --archive "$archive" | diff - "$d/record.json"
~~~

The last command checks both release manifests, kernels and the 378
port and electric panels. The finite numerical control uses a reflecting
perimeter only for testing, outside the exact bounds.
