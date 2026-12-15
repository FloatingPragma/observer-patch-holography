# One early charge comparison predicts two different first lines

**D's fifth write gives the signed electric coefficient .0092592593 in radians per squared field unit per write.** The later charge readings give first frequencies .38534748 and .40365144 radians per three writes on the same four holders. Both agree with that coefficient. Neither first frequency alone selects a charged threshold.

[Conditional rates and frequencies](star_lines.json) · [Reader](star_lines.py) · [Controls](test_star_lines.py)

## 2a · What D reads

Use the [blank parity experiment](../row_26/blank_capacity.md) on GHI with its [separate four-holder star](../row_26/field_survey.md). Level 202 radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [contact records](../row_26/seven_registration.json) and [ports](../row_27/fork_light.json) supply the registration. The branch inputs, fourth holder, fixed exterior, repeated release, aligned start, available duration and charge detector are supplied for simulated follow-ups.

G records GH then GI parity on the blank, even 0 or odd 1. Retain all four records with probabilities (12,6,6,3)/27. On a fresh launch of each branch place a lower at D 1549354381. In units of thirds the incoming electric readings at G from I,D,H are (1,−3,1). Repeat GI,DG,GH by priorities 9,10,11. Count local writes from this new release including waits. On fresh copies D asks at write 3n−1 whether its outward reading is −3. This says whether the probe is home. Count every miss. No earlier route mark is made.

From the four conditional return rates r in order 00,01,10,11 form

    S = (6r₀₀−r₁₀)/5,    M = (r₀₁+r₁₀)/2,    A = 3r₁₁−2r₀₁.

These are the responses on the uniform symmetric, mixed and alternating sectors of the three colours by the [branch identities](../row_26/test_blank_capacity.py). No coherent sector selector is needed. Each branch already has definite GI parity, so the initial GI turn adds just a phase.

## The signed price at n=2

Write g=π/4 for the registered exchange angle, χ for the electric coefficient and x=4χ. The squared field costs in units of χ are 11 on any leaf and 3 at the hub. Use the [two return routes](../row_26/field_survey.md#2a--a-charged-check-on-the-same-triple-marginal). Their cross coefficient is

    ν = √(g²+x²),    a = cos ν − i x sin(ν)/ν,
    Z = −(g sin(ν)/ν)² a⁴ exp(2i(g−x)).

The two colour turns on the stayed route have mean 1, −3i/4, −1 on S,M,A respectively. Indeed each swap has zero mixed mean and the three-cycle has mean −1/2 there. The common incoherent background drops out. Thus

    Z = (S−A)/4 + i(2M−S−A)/3,
    −arg(iZ) = 2x + 4 atan(x tan(ν)/ν).

A common additive offset and positive gain disappear from this angle. The inversion uses the declared g and short branch |x|≤.1. Here tan(ν)/ν is increasing with ν and lies between 1.27 and 1.30, so the right side has derivative above 6 and magnitude below .72. The first visit alone gives an even function of x. At the second, S,M,A = .24778975, .13158406, .37768744. Recording the route makes all three .31273860 and leaves the angle undefined. A relative phase in the apparatus or different gains between parity records would need independent calibration.

## Predicting the later frequencies

Keep χ from D5. On separate copies also add circulation j=±1 along G→I→1549354419→1549354416→1549354372→H→G. The internal readings become (1−j,−3,1+j). Only the tree evolves. A fourth setting replaces the lower by the neutral upper at j=0, with a parked lower at C and C→D reading −3 to preserve the divergence. D still reads −3 precisely on return. The active charge jump d is 4 for the lower, 1 for the upper.

Subtract the price with the probe at the hub. The price at each leaf D,H,I is χ[(f−d)²−f²], where f is the corresponding component of (−3+d,1+j,1−j). In S or A the four possible probe locations suffice. Use the colour frame obtained by moving from the hub to each leaf by the corresponding full swap. A move back undoes the swap. When a different leaf is visited the two colours there and at G have exchange sign +1 or −1. Thus add g on the two active positions with off-diagonal −g, and add 0 or 2g respectively on the other two. This gives the [three successive generators](../../SPEC.md#the-local-comparison) with no fitted prices. The six absolute principal angle differences of their one-sweep unitary predict the lines. The three visits may be cyclically reordered for eigenvalues.

| Setting | First S line | First A line |
|---|---:|---:|
| Original lower | .38534748 | .40365144 |
| Lower, either circulation | .45007514 | .46312340 |
| Upper, compensator at C | .40647763 | .40642111 |
| Changed rule control, j=1 | .48820683 | .48643599 |

**Independent reader.** Use only the later rates n=3…23, D8 through D68. The replay exponentiates all ten colour inventories with their full electric writes. In either projected series p, take dₙ=pₙ₊₁−pₙ. For n=9…16 and l=0…5 set

    Uₙₗ = (dₙ₊ₗ+dₙ₋ₗ)/2,    Vₙₗ = (Uₙ₊₁,ₗ+Uₙ₋₁,ₗ)/2.

For six lines the columns of U are sums of six time series with factors cos(lω). V inserts one extra factor cos ω per series. Full column rank therefore gives the six cosines as eigenvalues of U⁺V. A constant offset and gain drop out independently of D5. All six lines in every column agree with the predictions within 10⁻¹⁰. This identifies folded frequencies within the four-location model. More modes could imitate finite records.

### The late gaps alone give the same signed price

For equal electric increments on the three leaves set C = 4 + 2Σ cos ω separately on the six S and six A lines. This is the squared modulus of the sweep trace. Write u=|a|² and φ=−arg(iZ). Then

    (C_S+C_A)/2 = 9u+u³,       (C_S−C_A)/(12u²) = sin φ.

Only stays contribute to the trace because each leaf is visited once. With the hub price removed, the three leaf contributions each equal a exp(−i(g+x)) exp(−4ix) times +1 in S or −1 in A. The hub contributes [conj(a) exp(−i(g+x))]³. Squaring gives the identities. The first equation increases strictly in u and the second fixes the signed angle on the calibration branch.

The late data alone give u=.500238569, φ=.262682056 and χ=.0092592593, predicting both D2 and D5. For every equal increment u≥.5 since |sin ν/ν|≤sin(g)/g for ν≥g. Applying this same inversion to either circulation would give **.48395926**, rejecting equality even without the early rates. The full unequal-increment calculation passes.

**Controls.** With χ=0 both first lines are .39384942. Negating χ interchanges S and A spectra. Conjugate the generators by a sign change at G, negate them and add 2gI to see this. A separate changed rule adds 1/27 on each link with |E|=4. It leaves every original calibration trial intact but adds 25% to the largest leaf increment on the j=1 arm. Its held first lines miss the original predictions by over .023.

Reversing j preserves even the complete S,M,A return series. Drop the first GI and final GH outside the probe contacts. Transposing the product reverses its order because the generators are real symmetric. Interchanging H and I then restores the schedule with j reversed. The return block on each uniform sector has unchanged squared matrix norm. This argument uses the full three-colour sector including both mixed copies. **Keeping record 01 instead** distinguishes the two circulations at D8, .04796045 versus .02649618, and at D44 by .50062. Thus the measured spectrum alone cannot specify the applied field pattern.

## Resolution and scope

At unit gain take absolute error ε=10⁻⁸ per conditional probability, including preparation errors that can be bounded this way. At D5 the complex error is below 3.23ε and |Z|>.124. The angle error is below 27ε and the χ error below 1.13ε. At most 16 squared units per visit imply a predicted gap error below 6×16×1.13ε by continuous eigenphase variation. In the later reader each matrix error has norm at most e=10√48 ε. The calculated least singular values exceed .045 and the eigenvector condition numbers are below 4.72. In the unperturbed eigenbasis of L=U⁺V the change is bounded by 2×4.72e/(.045−e), using (U+ΔU)⁺(ΔV−ΔU L) and |cos ω|≤1. This is below .000146 in cosine. Cosines within each series differ by over .09 and all first angles lie between .38 and .49, giving first-line errors below .0004 radians. For the late price each C error is below .001752, giving |Δu|<.000195 by the cubic. On the original lower the sine error is below .0014 by substitution, hence |Δχ|<.000062. This allowance need not resolve the tiny difference between the two upper first lines. No sampling precision is claimed.

The line shifts are consequences of exchange, the electric preparation and the symmetry of the three colours at a single χ. They supply a comparison between a signed local action and frequencies on D's own record. Neither circulation nor a change of symmetry is a calibrated momentum transfer. A common energy per stock adds only a phase on every fixed inventory, including the separate upper trial. The experiment supplies neither an absolute rest price nor a threshold for creating a charge or for a change of intrinsic coupling.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.star_lines"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_star_lines"
~~~
