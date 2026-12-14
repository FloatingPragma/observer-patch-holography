# Can the charged wave replace a geodesic in the volume estimate?

**Yes, conditionally. Change the time coefficient in each volume bound.** The [local current](timelike_probe.md) departs from the geodesic speed law. Its calibrated dispersion still gives two rigorous bounds on the same volume for relative lapses .9 to 1.1, provided that dispersion holds in common proper units throughout the survey.

[Interval proof and controls](test_timelike_band.py) · [Local records](../row_30/waves.json) · [Dispersion](../row_30/README.md) · [Two chord families](timelike_volume.md)

## 2a · What is calibrated

Use the Level 4 lower between 1207 and 1237, with the two electric preparations kept separate. Use two continuing counts per sweep, a cell for distance and the upper speed 1/√2. Take the positive envelope branch, with no frequency offset or extra potential. Its local pitch k has frequency ω and group speed v given by

    cos ω = cos δ − p(1−cos k),       v = p sin k / sin ω.

The first pitch k₀ with v=1/2 is approximately .035372 or .106218. For t=1−cos δ, q=1−cos k and L=8p²−2p(1−t), its q₀ is the smaller root of 3p²q²−Lq+t(2−t)=0. The [test](test_timelike_band.py) allows 10⁻⁹ absolute error on each of the three four-count return probabilities determining cos²(2δ) and on the sharp transfer p. It uses the matching root for each admissible calibration. Launch error is separate.

## 2b · From the two chord means to volume

Assume static spherical propagation, common clock and length standards, and an isotropic Hamiltonian Nω(k) with fixed δ,p and lapse N normalized at the rim. **The envelope pitch k must be the canonical momentum magnitude in these local units**, with no additive momentum shift or vector potential. Thus at area radius r and bearing α to the radial direction, the conserved angular momentum is r k sin α. Energy conservation fixes ω=ω(k₀)/N on the small branch. Require complete regular chords with increasing turning coordinates. These are supplied hypotheses for the projection. The local guide does not establish them.

**Carrier control.** The measured cell ratio −exp(ik) also equals exp(i(π+k)). Taking π+k as the momentum magnitude on the outgoing branch and reversing the vector for the other direction keeps the local fringes and speeds. It replaces f below by N(π+k)/(π+k₀). At N=1.1 the proposed upper expression then falls more than 1.65 below N³ pointwise on both preparations. An independent direction or momentum calibration matters.

In the [volume survey](timelike_volume.md) let M,J be the light time and angle means and Mₜ,Jₜ those of the lower. With x the optical radius divided by its rim value, the lower turning coordinate is x f where f=N k/k₀. The angular integral weights the cube of the turning coordinate. The time integral weights its square divided by local speed. Thus in the same normalized positive optical volume measure as for light,

    F=f³,     G=f²/(2v),     d=Jₜ/J=⟨F⟩,     a=(1/√2) Mₜ/M=⟨G⟩.
    Normalized proper volume = (3J/4) ⟨N³⟩.

The geodesic substitutes are h³,h for h=√(2−N²). The relative errors below apply pointwise and to positive means. Even these small departures matter. Using the geodesic upper formula directly gives less than N³ pointwise at N=.99945 on the first preparation and .99464 on the second.

| Electric setting | F/h³−1 in ppm | G/h−1 in ppm | β₋ | β₊ |
|---|---:|---:|---:|---:|
| −1 | [−22,69] | [−15,43] | −1.24252524 | −4.24127431 |
| 0 | [−192,617] | [−129,387] | −1.24160333 | −4.23034136 |

Take c₋=√2−2 and c₊=√2−1. For either c set β=(3−cF′(1))/G′(1). The lower and upper volume bounds are

    (3J/4) [1 + β(a−1) + c(d−1)].

Allow ±4×10⁻⁷ on each displayed β before applying measurement errors. The geodesic consistency checks on a,d in the original estimator need not hold for this dispersion.

**Proof.** Both weights equal one at the rim. The function Q=1+β(G−1)+c(F−1) agrees with N³ in value and derivative there. On the entire lapse interval, (Q−N³)″ is below −2.8 for the lower choice and above .44 for the upper one. Integrating twice gives pointwise inequalities on both sides of one. Positive averaging proves the claim.

For the derivative check let a dot denote d/d log N. Write H=ω/(k v), u=k cot k and j=ω cot ω. Then

    Ḣ = H[−1−j+H(1+u)],    u̇ = H[(k/sin k)²−u],    j̇ = (ω/sin ω)²−j.
    A = d log F/d log N = 3(1−H),    Y = d log G/d log N = 2(1−H)+Hu−j.
    F″ = F(A²−A+Ȧ)/N²,             G″ = G(Y²−Y+Ẏ)/N².

The test encloses each of 256 adjoining lapse intervals at 30 decimal places. It uses k/√(2q)=asin(√(q/2))/√(q/2) through cubic order in q/2 with a geometric tail, and sinc through sixth order with the alternating remainder. To avoid cancellation it computes r=N²q/(h²q₀) from

    r−1 = [(N²−1)(1−t/(p q₀)) + ω₀² (sinc²(ω/2)−sinc²(ω₀/2))/(2p q₀)] / h².

**First variation from angles alone.** At a flat reference J=Jₜ=4/3 and N=1. The derivative of a normalized average of the constant 1 is zero. Hence δd=F′(1)⟨δN⟩, giving

    δ log B = (3/4) [δJ + (3/F′(1))(δJₜ − δJ)],      B = 3V/(4πR³).

Use F′(1)=−2.99959718 or −2.99636324 respectively, each within 10⁻⁷. This replaces the coefficient −1 in the [stationarity comparison](timelike_volume.md) under the same uniform calibration throughout the perturbation.

### Finite changes from three angular means

Add a release at speed 1/√3 cells per sweep. Its first pitch is .050040 or .150656. For this launch use 2p²q²−[6p²−2p(1−t)]q+t(2−t)=0. The test repeats the [current experiment](timelike_probe.py) at both signs on each local guide. Holder 1239's gain times five gives the signed speed to 10⁻¹¹ numerically. The rim launch and continuation into the ball remain assumptions.

Let S denote the new angular weight, calculated exactly like F with this new reference pitch. Write e=Jₛ/J=⟨S⟩, γ=3/F′(1), λ=S′(1)/F′(1). The two λ values are .49980979 and .49826608 within 4×10⁻⁸. Bound B from below and above by taking c=7.5 and 9 respectively in

    (3J/4) [1 + γ(d−1) + c(λ(d−1) − (e−1))].

For the lower case set Z=N³−1−(γ+cλ)(F−1)+c(S−1). For the upper case reverse the sign. In each case Z and Z′ vanish at one. For any N in the band,

    Z(N) = (N−1)² ∫₀¹ (1−s) Z″(1+s(N−1)) ds.

On s in [i/128,(i+1)/128], bound Z″ below by its interval lower bound over all lapse cells within (i+1)/1280 of one. Sum with weights (255−2i)/128² for i from 0 to 127. This bounds twice the integral below by .04 and .16 respectively. Both pointwise inequalities follow. The same series apply to S with h²=1+(1−N²)/2 and 1−t/(p q₀) replaced by 1/2−t/(p q₀).

**Synthetic check.** With optical radial gain one and N=1+.4x²(1−x²), the turning coordinate increases since −5<A<0 and d log N/d log x ≤.1. Numerical integration gives [1.212672,1.231949] and [1.212556,1.231591] around the direct 1.222815. The three angular means narrow these to [1.222442,1.225993] and [1.222123,1.225618]. These use full angular means. The [four-angle error budget](timelike_sampling.md) belongs to geodesic controls and would need a new bound here.

**Where the argument fails.** Increasing only the interior gap by .1% at N=1 makes the lower expression exceed N³ by more than .0028. Taking conserved N(ω+.01δ) makes the upper expression fall short by more than .0004 at N=.99. These are sensitivity controls. A common offset is invisible to the local splitting. Even the two actual guide calibrations cannot be interchanged freely. The first rim frequency is below the second gap at unit lapse. A survey still needs the same calibrated medium, the correct energy reference and evidence connecting its chords to the clocks and light of the same observers.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_timelike_band"
~~~
