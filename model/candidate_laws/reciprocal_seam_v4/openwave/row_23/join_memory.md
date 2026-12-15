# What two charge transfers leave in a return signal

**Observer 1950 can resolve the extra price of two transfers sharing a cut, even after accounting for their separate motion.** At two analysis frequencies the extra phase on the first preparation is 1.348 and .285 radians. The same local electric coefficient predicts both. Eliminating an unobserved charged placement makes the response depend on frequency. There is no onset at the lowest measured charge line in this comparison.

[Probabilities](join_memory.json) · [Instrument and reader](join_memory.py) · [Independent predictions and controls](test_join_memory.py) · [Single encounter](join_vertex.md)

## 2a · Select a return through the two-transfer sector

Use the [charged source and four preparations](../row_02/charged_pair/gap.md) on the Level 4 path. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Keep the strict source at 1951–1948, parked upper, exterior compensation and fifteen alternating cuts f, −3−f including the join. Packed P has eight lowers on the left and eight vacancies on the right. Only five labels can change here, left positions 0,1,2 at 1951,1949,1941 and right positions 0,1 at 1950,1938. The [native dynamics](../../dynamics.py) retain all ten words and writes. The omitted links contribute a common phase.

1. Contact 1951–1950 once. Apply phase x to a lower at 1950. Route the two changes of the transfer T to left r and right 1 by reversible transpositions with the writes, leaving P fixed. Use r=2,1 in that order.
2. Contact the join again and repeat x at 1950. Count n sweeps on the five continuing histories, each two writes including waits. Visit 1949–1951 then 1941–1949, retaining all cut prices. During these sweeps the two left deficits can move. The right wing waits.
3. Contact the join once more. Route a chosen output pair back, repeat x at 1950, then make the terminal join contact. Score a lower at 1950 with packed labels on the fourteen holders outside the join. Count every attempt. Timed contacts, phase settings, routing, coherent storage and matching of records are supplied. Launch, two extra contacts, bookings and readout lie outside n.

Take x through the eight eighth roots of unity. Average the success probabilities weighted by x⁻³. Each amplitude has powers zero to three. Only the third power times the conjugate constant survives. The constant requires P through both extra visits. The third power requires a transfer on launch, **another** transfer at the first extra visit and the reversal of one at the second. Indeed 1950 is blank on the routed T before the first extra visit. A remaining double transfer cannot have the packed spectator labels at the detector. Recording occupancy just before the terminal pulse erases this harmonic in the control.

During the double transfer D, label the remaining left lower by j=0,1,2. The visible ports j=1,2 correspond to r=2,1. At j=0 both deficits have crossed 1949–1951. This placement must return before it can contribute to the selected interference. For the pilot omit both extra contacts and their middle tag, use x⁻², and track the single left deficit j=r=1,2 in the complementary preparation f′=−3−f.

## 1 · Match the single-transfer motion

Write χ for the phase per squared cut per count, s=(9+6f)χ and δ=18χ. A cut e raised by three costs (9+6e)χ. Raising it twice costs twice that plus δ. Relative to P the three prices in order j=0,1,2 are

    D at f           δ I + diag(δ, −s, 0)
    T at −3−f              diag(0, −s, 0).

The common δ comes from the twice-crossed join. At j=0 the near left link receives the same extra price. Each active exchange contributes g times identity minus swap times g in either experiment. Thus the complementary pilot matches **every** exchange and single-path price after the common shift. An additional parked count with all exchange off at j=2 gives the common phase ρ=exp(−iδ) by comparison with zero delay. This also fixes the reference for the frequency scan.

Let Hₙ be the matrix of measured harmonics, output by input. The launch, first join and input routing give one factor per input. Output routing, second join and detector give one per output. At zero delay H₀ is diagonal. The factors have equal magnitudes within each bank since the local join detuning is independent of r, although spectator phases can differ. Thus Rₙ=H₀⁻¹ Hₙ / ρ²ⁿ, with ρ=1 for the pilot, gives the visible block of Uⁿ up to fixed diagonal unitary similarity. U is one three-position sweep after removing the common shift.

## 2a · Remove all earlier visits to either visible port

Use fresh copies with n=0,1,2,3. Form the first returns by subtracting amplitudes, leaving the paths coherent.

    F₂ = R₂ − R₁²,     F₃ = R₃ − R₁ R₂ − F₂ R₁,     λ = F₃[1,1]/F₂[1,1].

Here [1,1] denotes the port j=1. The only hidden placement is j=0, so λ=U₀₀ and Fₙ=λⁿ⁻² F₂ for n≥2. This predicts R₄ and R₇ by Rₙ=Σₖ₌₁…ₙ Fₖ Rₙ₋ₖ with F₁=R₁. The held records agree within 10⁻⁹, including a terminal phase advance 7ω on seven-sweep copies at each of two prescribed pitches. That extra pulse checks the sign and clock convention. The frequencies are Fourier settings of the recorded delay, modulo 2π per sweep. They are external analysis settings, with no change in the incident preparation or independent momentum scan.

At z=exp(iω), sum the first returns with weights zⁿ⁻¹. Eliminating one hidden amplitude gives

    V(z) = R₁ + z F₂/(1−zλ),
    det V(z) = det U · (conjugate(λ)−z)/(1−zλ).

The determinant follows by writing U in visible and hidden blocks. The numerator is affine in z with constant det R₁=det U · conjugate(λ) by the cofactor identity and linear coefficient −det U. The series converges since |λ|<.71. Form B(z)=det V_pilot(z)/det V_D(z) and read arg[B(z)/B(1)]. This removes the frequency-independent factors, including det U. Only the two measured hidden returns remain.

| f | −arg λ pilot | −arg λ double | Extra phase at 2Δ | At π/4 | At π/2 |
|---:|---:|---:|---:|---:|---:|
| −1 | .789193 | 1.145206 | .000221 | 1.347953 | .284953 |
| −2 | .781603 | 1.137673 | .000225 | 1.365998 | .274843 |
| 0 | .796776 | 1.152694 | .001958 | 1.330209 | .295127 |
| −3 | .774020 | 1.130109 | .002068 | 1.384362 | .264814 |

## Predict the comparison from the independent charge clock

Take Δ from the [holding gap records](../row_02/charged_pair/gap.json) in radians per continuing count. Use its local exchange-odd rate o, the [exchange calibration](turn_scale.md) g and the common price δ from the parked count. On the same two-site contact law Δ=2(√(g²+s²/4)−g). Hence

    s = sign(½−o) √(Δ(4g+Δ)),
    d = (t+s)/2,   w = √(g²+d²),
    λ(t) = exp(−i[g+t+(t−s)/2]) (cos w − i d sin(w)/w).

Take t=δ for D and 0 for the pilot. This is the stay amplitude at the first mobile contact followed by the idle price at j=0. The two predicted λ agree with the moving records within 6×10⁻¹¹ at nominal g. Conversely the uncorrected moving ratio is exp(−2iδ) λ(δ). Under equal surcharges on the two links its negative phase on 0…¼ determines δ uniquely. The phase is g+7δ/2−s/2+atan(d tan(w)/w), strictly increasing since tan(w)/w is positive and increasing there and d increases with δ. This gives 1/6 within 4×10⁻¹¹ of the separate parked reading on all four preparations.

In a changed-price control subtract 1/6 only during motion when 1949–1951 has risen by six thirds. All join visits, bookings, waits, common price and exchanges remain. The two three-position generators now coincide, so the phase contrast vanishes at every frequency. Both tested values fall below 10⁻⁹.

The measured holding gap changes almost ninefold. Its time-unit equivalent 2Δ on the two-write sweep lies in a smooth part of the response. The two schedules differ and no sharp threshold transfers between them by clock conversion alone. Even in this apparatus an arbitrary extra potential on the hidden placement with the same price would be indistinguishable. The test isolates an effective frequency response of a specified overlap. It leaves open a coupling change at a physical transfer scale and onset from the lightest free charged excitation.

## Precision

The receipt stores probabilities times 10¹². Allow 10⁻¹⁰ per rate including rounding and assume exact operations and stable phases. The harmonic costs at most that much. Each diagonal gain exceeds .062 in magnitude. Before the ρ correction the ratio error is below 3.3×10⁻⁹ per entry since each true ratio has magnitude at most one. The parked phase error is below 3.4×10⁻⁹. Through n=3 the corrected matrix norm error is below e=5×10⁻⁸. Products of true return blocks have norm at most one. Expanding the polynomials gives errors below 3.1e and 8.1e in F₂ and F₃. With |F₂[1,1]|>.35 the λ error is below 1.5×10⁻⁶. Each of four determinant phases in the normalized comparison costs at most twice arcsin(1.5×10⁻⁶/.28), giving total error below .000044 radian for the λ-based reader.

The independent gap intervals have width below 1.1×10⁻¹⁰. With |Δg|≤6.5×10⁻⁸, endpoint propagation gives s error below 10⁻⁸. The two-step unitary integral bound then gives λ prediction error below 3×10⁻⁷, allowing the parked uncertainty too. These are design tolerances on simulated probabilities. A delay-dependent phase error or a change in the charge clock between preparations could imitate a shift.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.join_memory"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_join_memory"
~~~
