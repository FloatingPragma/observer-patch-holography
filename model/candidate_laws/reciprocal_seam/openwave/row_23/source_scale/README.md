# When does a moving colour first change the other charge’s phase?

**At the second record.** Move a colour once from 78 to 20, immediately before the ordinary opening at 9–37. The new steady field and the emitted pulse change the sign at 9–37 in opposite directions. After one continuing record they cancel exactly. After two, the predicted angle is **−1/135 radian**. Reading the phase at the other contact on matched copies gives the same angle.

A stronger result concerns the free interval. On these same holders, exact bounded comparisons at formation and after one and two records would determine the response on **every charge and radiation input in the tested space**, assuming a repeated channel with no hidden memory. Even a nonlinear process that passes every one-step comparison on these launches can fail the second. The finite simulated counts support a narrower conclusion. No intrinsic change in coupling is resolved.

[Record](result.json) · [Calculation](study.py) · [Independent checks](test_source.py) · [Formation test](../phase_response/README.md) · [OW23](../../solutions/row_23.md)

## Same holders, two placements

Use observer 0's complete Level 1 chart, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Only the enrolment is archived. These are simulated follow-ups using the [registered construction](../../../SPEC.md#declared-construction). Continuing comparisons use the holders' record clocks under c3 and c6. Use fresh copies for different questions.

Start with the [least expensive eligible sharp opening](../intrinsic_work/README.md), a double at 9, a vacancy at 37, colours at 6, 11, 78 and upper singles elsewhere. The stationary gradient balances the charges. Fix the magnetic centre at zero. Let y identify the third colour's location, 0 for 78 and 1 for 20. Prepare each y independently at its own stationary gradient. On separate copies make y=1 by a **real full exchange** from y=0. This also emits a wave. The ordinary service at 9–37 then runs once. Its lower finishes at 9 (x=0) or 37 (x=1). Include both collar outcomes. The two ends compare the signed exchange [as at formation](../phase_response/README.md#which-records-can-the-holders-compare), with no further service changing the singles during the wait.

Write a and b for the transverse amplitudes of the two sharp writes, +3 at 9→37 and −1 at 78→20. Use the [sharp impulses and 53 receiver samples](../private_transfer/README.md) at 52–56 to calibrate both, with the three-unit pilot divided by three for b. This calibration and the free rotation during pilot extraction are supplied separately from the unknown process tested below. Rⱼ = exp(−iθⱼ) denotes one calibrated step and Eⱼ = 6 sin θⱼ its [line price](../local_threshold/README.md). For these impulses aⱼ* bⱼ is real. All prices here refer to the field, excluding the controller.

## Predict the steady interaction before measuring it

In a coherent incident pulse α compare the two exchange signs z = ⟨X⟩ + i⟨Y⟩. Use the sign convention absorbing the opening's minus. Let gᵧ be the steady price for moving the lower divided by six on placement y. As in the [charge-clock test](../charge_clock/README.md), take this from separate work records. [Composing the displacements](../released_kernel/PROOF.md) gives

    z(n,y,0) = exp[−in gᵧ + Σ |aⱼ|²(Rⱼⁿ−1)],
    z(n,y,α) / z(n,y,0) = exp[2i Im ⟨α,(1−R⁻ⁿ)a⟩].

At y=0 use just the component bⱼ of the visitor's pulse in each trial. No visitor moves on these copies. At one count the second line predicts an angle ℓⱼ = −2 Re(aⱼ* bⱼ) sin θⱼ. The replay instead composes the incident, moved and exchanged amplitudes and reads this angle from the sign ratio. All **26** measured-to-predicted gains are one within 10⁻¹⁰. The signed contributions range from −.00062434 to +.00303902. The smallest magnitude exceeds .0000076. A .0000001 angular error per difference permits about .014 gain error on that line with exact pilots.

Let I be the stationary interaction price. The immediate field square has zero cross term on distinct seams. Its radiation part contributes 2 Σ Eⱼ Re(aⱼ* bⱼ). Orthogonality of the gradient and circulating parts thus gives

    I = 6 Σ ℓⱼ = .054439021897.

Check on fresh stationary copies by actually exchanging 78 with 20. With the lower at 9 the immediate bill is .035230499. With the lower at 37 it is .089669521. The difference is I, also 6(g₁−g₀). The altered charge is measurable even when the first phase comparison cancels.

## A held moving visitor

Compare the real exchange with leaving the colour alone. The angle of z(n,1,b) relative to z(n,0,0) is predicted entirely by the 26 optical comparisons and the clock angles,

    φ(n) = Σ ℓⱼ [sin(n θⱼ)/sin θⱼ − n].

Alternatively prepare the colour in a coherent equal combination of idle and the exchange, erasing the controller bit using the new location. Ask 9–37 for x, and measure both quadratures of the 78–20 exchange on separate copies. Use the positive sign for an even visitor. The ratio of visitor signs for x=1 and x=0 gives the same angle, by symmetry of the mixed price and of Re(aⱼ* bⱼ). The two x values occur equally often. Include both. A permanent visitor movement record erases the visitor exchange contrast in both quadratures. Use the first experiment when the visitor starts with a definite movement.

| Continuing records | Predicted and observed radians | Changed incoming pulse |
|---:|---:|---:|
| 1 | 0 | 0 |
| 2 | −.007407407 | −.007464185 |
| 3 | −.023662551 | −.023836135 |
| 13 | −.117958292 | −.117735828 |
| 100 | −.910352470 | −.910310600 |

An independent test evolves the electric and face readings after just the visitor write. The accumulated phase is −1/18 times the sum of the resulting readings at 9–37 through n−1. This follows directly from [the electric phase identity](../released_kernel/PROOF.md). At time zero the increment there is zero. After one count the signed shared face contributes (6/5)/9 = 2/15, hence −1/135 after two.

In the control change the pulse shape at fixed steady charge. The lowest two lines have Eⱼ−E₁ below the independently measured preparation price .202918707442. Multiply their visitor amplitudes by 1.25. Multiply the remaining amplitudes by about 1.009245 to keep Σℓ fixed. This control preserves the one-count cancellation while shifting the two-count phase by over .000056. Errors of .0000001 per pilot and .00001 on the held phase separate the predictions, since |2 cos θⱼ−2|≤1. This is a pulse calibration control. The comparison price is a threshold for an eligible preparation, with no measured particle mass or energy deposit implied.

## Can a nonlinear process imitate all these readings?

Use the private Gaussian commands α of the [formation test](../phase_response/README.md#two-bounded-checks-on-arbitrary-responses), independently on each stationary placement y. The question concerns the calibrated two charge arrangements x at each y and arbitrary transverse inputs, with these stocks and magnetic centre fixed. The initial environment must carry no copy of the commands or subsequent choice. Test formation and ages 1 and 2. Age 3 supplies a further resolution check. Two banks per setting suffice.

* Read the two locations. On the chosen address subtract the predicted coherent wave Rⁿ(α+xa) at detection. Ask the [collective field reader](../free_response/README.md) whether any radiation remains. Count out-of-support addresses as failures. This is a supplied terminal displacement and vacuum effect. It requires no continued action of the unknown propagation during readout.
* Ask 9–37 for the exchange sign on an axis cancelling the predicted angle of z(n,y,α). Its predicted mean is v = exp(−‖(Rⁿ−1)a‖²/2), independent of the command. Equivalently combine X and Y measurements on separate copies. The count banks use a single adjusted axis. Its calibration, including the stationary work phase, is an input. A marked control reduces the mean to zero.

The tested sign operator B has norm at most one. Let P project onto the two expected address and field terms for this command. Within P the sign has zero diagonal and off-diagonal modulus v. Its positive eigenvector is precisely the target joint signal. Thus PBP = v(2T−P) for the target projector T and ‖PB(1−P)‖ ≤ √(1−v²). This also follows by squaring the exchange sign. If the mean miss probability of the first bank is q and the mean of B is m, Cauchy on the off-block term gives

    1 − ⟨T⟩ ≤ [v − m + (1+v)q + 2√((1−v²)q)] / (2v).

This loose upper bound also holds if q is only an upper bound. In each of eight settings use 8,388,608 independent simulated trials per bank. All dark tests passed. Use q ≤ log(1600)/N and subtract √(2 log(1600)/N) from each measured sign mean. The all-pass bound and Hoeffding with a union over sixteen banks give **above 99.89% mean joint fidelity** in each setting at simultaneous 99% confidence under exact calibration. The Gaussian integration is analytic and the counts use binomial sampling of the resulting rates. This is a mean over the commands. It gives no uniform bound on arbitrarily rare inputs.

### Why two free steps suffice at exact precision

Assume the **same memoryless quantum channel** acts each count after formation. Include both addresses and the radiation in its input. No earlier collar, counter, command or stored record can select a different step. No assumption of work or address conservation by a competing channel is needed. Assume the independently calibrated detector and preparation maps. The following implication requires q=0 and m=v exactly.

1. At each tested age the mean fidelity then equals one. By continuity and full support this holds for every coherent input. Since any two coherent inputs have nonzero overlap and the target map is an isometry, the environment of an isometric implementation is constant across commands. Their span is dense. Thus the action from incoming field to the output at this age is fixed on the whole input space.
2. In the signed basis the target formation is Vψ = (ψ,D(a)ψ)/√2. The target free step U rotates radiation by R on both addresses with relative phase exp(−igᵧ). The first test after formation fixes the unknown step on the range of V. The second fixes it on the range of UV. These are the graphs of S₀=D(a) and S₁=exp(−igᵧ)D(Ra). Their overlap is nonzero, so the two environment vectors of the step agree by inner-product preservation.
3. Any vector perpendicular to both graphs would require a nonzero fixed vector of S₁†S₀, a scalar times a displacement by a−Ra. No such vector exists. A passive basis choice makes any nonzero displacement a translation of one real oscillator coordinate. A square-integrable translation eigenfunction would have periodic magnitude. The observed nonzero pulse makes a−Ra nonzero. The two graphs therefore span a dense subspace. The repeated channel equals the calibrated step everywhere in this sector.
4. To link the two y sectors use the coherent visitor above with incoming vacuum. Read its exchange sign at zero and one, on separate copies. The predicted complex means are 1 and .998937266−.005865577i. The known within-sector signals make each observed sign the prediction times the overlap of the two remaining environment vectors. Both predictions are nonzero. Matching them fixes their relative phase and excludes a hidden y record at formation and then at one step. This uses the same channel on both stationary and coherent visitor trials. Without it, dephasing y passes the two sharp banks. The coherent comparisons are exact predictions, outside the sampled confidence statement.

**A third count controls an instability.** Two graphs alone have arbitrarily poor coverage near a translation eigenphase. Include the third graph S₂=exp(−2igᵧ)D(R²a) by testing age 3. For projections Pⱼ onto the three graphs, ΣPⱼ ≥ sin²(11/540) I/24. Indeed S₀ S₁† and S₀ S₂† commute up to phase of magnitude γ = 2|Im⟨(R−1)a,(R²−1)a⟩| = 11/270. Substitution of the [impulse power](../free_response/README.md) gives γ = (CA⁻¹Cᵀ)ₛₛ/54 = (11/5)/54 at the source s. For (u,v) let eⱼ=u+Sⱼ†v and Q=Σ‖eⱼ‖²/2. Then ‖(1−S₀ Sⱼ†)v‖≤‖e₀‖+‖eⱼ‖. Bounding the commutator by twice the sum of these two differences gives |sin(γ/2)| ‖v‖ ≤ √(12Q). The same bound holds for u using S₀† Sⱼ. Sum the squares. This is a subspace bound, with no conversion from finite ensemble fidelity to operator norm assumed.

**A failing second count.** Let h be one quantum each on lines 13 and 17 and define T₋ψ=(ψ,−D(a)ψ)/√2. Before each free step reflect the single vector T₋h in sign. This nonlinear alternative is invisible at formation and at the first count on *every* incident input because T₋ is orthogonal to V. On the next count, for input k the stay amplitude is proportional to

    |k⟩ − (⟨h|k⟩ − exp(−igᵧ) ⟨h|R⁻¹D(−a)RD(a)|k⟩) |h⟩

up to a known phase on each output component, with R here denoting its number-space action. This follows by projecting UVk onto T₋h before applying the step again. The probability on h is exp(−ΣCⱼ) ∏ⱼ∈h (1−Cⱼ)² / 2 = **.483111** with Cⱼ=|(Rⱼ−1)aⱼ|². For the two distinct occupied lines k=16,21 the probability is (1+exp(−ΣCⱼ) ∏ⱼ∈h∪k Cⱼ)/2, within 10⁻¹² of .5. The ordinary process gives .5 on both. This control changes the quiet charge rule. A step with a hidden clock could instead wait until every tested age has passed.

The conclusion concerns this charge family, declared phase law and calibrated instruments. The static and moving comparisons give the same interaction. **OW23 stays Partial, expected 🚧.**

## Replay

From RER omit `--mounted` for the bundled chart.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.source_scale
.venv/bin/python -B -W error -m "$m.study" --mounted
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_source"
~~~

Divide angular, work, gain, fidelity and probability integers by `unit`. Fractions use rational strings. `visitor` is indexed by x then real and imaginary. `overlap` gives real, imaginary and modulus. `signs` uses zero-based y and age. All counts, sites and line indices are plain integers.
