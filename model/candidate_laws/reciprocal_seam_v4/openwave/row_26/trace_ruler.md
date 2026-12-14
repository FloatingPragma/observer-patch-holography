# Could the centre response calibrate a length per tick?

**A trace interpretation forces at least one light tick per link even if the centre samples energy from all five holders with unknown positive weights.** The total responses would fix the ratio to exactly one. This tests a physical identification of the contact exposure without any assumption about echo delays.

[Checks](test_trace_ruler.py) · [Tag readings](outer_mass.json) · [Local balance](stress_balance.md) · [Earlier total test](stress_scale.md)

## 2a · The same launches as the outer mass comparison

On the [Level 4 path](contact_clock.md) 291–290–481–483–480 compare the correlated reference R and stationary ψ to U = 11111. Keep the same exterior. Use fresh copies for first replies and for the two active repeats on each visit. Average the two visits equally. For energy scores E, longitudinal pressures S and outer and inner odd probabilities o,i the [stationary comparison](stationary_pair.md) gives

| Relative to U | 3E in path order | 3S | (3o,3i) |
|---|---|---|---|
| R | 2,3,3,3,2 | 1 everywhere | 1,1 |
| ψ | 2,4,5,4,2 | 1 everywhere | 1,2 |

The exposure derivative after common electric subtraction is D = π(o+i)/2 per visit. Credit each participant half its active contact, as in the [local trace](metric_contact.md). Observer 481 then has d = πi/4, doubling from π/12 to π/6. This is the specified generator derivative inferred from repeats. It need not generate an entire sweep.

## 2b · Let the spatial response be unknown

Set c = ℏ = 1. Try a common proper length L per link and duration τ per count, z = L/τ. Test the [trace hypothesis](stress_scale.md#2b--what-the-spatial-identification-would-require) that equal fractional changes in proper duration and longitudinal length give the measured exposure derivative. Transferring the symmetric path balance to these units assigns one factor z to energy flux and another to momentum flux. This requires the actual current and stress to transfer, including end forces.

First let 481 read **any** fixed nonnegative spatial average of E with weights w summing to one, even with a different normalized average of S. Allow an unknown positive gain B. With no omitted terms, d = B(Σ wⱼ Eⱼ − z²/3) on both comparisons. The pressure is uniform. Subtract twice the R equation from the ψ equation to obtain

    0 = B(z² − 2 + w₄₈₁)/3.

Thus z ≥ 1. At z = 1 only the central energy can contribute. For z ≤ .036 the predicted ψ response is at most (5−z²)/(3−z²) times the R response, by checking each address. At least one discrepancy must then be

    ≥ (π/12)(1−z²)/(8−2z²) > .0326 radians.

Include measurement and identification errors in this budget. An extra pressure multiplier alone would have to exceed 771 at that small scale. Signed weights can evade the bound. Take weights z²−1 at 290 and 2−z² at 481 with B = π/[4(3−z²)]. Both readings agree.

**Independent total check.** Suppose integrated energy and pressure in tick units are AΣE and Az²ΣS, with the same trace prescription on the whole guide. Then

    π/3 = A(13−5z²)/3,     π/2 = A(17−5z²)/3.

The unchanged pressure fixes A = π/8 by subtraction, then z = 1. On the blind half mixture W the inferred 2L times energy is 10zA, over 710 times the [single-register cap](outer_mass.md#how-much-energy-is-that). This uses the current regional normalization. It does not equate accumulated action with energy as in the separate [return test](return_cost.md).

The missing step is physical. Neither a uniform strain nor its coupling to these contacts has been measured. Additional material or wall work, transverse response under a different dilation, different observer scales or a different entropy register require separate calibration. This test supplies no proper ruler or gravitational strength by itself.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_trace_ruler"
~~~
