# Do the electric lines measure differences of the prices paid during a sweep?

**On one resolved line both active prices decrease, while the positive sweep angle is .47374344.** Even changing the phase branches cannot equate these two readings at the calibrated scale. Initial price records also predict the charged response at both first lines without the coherent timing bypass of the [cycle test](price_cycle.md).

[Calculated records](action_gaps.json) · [Replay](action_gaps.py) · [Independent phase derivative and controls](test_action_gaps.py)

## 2a · Use the same two moving charges

Take the [Level 4 pair](pair_kick.md) with zero bias and the same exterior, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The following are simulated follow-ups. Sample all 66 sharp placements uniformly, including their electric writes. Count two continuing records including waits per sweep F=BA. The two [electrical questions](charged_edge.md) are X=E₅/3 at 3031–3030 (odd) and X=(E₁−E₉)/3−1 from 2964–2996 and 2991–2989 (even).

After one unprobed sweep, at the cut after B and before A, score either the outgoing B price or the incoming A price on separate copies. The holders measure their squared cuts or the odd exchange signs on the active matching, including the corresponding writes. Sum the means from these separate trials with the [registered weights](../../SPEC.md#switching-contacts),

    H = Σ E²/108 + (π/2) Σ_active P_odd.

Use a separate copy for each term if desired. Multiply that term's outcome by the terminal reading before averaging. Keep every attempt and preserve coherence within each answer. This measures an active price in radians per visit. It requires no account of a switching reservoir.

Then wait a random number of whole sweeps without further readings. Apply the opposite circulations of 9 or 18 units around the earlier loops on the next A visit. Keep the [same pulse, binary test and terminal window](charged_edge.md#2a--the-two-readings). Before and after the pulse use independent delays each distributed as one plus the sum of 18 uniform integers from 0 to 65535. The second delay n includes the pulsed sweep. Fourier weight the terminal product by exp(−inΩ). No coherent superposition of waiting times is used.

Write R for the half difference between the two pulse signs and D for the same score with an unread binary X=0 test immediately before the pulse. These are vectors for the A and B prices. Get C from the unweighted sharp launch and terminal X product in an independent undriven run, exactly as in the earlier comparison. Its shift by 2048 sweeps reads the angle independently of the prices. At dose 9 form

    J=(R−D)/sin(.5) + 2D/sin(1),          y=Re(iJ/C).

## Why the reported differences are calibrated

The initial mixture remains uniform through one sweep. A projective test with outcome weights representing H leaves the sum of the weighted branches equal to H/66. Scoring the B price just before B and letting B finish would give the same weighted input since B preserves its own generator. The random wait suppresses off-diagonal elements in the sweep basis.

Let F have multipliers exp(−iωᵢ), with the same increasing order from zero as in the earlier test. Set hᵢ to the two expectations of H_A and H_B in sweep mode i. The B price is also its expectation after A since the final B preserves it. For an isolated transition i→j the pulse difference after the two masks recovers the derivative of conjugation by exp(−iθX). Its coefficient is i(hᵢ−hⱼ)|Xᵢⱼ|²/66, while C has coefficient |Xᵢⱼ|²/66. Their common window factor cancels. Thus y=hⱼ−hᵢ.

Independently, change the visit durations in the calculation to obtain exp(−ibH_B)exp(−iaH_A). Differentiating a simple eigenphase at a=b=1 gives precisely hᵢ. This checks the meaning of y. The detector uses only the original durations. An eigenphase and its duration derivative need not agree when successive generators differ.

| Transition | Loop | Angle per sweep | A difference | B difference |
|---|---|---:|---:|---:|
| 37→65 | odd | 2.48918794 | 1.072364 | 1.101065 |
| 38→65 | even | 2.48832473 | 1.041341 | 1.113709 |
| **37→38 held** | odd | .00086321 | .031023 | −.012644 |
| 28→33 | odd | .16969410 | .282493 | .452274 |
| 29→33 | odd | .14656859 | .131747 | .071203 |
| **28→29 held** | even | .02312550 | .150746 | .381071 |
| 33→39 | odd | .47374344 | −.058133 | −.053086 |

Subtracting the two comparison rows in each group predicts the held pair of prices within 10⁻⁹. The comparison determinants exceed .039 in magnitude, so independent scalar gains on the three lines of either triangle must agree to preserve this equality. Changing the applied phase on each held line by 25% with the analysis frozen gives vector errors above .009. The ratio ‖R−D‖ at dose 18 divided by twice that at 9 gives cos θ independently of the price weights. The one-unit part is proportional to sin θ before any frequency selection. On the calibrated short branch θ/54 gives 1/108 at all seven settings and 1.25/108 in the two controls. This tests the local drive and the signed response divided by the measured oscillator strength. A change common to the return and the response could escape it.

## Which threshold interpretation fails?

A time-independent generator of F would be diagonal in its simple spectrum. To agree on the stationary prices, its gap must equal the sum of the two price differences, up to a common choice of units. That sum is −.11121979 for 33→39. The gap required by F is .47374344 modulo 2π. Even allowing different nonnegative multipliers for A and B with sum at most 90, the resulting gap is between −5.4 and zero, missing every branch. The ordinary convention uses one of each. In those units any correction to the two stationary prices must differ between levels 33 and 39 by at least .5846 radians per sweep including the errors below. This is a mismatch of assigned phases. It does not measure work delivered to the switches. This rules out that calibration of the generator, including any common stock offset. A reversed orientation, arbitrarily large unknown conversion, additional work terms or a different clock would need their own tests.

The first odd and even lines have sweep price differences .01837902 and .53181711. They select different transitions within a fixed charged inventory. None measures an energy of adding a charge. Neither the onset from the lightest charged excitation nor a variation of intrinsic strength at physical momenta follows.

**Resolution.** Assume the same calibrated spectrum and line assignments as in [the window check](charged_edge.md#first-lines-and-a-held-response). The tests check that other gaps miss each centre by more than .000115. The post-window leakage factor is below 4.3×10⁻¹¹. The pre-window leaves all nondiagonal terms with a factor less than 10⁻²⁵ using the minimum circular gap above .000863. Each active price has norm below 4.1 from the eleven squared cuts and at most two odd answers. Cauchy–Schwarz in normalized trace thus bounds leakage per raw complex score by 2×10⁻¹⁰. With another 10⁻⁹ per raw score, use ε=1.3×10⁻⁹ in total. Each |C| exceeds .000058. At fixed calibrated phase the ratio error per component is at most

    (2/sin(1)+4.1) ε / (.000058−ε) < .00016.

Both |C| readings give angle error below 3×10⁻⁸ via the two phase errors divided by 2048. For the native dose ratio the smaller one-unit norm at 9 exceeds 1.5×10⁻⁶, with error at most 2√2 ε per norm, giving coefficient error below .00017. These are requirements on the simulated comparisons. No sample precision is claimed.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.action_gaps"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_action_gaps"
~~~
