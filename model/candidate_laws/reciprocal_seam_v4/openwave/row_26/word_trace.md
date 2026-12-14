# Which stress does the angular comparison measure?

**The first joint entropy and the tag angles measure the longitudinal trace.** The gain is fixed by the exchange action. A preparation with increasing energy at every holder gives decreasing joint entropy. This separates the trace from any positive average of longitudinal energy in moving frames, even if the spatial weights are unknown.

[Observer comparison](word_trace.py) · [Receipt](word_trace.json) · [Checks](test_word_trace.py) · [Joint words](contact_clock.md) · [Angular test](word_angles.md) · [Conserved stress](stress_balance.md)

## 2a · Recover pressure without using the exchange price

Use the same simulated Level 4 follow-up on 291–290–481–483–480, fixed exterior and common [clock reference](test_contact_kernel.py). The receipt pins the release manifest and input files. Number holders from zero and links from one. A visits 1 and 3. Every δ is a derivative at zero unlabelled admixture into the same reference. Keep the basis or probe choice as a setting. Use separate copies for the following.

* Leaders 290 and 483 and the waiting holder 480 give the [joint A record](contact_clock.md). H is the entropy of its 108 coarse answers. Obtain W by summing the three [inverse angular responses](word_angles.md) measured at count three. The held single odd pair is averaged over common rotations here, preserving both slopes.
* Two ordinary [colour repeats](live_source.md) give the odd rates p₁,p₃. The derivative of the [source action](../../SPEC.md#the-local-comparison) under equal exposure is Aₑ = (π/2)(p₁+p₃) radians above common offsets.
* On previously unmarked trials, recover the five scores q before A and q′ after A using [first replies](first_replies.md) alone. The receipt stores blank and tag rates, with the second experiment reflected as in [the stress reconstruction](stress_balance.py). No repeat enters this decoder.

For matching signs σ = (−,+,−,+,−), set E = (q+q′)/2 and F = σ(q−q′)/2 site by site. The right end waits, so its outside momentum current K₅ is zero. Momentum balance gives Kᵢ = Kᵢ₊₁ − 2σᵢEᵢ working inward. Then Sᵢ = (Kᵢ+Kᵢ₊₁)/2. The local identity E−S = twice the active odd rate gives the following on the full colour space, including coherent variations. Condition on and average the four common bases.

    p₁ + p₃ = E₀/2 + E₃ − E₄ = Σ(Eᵢ−Sᵢ)/4
    δH = −ln(2) δW/12 = ln(2) δAₑ/(2π) = ln(2) Σδ(Eᵢ−Sᵢ)/16.

The first equality also follows from E₀ = 2p₁ and the shared inactive contribution at 483 and 480. It permits a signed measurement using just three energy readings.

## Move one odd pair

Use the uniform odd pair on link j with other colours independently uniform, called Oⱼ. High chooses uniformly among all ten pairs. In the table only the stress columns are in units of 1/30. All entries are changes from reference.

| Arm | δE | δF | δS | −δW | δH in nats |
|---|---|---|---|---:|---:|
| High | 4,6,6,6,4 | 0,0,0,0,0 | 0,2,2,2,4 | 2/5 | ln(2)/30 |
| O₁ | 40,20,0,0,0 | 0,0,0,0,0 | 0,−20,0,0,0 | 2 | ln(2)/6 |
| O₂ | 0,20,20,0,0 | 0,0,0,0,0 | 0,20,20,0,0 | 0 | 0 |
| O₃ | 0,0,20,20,0 | 0,0,0,0,0 | 0,0,−20,−20,0 | 2 | ln(2)/6 |
| O₄ | 0,0,0,30,30 | 0,0,0,−10,−10 | 0,0,0,30,30 | 0 | 0 |

For an exact check, every pair other than the selected one has odd rate 1/3. Through one adjacent turn a tested sign has the mean of its original and swapped rates since the commutator has zero expectation on these real inputs. The [test](test_word_trace.py) checks those traces with integers and compares the separate first replies. Both inactive placements leave the two active pairs individually uniform. Every angular matrix stays unchanged. The complete joint probabilities can still carry correlations.

Among site-independent linear sums Σ(aδE+bδF+cδS), O₂ forces c = −a, O₄ forces b = 0 and O₃ fixes a = ln(2)/16 for δH. No uniqueness outside this class is needed.

## 2b · A positive energy kernel fails even with free spatial weights

Suppose the first joint slope is a fixed nonnegative sum of local longitudinal contractions

    δEᵢ − 2u δFᵢ + u² δSᵢ.

Allow arbitrary weights and several velocities per site, absorbing positive normalizations into the weights and the common speed conversion into u. Compare at the same first visit, with the same vacuum subtraction. This covers timelike contractions of the path tensor with no additional transverse, exterior or apparatus response.

1. **Calibrate on High.** For O₃ the contraction at either affected site is 20(1−u²) against 6+2u² in table units. Thus the ratio is at most 10/3 on every nonzero positive sum. The joint and angular comparisons require 5. The shortfall in the joint slope is at least ln(2)/18 nats.
2. **Calibrate on O₃ instead.** The fair mixture of O₂ and O₄ gives at least half of the O₃ prediction yet has zero measured slope. Subtract half the O₃ contraction. The residuals at sites 2 and 3 in table units are 20u² and 5+10u+25u². The other sites contribute nonnegatively.
3. **Test the sign alone.** Choose High with probability 2/3 and the uniform even pair on link 3 with probability 1/3. In units of 1/90, δE = (8,12,2,2,8), δS = (0,4,14,14,8) and δF = 0. Every such nonzero kernel increases. But δH = −ln(2)/180, δW = 1/15 and δAₑ = −π/90.

An absolute error ε per raw frequency on both preparations gives at most 112ε on each δE or δF by the [first-reply decoder](first_replies.py), hence 280ε on δ(p₁+p₃) via the three energies. At ε = .00001 this is below the sign control's 1/45. The repeat route costs 16ε. These are resolution requirements for those two source comparisons, separate from errors on H or angles. The kernel inequalities use the exact model rates.

This distinguishes an exposure derivative from a candidate lapse response on the same material. The contact data do not select a metric variation. A signed strain with the trace coupling passes this test. Other joint records, additional stress components, different times or a restriction on fixed-volume directions require separate checks. In particular, the [directional ticket instrument](contact_tensor.md) has a different entropy. Proper volume, the identification of the tag plane with spatial angles and the physical action normalization in [G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.word_trace"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_word_trace"
~~~
