# A return can create an apparent price tag

**An unchanged phase filter identifies the signed launch and a split on more than 68% of selected returns. Nine extra sweeps reverse which answer means which launch.** Fewer than eleven attempts in a hundred thousand return on average. Counting misses as well, the best identification from these two binary reports is below 50.04%. Even a fair coin can appear more selective after requiring a return.

[Joint rates](return_phase.json) · [Calculation](return_phase.py) · [Checks](test_return_phase.py) · [Phase calibration](phase_price.md)

## Keep the phase response fixed

Use the same twelve holders from 1557806156 to 1557806862, four continuing counts per sweep U, and 22 preparations V of the [free comparison](free_beat.md#one-guide-two-choices-of-preparation). Choose the signed launch N_A or the first minimum-price split S with equal probabilities. These are predictions from the calibrated [quadratures](phase_price.json) on simulated copies. Settings were explored on these data.

Compare arms differing by eight free sweeps. The two output amplitudes are (1 ± U⁸)/2. Let both outputs evolve freely for q additional sweeps, then ask whether they returned anywhere to V. Report the port and this one yes/no answer. Resolve no location or internal label within V. The complete plus rate on input x is (1 + Re x†L₈x)/2 with Lⱼ = V†UʲV. It cannot depend on q.

On copies also use −i and i in place of the arm signs. In order s = 1, −1, −i, i the receipt gives each complete port probability and its joint probability with a return,

    Jₛ = ‖a + s b‖²/4,     a = L_q x,     b = L_(q+8) x.
    Cₓ(q) = (J₁ − J₋₁) + i(J₋ᵢ − Jᵢ) = a†b.

| Common sweeps q | Input | Plus, all attempts | Returns per million | Plus among returns |
|---|---|---:|---:|---:|
| 3 | N_A | .501168 | 98.15 | .2866 |
| 3 | S | .500734 | 104.18 | .6507 |
| 12 | N_A | .501168 | 81.05 | .6831 |
| 12 | S | .500734 | 71.45 | .3189 |

The selected success rates use equal priors **before** selection. At q = 3 guess S on plus, N_A on minus. At q = 12 use the opposite assignment. With every attempt retained, the optimal equal-prior score is 1/2 plus one quarter of the sum of absolute differences over the four (port, return) frequencies. The 50.04% limit refers to each of these two experiments.

The relative phase arg(Cₙ conjugate(Cₛ)) is 3.0790 and −2.8880 radians respectively. The **circular** change exceeds .29 radians allowing for the errors below. An unknown common price per sweep cancels. A stationary phase measurement with the return projector commuting with U would give the same Cₓ at both delays by cancellation of Uᑫ. Even allowing positive changes of contrast, the two phases cannot give one fixed signed price difference over eight sweeps. The common evolution changes which alternatives can return together.

**Flat control.** Choose P_C or S. Flip a fair coin and evolve for 19 or 6 sweeps accordingly. The two amplitudes z¹⁹/√2 and z⁶/√2 have identical power at every phase z on the unit circle. Among returns the long route occurs with frequencies .7487 and .2252. Guessing P_C on long and S on short gives over 75.7% correct among returns. The coin carries no phase reading at all.

## Limits for every such receiver through twenty sweeps

Take a complete bank of ports f(z) = Σⱼ₌₀…₂₀ cⱼ zʲ with Σₚₒᵣₜₛ |f(z)|² = 1 everywhere on the circle. Accordingly Σₚₒᵣₜₛ ‖c‖² = 1. After each port record the same yes/no return. These bounds allow different delays at different ports and arbitrary decisions on all the results.

* **Without a zero-delay arm**, the probability of return is below 4.7% for any launch. Put A = Σⱼ₌₁…₂₀ Lⱼ†Lⱼ. The integer check below gives A < .047 I. For each port, Cauchy–Schwarz bounds ‖Σⱼ cⱼLⱼx‖² by ‖c‖² x†Ax. Summing proves the claim. Replacing every return flag by a miss changes success by at most the chance of a return. The [phase-only bound](phase_price.md#stronger-bound-for-deciding-between-any-pair) therefore gives success **below 67.2%** on all attempts.
* **Including an immediate bypass**, let g(c) be the difference between two inputs' complete rates at one port and r(c) the corresponding difference for joint returns. The [Gram inequality](phase_price.md#a-calibration-independent-of-the-chosen-phase-band) gives |g(c)| ≤ .845‖c‖² for every coefficient vector. Put c′ = (0,c₁,…,c₂₀) and c⁻ = (−c₀,c₁,…,c₂₀). The contribution from delay zero alone cancels in each difference. Its interference with all later arms is identical for complete and returned rates because the zero-delay output lies in V. Consequently

      2r(c) − g(c) = −g(c⁻) + 2r(c′).

  Each input contributes between zero and .047‖c′‖² to the delayed joint rate. Thus |r(c)| + |g(c)−r(c)| = max(|g(c)|, |2r(c)−g(c)|) ≤ .939‖c‖². Sum over ports and divide by four for the advantage over guessing. The best all-attempt score is **below 73.5%** even with the return flag. Both bounds extend to mixtures by convexity.

### Resolution and scope

As in the phase calibration, allow absolute errors of 10⁻⁷ per quadrature probability including rounding. Each complex entry costs at most 3 × 10⁻⁷. On the stored data exact powering gives tr(A¹⁶) < .04671¹⁶. The stacked matrix with blocks L₁ to L₂₀ thus has norm below .2162, with error below .00003 by its 440 × 22 entries. Squaring still gives less than .047.

The specific arm vectors used above have computed norms below .016 and errors below 1.5 × 10⁻⁶. This costs less than 5 × 10⁻⁸ per joint probability and 1.5 × 10⁻⁷ per Cₓ. All four |Cₓ| exceed 2.5 × 10⁻⁵ on the deposited numbers, so the circular change costs less than .025 radians. The checks propagate the rate errors before taking ratios.

These conclusions assume the same coherent paths, calibrated phase reference and terminal projection as specified. They exclude interpreting this selected fringe as a rest-price comparison. They leave other internal observables, longer-lived components and other preparations open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.return_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_return_phase" "$p.test_phase_price"
~~~
