# Can one ordinary opening test every radiation line?

**[Can a second material pair recover the signal?](../material_signal/README.md)** After 20,857 counts the second pair can recover a message about the first charge and its electric record. With one reported sign the simulated lower bound on recovery exceeds 97.13% at simultaneous 99% coverage under the stated calibration. Without the sign opposite phases look identical. The lower stays with its own pair. The three recorded birth sites also allow a simulated comparison with an extra report from the third pair.

**[Can two source signs cover the silent address?](ADDRESSES.md)** Reverse the second opening privately and compare one sign at each source. A location silent in one preparation emits in the other. With the same flight process, exact work and fixed charge locations, two perfect signs fix the radiation and relative phases on all four outcomes. Revealing the starting side lets a controller evade both tests.

**Yes, on each active movement record, with exact work conservation and an exact return.** The two source pairs need only their ordinary opening on vacuum. Owners 52 and 56 ask whether undoing the predicted radiation leaves any counts. A perfect comparison would fix the phase response on *every finite occupation*, even for a process leaving extra records. This is a conditional theorem. Finite sensitivity loses this reach.

**On 98,304 simulated trials** with a private stopping count there were **zero** failures in the free process and **3,415** with a work-preserving phase change that keeps all individual line counts unchanged. A second test with timed pulses now detects two quanta being replaced by one. It can still miss a phase affecting three distinct lines. The ordinary test sees that too.

[Design](DESIGN.md) · [Calculation](measure.py) · [Record](result.json) · [Pair inequality](Echo.lean) · [Checks](test_echo.py)

Use the complete Level 1 chart of observer 0, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. All detector outcomes are simulated follow-ups. Only the chart and enrolment are from the archive. Use [c1–c6](../../../SPEC.md), the calibrated [ground and oscillator axes](../quantum_flight/PROOF.md), stationary gradients subtracted and zero magnetic centre. The participants compare continuing c3 and c6 records. No intervention during the tested flight.

## First use the ordinary opening

Use [5–21 and 14–32](../two_returns/README.md) at both orientations. The source later reports the two move bits, in order 00, 10, 01, 11. They have equal probabilities. Vacuum and single-line standards are separate preparations. Keep the stopping count private from the launch and free process. The receiver can decide to stop with the conditional probability for a uniform remaining appointment at each continuing count, from 1 through 262145. The calculation samples the equivalent uniform index independently. During readout the sources remain quiet. No reset is needed.

Use the supplied [receiver before reset](../receiver_first/README.md) on 52–56 to capture the 26 lines into separate meters, advancing each setting to compensate for earlier extractions. The three-block maps are checked in the replay. Use the sharp pilots to predict the translation d for the reported movement word. Turn it by the independent [clock angles](../../row_23/local_threshold/README.md) times the stop count, subtract it on the captured meters and ask whether the entire incident occupation returns, including every required zero. Static phases common to one movement report cancel. Retain 00 as a blank control. Conditional field tests cannot see a phase common to each address or certify coherence *between* addresses. That takes the source sign tests of the receiver experiment.

The exact return probability for a residual displacement b is exp(−‖b‖²) on vacuum and exp(−‖b‖²)(1−|bᵢ|²)² for incident line i. Use |exp(ix)−1| ≤ |x| per line and add the independent pilot discrepancy. At every appointment ‖b‖ ≤ 0.000002016 and the failure probability is at most 3‖b‖² < 1.3·10⁻¹¹. This includes the rounded free clock. It assumes exact capture, axes and subtraction. The accumulated detector drift, losses and shears need the separate [bank calibration](../../row_23/closed_price/README.md).

### A phase that conserves work

On 11 insert the [single sign change](../../row_23/closed_price/README.md) above 4.874646 radiation work units after opening. The sign never changes a population. If p is the weight on or below the cut, the correctly centred return fails with probability 4p(1−p). Include the vacuum, singles 1 to 19 and pairs (1,1), (1,2), (1,3), (2,2). No higher occupation is below the cut. For displacement powers tⱼ = |dⱼ|² the vacuum launch gives independent Poisson weights. On incident i multiply each probability by (mᵢ−tᵢ)²/tᵢ for outcome m. This follows from displacing the creation operator. Use the continuous limit at zero power.

| Incident | Forward failures on 11 | Reverse failures on 11 | Forward control clicks | Reverse control clicks |
| --- | ---: | ---: | ---: | ---: |
| Vacuum | 12.8588% | 10.3903% | 533 | 451 |
| Line 19 | 25.2883% | 28.1954% | 1,096 | 1,152 |
| Line 20 | 3.8744% | 1.0322% | 137 | 46 |

Each last column counts clicks over **16,384 attempts per row**, including all movement words. For these draws the replay calculates the overlap with the rounded target including the full tail, reversing the sign outside the 24 low words. Matched simulated copies share the uniforms for counting. No false click occurred on 00, 10 or 01. A second control on each active address gives a minus sign whenever three or more distinct lines are occupied. Compute p by convolving independent empty/occupied indicators and retaining totals 0 to 2. This failure probability always exceeds 0.0000197 on the 162 active settings. Both control predictions are separated from the free answer even allowing a change in the square root of failure up to √(1.3·10⁻¹¹) from the centring error. The controls are inserted comparisons. Neither is a measured onset of a new interaction.

## Why one vacuum comparison has full reach in the exact limit

1. **The opening illuminates every line.** Let C be the 105 by 27 face boundary matrix, A the diagonal areas and J the signed seam write. On the face cuts take the 26 columns starting at CᵀJ and repeatedly apply CᵀC A⁻¹. Their first 26 coordinates give determinants modulo 331 of **64, 37, 226** for 10, 01, 11 forward and **64, 37, 144** in reverse, using the stored orientations. All area denominators and numerator factors used in inversion are units here. Nonzero residues prove rational rank 26. This operator is the image of the symmetric seam operator C A⁻¹ Cᵀ under Cᵀ. A missing positive eigenline would leave rank at most 25. The calibrated write has a nonzero multiplier on every positive line. Thus the displaced vacuum has strictly positive weight on every finite occupation. This argument fails on 00.
2. **A work comparison fixes the occupation.** Use [the exact separation theorem](../../row_13/radiation_exchange/PROOF.md) on this same chart. Require the process to preserve the reported sharp address and each total work sector, with no unpriced radiation reservoir. Use the same initial apparatus and surrounding record for all inputs on that address. After removing the predicted free rotations in the description, a common isometry sends each word m to itself with an unobserved unit vector vₘ attached. This permits phase changes, a record of the occupation or other degeneracy. The theorem does not follow from equality of mean work.
3. **A successful return compares all those vectors.** If pₘ is the incident probability after displacement, the field projection succeeds with probability ‖Σ pₘ vₘ‖². For any two distinct words a,b its failure is at least pₐ pᵦ ‖vₐ−vᵦ‖²/(pₐ+pᵦ) for positive weights. Here the ideal target uses the same displacement at release with the prescribed rotation. A different pilot amplitude requires an error allowance. [Lean](Echo.lean) checks the inequality and the equality consequence after grouping the absolutely convergent remainder into one vector of norm at most its remaining weight. With zero failure every pair coincides. Linearity and continuity now give the predicted free propagation on arbitrary radiation including a spectator, up to a common surrounding record for this address and age. A perfect mean over a finite set of stops of positive weight is perfect on each. A finite string of passes never establishes exact zero.

This tests the **conditional free channel** on radiation, including phases invisible to a work ledger. It assumes the same channel for the calibrated and tested inputs. A source that transmits a preparation label enabling a different process invalidates the inference.

### Finite precision

Let ε bound the mean failure over private ages separately for each input. The pair inequality bounds the root mean square distance from the vacuum record to record m by √ε √(1/p₀+1/pₘ). Choose the best of the 27 preparations for each m. The largest cost coefficient F then bounds mean loss by min(1,F² ε) for any fixed superposition through two quanta, including a spectator. Indeed the squared difference from using v₀ everywhere is the input-weighted sum of squared vector differences by orthogonality. Average over the same distribution of ages for every preparation. This controls a mean, with no uniform assurance on the worst age.

A **sample requirement** illustrates the limitation. If each of 162 settings passed 2³⁰ independent conditional trials without a miss, a simultaneous 99% upper limit would be 1−(0.01/162)^(1/2³⁰), about 9.03·10⁻⁹. These trials **were not run**. Movement must be independent of the private age, with no missing trials. On 11 forward, vacuum alone gives F above 89,000 and a useless bound. The 26 extra standards reduce F below 362, giving mean loss at most 0.118% with exact centring. Reverse gives at most 1.659%. For the independently measured displacement and rounded clock add √(1.3·10⁻¹¹) to √ε before squaring. This uses the norm distance between the two rank-one projections, bounded by the square root of the ideal centring failure. The respective bounds rise to 0.127% and 1.787%. Additional systematic detector error requires its own budget. On 10 the bound is still vacuous. Neither a three-in-a-million line change nor an unknown far tail is resolved by that budget. No propagation assumption on even higher occupations is made in computing these costs.

## A complementary test without work conservation

In the [two-time experiment](../clocked_impulses/README.md) keep the same blank, delay list, calibrated 26 electric directions X and commanded phases. Let a=1/8 and s=a². In addition to the odd gate use the successful port

    C(X) = [16 exp(s/2) cos(aX) − exp(2s) cos(2aX) − 15 I]
           / [16 exp(s/2) + exp(2s) + 15].

Select the signed kick coherently, including zero, using absolute coefficient weights and recombining at the initial port. Avoid any record of the time alternative. The vacuum cancels. Each positive even number m has amplitude proportional to (16−2ᵐ) aᵐ/√(m!) up to sign, killing four while keeping two. One nonzero cosine pair with a constant cannot kill four. On two distinct lines use the product of two earlier odd gates. The three families have disjoint occupation patterns for different columns and no vacuum. For each, compare early and late with phase given by the **sum** of the intended angles. Exact native rotations act independently on the calibrated lines. The replay sums the squared number amplitudes with their phases through 16. The remainder before normalization is bounded by Σₘ₌₁₇… (4s)ᵐ/m!, below 10⁻³³. The small numerical calibration residual is covered by the stated systematic allowance.

| Family | Columns | Success per attempt | Largest upper dark fraction before systematics |
| --- | ---: | ---: | ---: |
| Single | 26 | 0.680089% | 0.000000080238 |
| Two on one line | 26 | 0.001700% | 0.000000296639 |
| One on each of two lines | 325 | 0.004625% | 0.000000167116 |

Uniform settings and equal success within a family give the mean dark fraction on that family. With [the same hypotheses](../clocked_impulses/README.md) the squared sum of error-column norms is bounded by 4 Σ Kᵢ eᵢ for family sizes Kᵢ and upper dark fractions eᵢ. The vacuum is fixed. Each ideal number word overlaps only its own prepared column. The largest embedding error is u = √(2−2√p) from the smallest conditional weight p. Apply [the composition inequalities](../clocked_impulses/Clock.lean) for at most ten signed terms. The error through 262145 is bounded by 10√(4 Σ Kᵢ eᵢ) + 2u. This holds for any common isometry with the stationary blank and unchanged apparatus assumptions, without a work spectrum assumption.

The aggregated binomial simulation had 37 dark events in 6,709,823,661 successes. Include every failed command in the attempt budget. Invert the conditional binomial lower tail at 0.01/54 on each bank, round upward and add 0.0000005 absolute error to each family maximum. Simultaneous 99% lower retention exceeds **89.87%** on the whole 378-dimensional span including vacuum, at each tested or composed age. This weaker bound covers a larger domain than the earlier single-quantum guarantee. It is conditional on the supplied pulse, clock and noise budgets.

At delay one a substitution of one for exactly two with an external record increases both even families' dark fractions by more than 0.4999999. A sign on exactly two gives twice that increase. Both leave the odd test unchanged. The sign on three distinct occupied lines evades **all** these timed commands, including their high-number tails. These comparisons motivate the ordinary-opening test above.

## Scope and replay

This extends the tested radiative reading on OW04. The controlled sign is an OW23 detector check. The [choice test](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#the-forced-or-chosen-test) still applies to the selected ground convention, free step and apparatus. No freely translating material single or intrinsic running follows. No grade changes.

Divide probabilities by `unit`, and `factor` and `raw_factor` by 1000. Line zero denotes incident vacuum. The blind trial seed is the bank seed plus one. The three columns of each bank follow the table. From the repository root run

    m=model.candidate_laws.reciprocal_seam.openwave.row_04.both_parities
    .venv/bin/python -B -m "$m.measure" --mounted
    .venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_echo"
    (cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/both_parities/Echo.lean)

Omit `--mounted` for the deposited chart. Add `--write` to regenerate.
