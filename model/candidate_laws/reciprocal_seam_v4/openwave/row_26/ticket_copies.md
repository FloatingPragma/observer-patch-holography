# How many independent contact readings fit on one launch?

**At most four short readings, or two complete time reports, can be independent on the correlated reference** if each keeps its calibrated response on every input of the five holders. Even with arbitrary scheduling, this is too few to explain the [return cost](return_cost.md) by counting additional independent copies of the [regional survey](contact_tensor.md).

[Native and arithmetic checks](test_ticket_copies.py) · [First visit](contact_clock.md) · [Outer mass](outer_mass.md)

## 2a · Check independence on a single trial

Use the same prepared Level 4 path 291–290–481–483–480, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. All five colours can vary, with fixed charge and exterior. These are supplied follow-ups. Use the time instrument of [contact words](contact_words.md) in any of the eight regional slots. A live ticket selects a slot and basis. A skip is deterministic. Retain the whole schedule and compute entropies conditional on it.

A short answer reports the leader's original colour x and whether the leader changed. A complete answer resolves the two ways to stay. On the **reference R**, each short table has probabilities 1/9 and 2/9 per colour. Independence means the joint table is the product **at R for the fixed schedule**. This suffices to add entropy slopes even if a changed trial is correlated, since the logarithm of the reference probability is then a sum. Require each marginal to retain its calibrated effects on all inputs conditional on the schedule. The apparatus may otherwise use arbitrary adaptive operations and independent ancillas. The schedule is chosen independently of the launch.

**Control.** In the first A visit let 290 and 483 lead, in a shared basis. The native joint table factors at R. Admix the [random odd pair](contact_clock.md#varying-the-source-and-testing-the-clock) without a label. The joint short slope is ln(2)/30. With 291 and 481 leading instead, both individual tables at R agree with the first experiment, yet the probability of two changes with both original colours 1 differs from 1/81 by more than .00069. The joint slope misses the sum by more than .00001 nats. Marginal checks alone would miss this. The two orientations are comparison settings with the same single-contact entropy formula.

### Count using only the answer effects

A leader colour is a sharp projector. So is the event that **both** finish with that colour. Pulling through the prescribed turns preserves sharpness and rank. A joint measurement refining a sharp projector has every answer supported either inside it or in its kernel. Indeed each positive answer effect is bounded by the corresponding projector or its complement. Hence the joint cells of all sharp questions are orthogonal subspaces. This argument also applies when the readouts occur at different times on a single input, by pulling the whole procedure back to a measurement on that input.

* For m short readings there must be 3ᵐ nonempty leader cells. Within each, the conditional change probability of the first leader must be 1/3 by independence. The first change effect is half a projector and commutes with all the leader cells, as a sum of joint effects. Its restriction to a one-dimensional cell would give 0 or 1/2. Thus 2·3ᵐ ≤ 243 and m ≤ 4.
* For complete reports retain x and agreement or disagreement. This gives six sharp categories per ticket. The first ticket's fixed x and agreement has rank 27. All 6ᵐ⁻¹ combinations of the other tickets must occur inside that space, so m ≤ 2. The two simultaneous reports above attain two.

Neither argument needs an asserted bound on the size of the detector memory. Verifying a sharp question only requires testing its deterministic predictions on a complete basis adapted to that question. Positivity then fixes the effect. For the short change effect one also requires its actual calibration, including on superpositions, or the specified contact construction.

### A finite test using only six leaders

In a proposed six-reading schedule, ask for the 729 leader frequencies p on R. Let d=243. For each reader i separately use d uniformly sampled orthogonal calibration words adapted to its ideal leader projectors, undoing prescribed analyser turns in preparation. Record its mean wrong-colour rate eᵢ. With a=354/640 from the [blank calibration](blank_gain.md), one must have

    1 − 2 Σ eᵢ ≤ (1/3 + TV(p, uniform))/a.

Indeed let Mᵤ be the joint leader effects and Fᵢₓ their marginals. Every distinct pair of strings differs somewhere, and traces of products of positive effects are nonnegative. Thus

    d − Σ tr(Mᵤ²) ≤ Σᵢ [d − Σₓ tr(Fᵢₓ²)] ≤ 2d Σ eᵢ.

The second inequality expands the squared distance from the ideal leader projectors. Put qᵤ=tr(Mᵤ)/d. Then pᵤ≥a qᵤ and tr(Mᵤ²)/d≤qᵤ min(1,d qᵤ). Above c=1/(729a) the excess of this last bound over dc qᵤ is at most qᵤ−c, and below c there is no positive excess. Summing gives the displayed test. If TV is at most .01, **at least one** calibrated reader errs more than .0316 of the time. Use probability bounds including sampling uncertainty.

## 2b · Compare the normalization

On the random odd pair, every live short report has the same entropy slope ln(2)/60, **even conditional on its basis**. Its pair odd rate is 2/5 and change probability 7/20 instead of 1/3. The preparation commutes with every turn and common colour rotation. Thus a common multiplier k of the original survey slopes requires mean live count k times the original live fraction. This also tests different prescribed lotteries if the multiplier must transfer to this held preparation. For literal repeated lotteries it follows from the schedule alone.

| Outer setting | Live fraction | k, independent short answers | k, independent complete reports |
|---|---:|---:|---:|
| Rest | 190/600 | ≤ 12.632 | ≤ 6.316 |
| Either moving setting | 1345/2400 | ≤ 7.138 | ≤ 3.569 |

Under the [positive closed action and timing hypotheses](return_cost.md), z≥3/4 requires k≥(3/4)(59/384)·40π/ln(2)>20.8913. Even allowing five live reports from leader colours alone fails at rest. This excludes counting independent instances of the same measurement on one guide as the missing factor. Supplying independent launches multiplies both total entropy and additive source action if both belong to the enlarged comparison.

A correlated record can have its own entropy response. Even exact agreement of slopes would not prove independence, since the derivative of the correlations can vanish at one reference. Altered marginals, additional physical degrees of freedom, other entropy definitions, and changes to the clock or energy identification require their own comparison. The result fixes no proper area or duration.

## Can a correlated record reach the required multiplier?

**Yes for the short slope, at the price of losing stationarity of the full record.** Retain one slot, basis and ticket lottery exactly as above. On a live ticket the leader reads x once. Give the same isolated terminal pair n successive half exchanges. At each stop both report whether they hold the **original** x. This is a supplied analyser with intermediate records. It changes the experiment after the first stop and does not describe n undisturbed visits of the five holders.

Agreement persists. On mismatch, after either previous location of x its next location is a fresh fair bit. The [test](test_ticket_copies.py) checks this on both entire mismatch subspaces in every basis. Thus each report separately has the complete original marginal on every input. Correlations retain the same x and the same agreement event throughout.

Write q for the mismatch probability conditional on x, equal to 2/3 at R. With N=2ⁿ, the full conditional table has one answer of probability 1−q and N of probability q/N. The short table merges the all-unchanged mismatch word with agreement. At R the two entropy derivatives per unit q are

    full      (n−1) ln 2,
    short     (1−1/N) ln(1+N/2).

The original short derivative is ln(2)/2. Variations in the probabilities of x contribute zero at R because x is uniform and every conditional table has the same entropy. Thus these factors apply to **all first variations at R** with this analyser, slot by slot. They need not scale finite entropy differences. On the held odd pair q increases by 1/30, so the full slope for n=11 already exceeds .23 nats per live ticket.

The short multiplier is 19.99304939 at eleven stops and 21.99603710 at twelve. Choosing twelve with probability .44848 and eleven otherwise, retaining the choice, matches the **lower-bound** multiplier at z=3/4 within .00001. This setting was chosen from the target. The extra entropy comes from the supplied detector's additional random exchange outcomes. Such a match cannot independently calibrate the source energy. In particular the extra exchanges cannot be assumed to cost zero if they are included in the physical source.

### A converse for arbitrary correlations with the same complete marginals

For a fixed slot, basis and known schedule suppose every answer retains the complete original measurement on all inputs. Allow any joint implementation. Require the full entropy to have zero slope toward an aligned input with definite x and agreement at that slot. This is a **separate test**. One can undo any prescribed analyser in preparing that input. It need not be stationary under the free guide.

The shared sharp leader and agreement events must coincide in every report. At R each full string has probability at most 1/9 by a single marginal. For each x its agreement string has exactly 1/9. The entropy derivative toward the aligned input is therefore ln 9 minus the full entropy at R. Vanishing requires exactly nine populated strings of probability 1/9. Since R is faithful, the other strings are impossible on every input. Each x leaves two mismatch strings, necessarily complementary to preserve each marginal. Their individual effects are fixed by one marginal.

If a mismatch string has all leaders unchanged, the short record merges it with agreement and gives the original conditional slope for this x. Otherwise all three strings remain distinct and the conditional slope vanishes. In particular on the held odd pair, where x stays uniform and q rises equally for each x, the short gain is at most the original one, for **any** number of repetitions. This excludes the large multiplier under per-setting full stationarity with that aligned variation admitted. It does not exclude a different joint record, stationarity only after averaging settings, or a physical fixed-volume constraint that disallows the variation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_ticket_copies"
~~~
