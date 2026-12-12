# A source switch and a released probe

**OW-26 · Local Partial · Expected 🚧 · Research only.** In the regular Reciprocal Seam chart, doubling the distance from a neutral source leaves about a quarter of the inward change in a probe's initial acceleration. Both preparations have positive measured tag recoil after averaging. The signal depends on which exchange the source owners operate. Their total opening work and tag recoil alone cannot predict it.

**Same work contrast in three experiments.** Compare the [history, shell and pulse](cold/region/NOTE.md) with the [whole-body release](cold/source/body/NOTE.md).

**Do the readings give one metric?** A [charge kick](cold/source/NOTE.md) predicts the changing magnetic signal in a stationary family. At equal mean work the kick can differ. A [broad release](cold/NOTE.md) and its work gradient give opposite signs. A [stationary source comparison](clock_pair/shield/band/NOTE.md) retains the preparation dependence. [Pooled fluxes](cold/dual/NOTE.md) predict a positive shell coefficient. A [rotated rate and free pulse](cold/ticks/NOTE.md) test its interpretation.

**Two markers with no phase correction.** A local [path identity](clock_pair/shield/PROOF.md) cancels the isolated price difference. The [paired test](clock_pair/shield/NOTE.md) gives opposite signs at identical work, recoil and source response. An [independent colour meter](clock_pair/NOTE.md) reads a phase that accumulates with renewal.

**Release every member.** The [four-ring calibration](groups/SCANS.md) weighs all four mobile stocks. The [28 releases](groups/NOTE.md) show an inward change and its reversal at equal inertia. Holding the receiver fixed, [two centred sources](groups/MATCHED.md) agree on inertia and work yet differ in their distant response. The [single opening](groups/impulse/NOTE.md) removes the repeated source correction and tests the sum over arrival times. On the earlier tag, [directional recoil](optical_recoil/NOTE.md) predicts the acceleration but differs from the direction dependence of light.

## What the observers compare

The source owners change the relative sign of two alternatives for where their tag sits. The counts of each stock stay fixed. How often the middle exchange returns odd tells them the change in opening work. On separate copies they kick the tag and read how readily it moves. The receiver owners do their own kick test, set the packet at rest and then count all six landing positions. Their comparison asks how much faster the mean starts moving toward the source when its owners raise the work. No observer needs to know which alternative occurred before the landing.

The source switch changes the field that arrives at the receiver. Two possible hops to a common landing can reinforce or weaken each other. The leading change shared by opposite corners cancels in the mean displacement. The *difference* across the receiver survives. Summing the arriving signal over the same smooth schedule for all receivers gives an inverse-distance term in the visibility. Its spatial difference gives an inward inverse square after averaging the source orientations.

## Prediction before using the range data

With $N$ pointing from source to receiver and $R$ in face pitches, the linear prediction is

$$
\left.\frac{\partial_\epsilon\Delta\ddot X}{\Delta E_A}\right|_{0}
 =-\frac{F_2 q^2p^2\pi K^2}{128 c}\frac{N}{R^2}+o(R^{-2}).
$$

The exposure rate $\epsilon$ is per paired field comparison. The dots refer to the receiver's release hand. The work gap $\Delta E_A$ comes from source parity. The two-hop return $F_2$, writes $q=4$ and $|p|=3$, optical speed $c$ and covariance scale $K$ fix the coefficient at **0.0000351298** in those units. The apparatus supplies the regular chart, clock pairing, vacuum preparation and sustained drive. This number is specific to the apparatus.

| Check | Result | Scope |
|---|---|---|
| [Two pairs on the complete Level 4 sphere](pair/NOTE.md) | Owners 218 and 241 first see a change from 54 and 60 at comparison 8. The sign switches between 13 and 14. | Native causal response to one impulse. |
| [Front integral](continuum/NOTE.md) and [large-chart derivation](ASYMPTOTIC.md) | The longitudinal phase removes an early signal. The remaining front fixes the sign and factor 1/128. | Weak-rate limit first, then increasing regular regions. |
| [Landing replay](release/NOTE.md) and [independent rest calibration](RECOIL.md) | At 334 and 392 comparisons the far to near ratios are 0.25073 and 0.25082. All 14 stopped-probe slopes agree within 0.44% of the leading term. | Simulated means on a regular chart. The discrepancy measures agreement with the formula, without a statistical confidence claim. |
| [Four source owners](source/NOTE.md) | Two work increments have ratio 2, as do the inward responses. The increments of inverse tag mobility have ratio 15/7. Moving the change to the parked contacts can give **zero** response at matched opening work and recoil. | The reading is sensitive to the driven contact. |

[Release.lean](continuum/Release.lean) and [Source.lean](source/Source.lean) check scalar steps. The asymptotic and recoil arguments are mathematical derivations with executable checks. The complete limiting argument has not been formalized in Lean. The [finite exposure bound](ASYMPTOTIC.md#7-finite-nonzero-exposure) specifies a positive-rate sequence. Fixed intensity, long-lived free fall and a whole-body inertial calibration remain unestablished.

## Two ways to test universality

* [Open all three internal contacts](all_contacts/NOTE.md). The bare response from the outer pair reverses with the release time. One measured phase correction makes [all 15 comparisons](all_contacts/NUMERICS.md) inward. The finite discrepancy reaches 24.6% at 32 pitches. A [partner control](all_contacts/test_partner.py) matches all nine opening work readings and the same red tag’s recoil. Only one preparation writes charge in the changing exchange.
* [Change the released tag](probes/NOTE.md). At 32 pitches one tag responds 8.47 times as strongly as the other. Even for the same tag, two sign preparations with identical work at every kick reverse the acceleration contrast. These are releases relative to parked companions. They exclude a common mass law for this reader and leave whole-body motion undecided.

The [two calibrated comparisons required on the five-owner rim](../resonant/modular/calibration/NOTE.md) address the independent Einstein route.

## What earns credit

The [published test](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion) asks for attraction between masses and the unfitted strength. The [maintainer's answer](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) permits a checked implication from records. A direct reading of an arbitrarily small pull is unnecessary if that implication closes.

Independent readings of this experiment agree on local credit for the sign and radial form. One assessment would consider ⚠️ by analogy with the form-only credit for M4. The conservative forecast is 🚧. Recoil of a tag among holders does not determine the mass of the whole body, and the matched control separates even that recoil from the active signal. To infer a gravitational strength, establish which independently weighed change predicts the response across contact choices and probe species, with the same physical range and time calibration. The [entropy and stress argument](../resonant/modular/README.md) offers a separate route if its regional identifications can be proved. Neither inference can import its missing premise from the other.
