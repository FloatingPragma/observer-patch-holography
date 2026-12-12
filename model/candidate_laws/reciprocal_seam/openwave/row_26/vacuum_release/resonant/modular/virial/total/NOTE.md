# A stationary energy change insensitive to field dressing

**The five observers can change their measured work by 0.00835461 while cancelling every first-order change in that contrast due to the Gaussian field overlap on each contact.** A second preparation changes the overlap response with zero work. This separates two contributions to the stress test. Both are predictions on the opening, with an independent check using the recorded optical returns.

Use the [five owners and their two local kicks](../../README.md), histories and preparations of the [two echoes](../../LIGHT.md). The observers are 0, 256, 512, 768 and 1024 on the fully enrolled Level 4 release 20261203-electric-seams-v1, seed 2026120113. The replay checks the archive and manifest, SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a for the latter. The opening, clock and exposure schedule are supplied. Results are simulated means.

## Which variation is weighed?

On the ten words, compare a real stationary mixture to the uniform reference. Take either of the two [polynomial preparations](../../LIGHT.md#why-one-weak-field-can-miss-the-source), or the high and low collective pair of the [stationarity comparison](../NOTE.md). In each contrast the probabilities of all ten words agree. Each density commutes with the reduced material generator. Every chosen word has the same fixed minimum field and c5 vacuum in the two signs of a comparison.

1. **Direct field and support terms.** An operation preserving the word sectors has zero expectation contrast. Its compression is diagonal since the ten words differ in material records. This holds for every weighted electric energy, every weighted vacuum contribution with finite expectation and every support cost preserving the sectors on the stated input. It even applies to a derivative of such costs taken separately in each sector. Neither equal costs across sectors nor a cancellation between electric and magnetic contributions is required. The supports must have the same conditional preparation in both trials.
2. **Time variations at fixed dressing.** In the [release](../../../RELEASE.md) at zero material exposure, differentiate the product of free field steps and material gates. Conjugating by the unperturbed product, every differentiated gate gives one insertion. Each free step acts on the ten dressed vectors by the same phase. A weighted field insertion preserves sectors and drops out by step 1. Material insertions add as in the [contact calculation](../../stress/README.md). For a total change of exposure $w_e$ the response is $w_e E_e$, where $E_e=-(x_{e1}+x_{e4})/2$ in the two measured transfer contrasts. Load, outward and inactive terms cancel. This is the time variation of the combined opening action in exposure units.
3. **Changing the dressing itself.** In a family of openings with the same charge assignments let the logarithm of the unit-transfer vacuum overlap change at rate $k_e$. A centered Gaussian gives the four-unit rate $16k_e$ for its log overlap. This follows by replacing the displacement $d_e$ by $4d_e$ in $\exp(-\|d_e\|^2/2)$, including when the quadratic form varies. Infinitesimal phase changes drop out at real coherences and real opening transfers. With the unit exposure coefficient also changing at rate $w_e$, the combined first variation of the dressed material generator plus sector-preserving field and support costs is

$$
 \sum_e w_e E_e - \tfrac12\sum_e k_e Z_e,\qquad Z_e=x_{e1}+16x_{e4}.
$$

In step 3 hold the preparation probabilities fixed. This is a first-order expectation on the family of prepared subspaces. For a differentiable spectral branch with fixed populations it is the Feynman–Hellmann derivative, since commutators with the generator vanish in stationary expectations. For degeneracies take the trace on a block carrying equal populations. The polynomial mixtures are scalar there. No spectral gap of the full field evolution is assumed. [Lean](Response.lean) checks the algebra including changes of frame. The physical identification of the two derivatives with a proper metric variation would require an independent clock and strain correspondence.

## Three comparisons

Each of the five contacts gives the same two coefficients by rotation. The [survey](survey.py) also perturbs each log overlap separately by ±0.00001 with a phase perturbation and ten different diagonal costs. The symmetric differences agree with the predictions within 0.00000001. These perturbations check sensitivity of the calculation. They are not additional physical clock calibrations.

* The [collective pair](../NOTE.md) gives total work 0.19241713 and coefficient 0.32188036 per contact multiplying $k_e$.
* At fixed work the coefficient is −0.01329561.
* For the contrast invisible to weak light, each $Z_e$ vanishes exactly by the trace and rotation identities of the polynomial construction. Each $E_e$ is 0.00167092. Thus changes of the Gaussian norm alone, with any spatial dependence, cannot alter the work contrast to first order. The exposure response survives. A spatial variation entering only through these norms, phases or diagonal terms has zero first variation in this contrast.

[Predictions](gradients.json) · [Independent check](test_total_response.py). The check recomputes the two coefficients from signed magnetic means at the two launch strengths on every contact for the two polynomial comparisons. The existing transfer tolerance of 0.000001 per component gives 0.000001 on $E_e$ and 0.0000085 on the coefficient of $k_e$. These are comparisons of rounded simulated means with no finite sampling allowance. The exact zero follows from the polynomial identity.

A strain that changes a real exchange strength separately from the Gaussian overlap, a phase-sensitive support, or a change of enrollment lies outside the cancellation. The unperturbed protocol alone cannot exclude those responses. Continued exchange can also change the field sectors. This result establishes a source derivative for a specified class of variations. The proper normalization, conservation of the complete stress and exterior gravitational response remain open.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.virial.total
python -B -m "$m.survey"
python -B -m pytest -q "${m//.//}/test_total_response.py"
f="$PWD/${m//.//}/Response.lean"
(cd Lean && lake env lean -DwarningAsError=true "$f")
~~~
