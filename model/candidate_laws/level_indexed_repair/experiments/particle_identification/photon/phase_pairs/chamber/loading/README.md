# Can the loader imitate a phase carried by the flight?

**Yes. A chamber can put all of the population on the intended side of its detector and still imitate the proposed work signal on a different radial bond.** Two mounted controls both gave signed grating work between **73.635 and 73.645**. In each, the coherence between the intended bins 31 and 32 was exactly zero by preparation. A second pair of population readings identified where the signal came from. [Plan](PLAN.md) · [Six native exposures](books.json.gz)

## What the detector resolves

Use the calibrated radial population meter on the bounded Level 202 carrier. Write \(P_k\) for the measured population in zero-based bins \(k,k+1,\dots\). The existing cut \(P_{32}\) separates the optical standards’ bins 31 and 32. Apply the same population measurement at cuts 31 and 33 as well. The fraction outside the two target bins is \(L=1-P_{31}+P_{33}\). Measure at loading on independent copies. A second reading at chamber dwell \(1/32768\) tests sensitivity to motion. For arbitrary normalized input, any one of these cut probabilities can change by at most \(1/256\) in that hold: the commutator of its projector with the chamber Hamiltonian has norm 128, the magnitude of the single crossing hopping. Use the zero-dwell readings or include this correction. [Earlier population operator](../../../../../energy_closure/acquire.py#L57)

| Mounted preparation | \(P_{31},P_{32},P_{33}\) at loading | Signed work at +8 minus −8 |
|---|---|---:|
| One bin, 30 or 31 | (0,0,0) or (1,0,0) | 0 within 0.00467 |
| One bin, 32 or 33 | (1,1,0) or (1,1,1) | 0 within 0.00467 |
| Left, 10% at 30 and 90% at 31 | (0.9,0,0) | 73.635 to 73.645 |
| Right, 90% at 32 and 10% at 33 | (1,1,0.1) | 73.635 to 73.645 |

The last two cases put the second occupied bin a quarter turn ahead of the first. In the grating convention each has \(\operatorname{Im}(\overline{\psi_j}\psi_{j+1})=+0.3\) on bond 30–31 or 32–33, respectively. They have the same work reading as an equal incoherent mixture of the two cases. The probabilities in the table give the preparations; the decoded zero-dwell readings agree within half a converter unit. Each exposure used 197,734 paid transfers. Ada and Bea decoded all ten words independently by their respective credits 21,709 and 44,202. These are chamber standards. The three-mouth aperture did not load any of them. [Acquisition](measure.py) · [Independent scoring](check_loading.py)

## A quantitative test for the aperture-to-bin converter

On fresh copies keep both mouths and the converter installed. Admit only the left route or only the right route, in turn. With all trials counted, measure the transmission and the wrong-side fraction **among admissions**: \(e=P_{32}\) for left and \(e=1-P_{32}\) for right. Use the route weights of the admitted pair trials. The classical alternative is an incoherent mixture of exactly these calibration channels. Those channels may themselves make coherent radial superpositions. Keep their response independent of the choice between single and pair tests or measure a bound on its change.

Let \(c=\rho_{31,32}\) on a normalized admitted trial, tracing any common component index. Positivity gives \(|c|\le\sqrt{p_{31}p_{32}}\le\sqrt{e(1-e)}\), where lower-case \(p_j\) is the population of bin \(j\). The second inequality uses the fact that the intended and wrong bins lie on opposite sides of the cut, even with population elsewhere. Averaging and applying Cauchy–Schwarz gives \(|c_{\rm mix}|\le\sqrt{\epsilon(1-\epsilon)}\) at mean wrong-side rate \(\epsilon\). This bound is sharp for two-bin inputs with opposite populations and equal coherence phase.

The [two-component prediction](../README.md) requires \(|\operatorname{Im}c|\ge 1/(2\sqrt3)\) on at least one of the three properly normalized mouth pairs. A classical loader that matches this **target-bond** reading therefore needs at least \((1-\sqrt{2/3})/2=9.17517\%\) wrong-side admissions on that pair. Calibrate all three pairs and compare the upper uncertainty on each error with the lower uncertainty on the actual contrast. The threshold concerns a future test with the same pairwise loader. A receiver that recognises the calibration setting can choose another response.

**The grating-work meter sees every bond.** For its all-bond coherence \(Z=\sum_j\rho_{j,j+1}\), the two boundary bonds together obey \(|\rho_{30,31}|+|\rho_{32,33}|\le\sqrt{L(1-L)}\) by positivity and Cauchy–Schwarz. Bonds wholly outside the pair contribute at most \(L\) by the arithmetic–geometric mean inequality. Hence the routed mixture satisfies
\[
|\operatorname{Im}Z|\le\sqrt{\epsilon(1-\epsilon)}+\sqrt{L(1-L)}+L ,
\]
with \(L\) the mean external population on those admissions. For example, independently established upper bounds of **4% wrong side and 0.5% outside** give a ceiling below 0.272, beneath \(1/(2\sqrt3)\). The new spill controls show why cut 32 alone does not suffice for work. For the **finite-dwell optical word**, other bins can have different gains. Certify the target-bin projection and its losses or calibrate and bound the exterior optical response separately.

A previously tested receiver already implements a competing mechanism. Observer 2937 reported the incoming door to 2766 using a timed payment. The report selected the sign of a grating applied to a preloaded wave. At 2935 the first held cut-32 words were 7,922,432 and 7,922,967. Holding the funding appointment fixed made all the spatial words agree, including for a direct local fill. That direction-to-work comparison supplies a real receiver control. The remaining experiment is the wrong-side and exterior assay on *the transduced aperture preparations themselves*, with fixed transmission, a checked source incidence and independent phase settings. [Directional receiver and its controls](../../../../energy/flight/direction/README.md)

Run `python3 -I -S -B check_loading.py` to score the archived readings and bounds. Run `python3 -I -B measure.py` for fresh propagation, funding and native replay.
