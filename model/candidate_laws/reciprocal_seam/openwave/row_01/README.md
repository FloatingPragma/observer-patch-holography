# Row 1 · Quantized electric charge

The OpenWave test asks for integer topological electric charge and an obstruction to separating one unit into two half-charged excitations. A receiver can distinguish the two charges of the registered weak doublet. Showing that a spatially separated daughter must carry an allowed charge requires a measurement or a theorem covering that daughter. [OpenWave criteria](https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad/MODELS.md#simplest-test-per-criterion) · [Maintainer review](https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad/openwave/xperiments/m10_oph/research/findings/m10_2_maintainer_review.md)

## What the charge measurements establish

The chart-corrected weak Z instrument distinguishes the upper and lower components. In the five-level code their charges are respectively 0 and −1 in units of the chosen charge reference. An added coherent phase comparator reads the signed response to twelve port operations. Its two calibrators were a reunited Level 2 singlet assigned −1 and a Level 3 upper reference assigned zero. On separate repetitions of the Level 13 candidate preparations it measured −1.004 [−1.052, −0.959] and −0.005 [−0.040, +0.032], with simultaneous 95% intervals. These are code-charge measurements on those preparations. The native weak-pair probabilities by themselves are insensitive to an additive shift of both weak charges, since a common unitary phase cancels in the pair effects. The phase comparator uses a separate coherent reference to resolve that ambiguity on its code. [Charge calibration and measurements](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/tests/particle-search/candidate-charge-spin-20261202.json)

In the Level 202 radius-3,000 core we verified each receiving copy and its original partner's measurement. For the 53 idle, chart-corrected Z/Z comparisons at distinct third stations, the receiver read the charged component 24 times and its original partner read it 29 times. Every trial gave one −1 and one zero. In an ideal singlet each marginal charge expectation is −½ while the two separated projective readings always sum to −1. This is an exact consequence on the two-component code. The native apparatus admits other joint outcomes under a relative drive. In 1,270 single-port Z/Z comparisons it recorded 28 lower/lower and 25 upper/upper pairs. A drive acts on the stock; this control tests sensitivity of the recorded correlation. [Safe-zone counts](results.json)

## Does the measured winding identify the charge?

Starting on the same formation seam, we followed the two opposing native face circuits and all three circuits at the receiving station. Each step tests agreement of the observers' signed receipts and reciprocal ports. Among 24,723 receiver-Z comparisons with all three stations inside the core, 24,694 had all five face walks inside. At 269 negatively labelled arrivals the forming seam had a nonzero incident face sum while all three receiving face sums were zero.

All 53 idle Z/Z comparisons also had complete walks. At 52 formations only the shared edge was marked on the two incident faces. The faces had opposite unit sums and every edge on their common exterior read zero. Ten distinct ordered five-face signatures each occurred with both values of the receiver charge, covering 43 of the 53 trials. Those five measured circulations do not determine which receiver reads −1. This exclusion concerns the signed strict-seam increment; it leaves other observer-defined fluxes and extended contours to be tested.

## One isolated pair, surveyed on the entire sphere

On the complete 80-observer sphere we prepared a single double–vacancy contrast at 14–17, with one load at every other station. Observer 14 delivered one member of the formed weak pair to 15. Observer 17 retained the other. We chose the appointment for its distinct receiving station and two Z analyzers before inspecting either charge outcome. The instrument uses the registered charge assignment for the corrected Z pointer. With the drive parked, observer 15 recorded −1 and observer 17 recorded 0. The sending station held the matching copies.

The stations checked both ends of all 120 seams. The only nonzero signed increment was on 14–17. An enclosing circuit of 15 edges around all three stations read zero on every edge. Reversing the two initial loads reversed the formation mark and preserved both idle charge readings. Since every edge outside the formation seam read zero, every loop avoiding that edge has zero signed circulation on these preparations.

With the preparation held fixed, we ran the full registered menu of 157 drive settings, including idle. In each orientation the receiver and partner recorded (−1, 0) at 117 settings and (−1, −1) at 40. Trial 26 already distinguishes the second case from idle. All signed seam receipts and all 80 completed sharp journals were identical across settings within each orientation. These are counts over drive settings with matched detector draws, not frequency estimates for free charges. A drive changes the joint weak measurement. It supplies neither a charge measurement of the driving apparatus nor a charge-conservation test for the combined system.

This closes a specific proposed identification. The complete signed seam increments cannot fix the pair's measured charge outcomes over this menu, and their exterior circulation gives zero even for an idle pair whose separated component readings sum to −1. A charge-sensitive enclosing measurement would test a different invariant. The weak pair also supplies no fractional colour endpoint for row 12. [Named readings and full-sphere survey](isolated_pair.json) · [Executable](isolated_pair.py)

## The theorem route

The OPH gauge theorem gives integer charge for every colour-singlet representation when the maximal faithful image is the specified quotient by ℤ₆ and the unbroken electromagnetic generator is $Q=T_3+Y$. Under those premises, identifying every independently separable colour-singlet daughter with such a representation rules out charge −½ on one daughter. To apply this inference to a v3 topological excitation, the measured enclosing invariant must give the same electric charge and carry through its allowed deformations and separations. The five-contour comparison above fails that identification for this reader. [Conditional charge quantization](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L863)

An independent local test could start with one electrically calibrated unit, split its support under the admitted dynamics, and enclose each outgoing region separately. With a calibrated electromagnetic 2π action and a coherent reference arm, an integer charge gives return phase +1 and a half charge gives −1. A deliberately half-charged reference tests the reader’s sensitivity. A comparison of the two enclosed phases and the total, repeated under deformations, can distinguish genuine regional charges from two expectations of −½ on one delocalized unit. Full credit requires covering the allowed split channel or proving an invariant on its domain. Row 1 is unresolved on Reciprocal Seam v3.

## Reproduction

With Python 3.11 or later and NumPy, run the following command from this directory. The replay checks the public digests of the material rows, oriented graph, reciprocal slots, native keys and reporting mask. The input receipt can be supplied with `--receipt`. [Run register](https://floatingpragma.ai/experiments/lss202-data.html#reciprocal-seam-v3)

~~~sh
python3 -B charge_contours.py /path/to/level202-r3000/material --verify
~~~

From the RER root, reproduce the isolated pair with `python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.isolated_pair --verify`. The replay rebuilds the authenticated calibration table or accepts the registered binary via `--table`.
