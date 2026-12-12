# OW-23 · What do the balancing charges change?

**Independent review supports local Partial for a finite electric form factor. HOLD for filing.** In both balanced experiments, observers recover more of the signal at coarse resolution. Where the response falls through half depends on where the balancing charges sit. The response of the third pair rises again in the finest band. The total over detector outcomes stays at unit strength relative to a point charge with the same returns.

[Design](DESIGN.md) · [Balanced returns](returns.json) · [Comparison](check.json) · [Preparation, signed readings and exterior probes](../spatial_pair/README.md) · [Source code](replay.py) · [Independent reader](check.py)

## The measurement

Use all three strict repairs on the complete Level 1 sphere from release 20261203-electric-seams-v1, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Pair 1/3, 10/11 or 25/66 is the receiver. At their eleventh own record, each pair compares its return to the original blank column, using the ordinary and quarter-turned analyser. All four arrangements of the other two pairs contribute with equal weight. The other pairs also give the [exterior comparison](../spatial_pair/README.md) on separate copies. No retiming or choice of pair enters the band comparison.

With a target charge −e include the actual three +e/3 charges. Subtract a repeat with the whole group absent, keeping the exterior words unchanged. The first bank uses low numbered spare owners and the second uses high numbered ones. Take the signed work of each electric reading against the same 79 voltage profiles as in the first experiment. The replay evolves both preparations. It retains all three detector outcomes in each phase, using the same ideal joint work analyser as the first experiment. These are model probabilities on the archived geometry. The balancing preparations, repeats, longitudinal analyser and choice of bands are supplied. The earlier profile results were known in designing this check.

## Finite implication

For a voltage φ the sharp readings are x = φ(a) − c and y = φ(b) − c, where c is the average voltage on the three compensators. This follows from measured opposite currents and Gauss on the balanced circuit. Each original address has measured weights ½ and ½ and rms extent half an enrolled bond. The weights also follow from the specified strict column. A bank changes c. Adding a constant to all voltages leaves both differences unchanged.

For each band sum the inclusive power I = Σ(x² + y²)/2 and the squared mean S = Σ((x + y)/2)². The [two_site and blank identities](../spatial_pair/Profile.lean) give

    I − S = Σ(φ(a) − φ(b))² / 4
    W_blank = I/2 + (2b − 1)(S − I/2).

Here b is the measured blank probability without weighting by work, separately at each phase. The joint acquisition computes W from the two interfering word amplitudes and their actual field overlaps. The second identity is a prediction from separate signed readings. A private which-end mark sets b to ½. A random sharp placement can match both the mean work and the exterior response but loses the measured interference.

To recover absolute power use each phase's sum T of all three channels and D = 2 W_blank − T. Divide D₀ + iD₁ by (2b₀ − 1) + i(2b₁ − 1) to recover 2S − I. Add T₀ and halve. The denominator has modulus above 0.94 in every coherent setting. The marked settings leave it zero and supply no estimate. The geometrical reference G uses the sharp locations and returns alone. It uses no work data. Divide recovered power by G. Pool by adding powers before division, averaging the four spectator arrangements per receiver.

| Readout | Coarsest | Second | Third | Finest |
| --- | ---: | ---: | ---: | ---: |
| S/G, low addresses | .932616 | .760817 | .529453 | .309888 |
| S/G, high addresses | .939268 | .752578 | .446665 | .287730 |
| Blank share of work, ordinary phase, low | .848002 | .691849 | .519464 | .382249 |
| Blank share of work, ordinary phase, high | .874596 | .715121 | .451788 | .304919 |
| I/G, both banks | 1 | 1 | 1 | 1 |
| (I − S) per voltage profile, both banks | .001302 | .004943 | .009196 | .011265 |

The last row sums the three losses before dividing by the 12, 28, 25 or 14 profiles. This loss survives all 80 choices of voltage zero. For the third pair alone S/G increases from .515 to .580 and from .494 to .545 in the last step. Assigning a single hypothetical return in turn to each of the 80 owners gives 13 nonmonotone pooled responses and 68 that never fall below half. These are changes of circuit, computed as controls. The [degree-centred isolated profile](../spatial_pair/README.md) answers a different question by removing the compensators' work. A universal crossing would be a stronger claim than either test supports.

## Audit and limits

A separate reconstruction predicted both banks' eight pooled powers and eight unturned shares before the balanced acquisition. It then reproduced both receipts. A second reviewer independently verified the isolated profile and its absolute calibration. The balanced reader solves the generalized eigenproblem independently, sums whole bands and checks all 24 coherent and 24 marked settings. The discrepancy of measured and predicted absolute power relative to G is below 2 × 10⁻¹⁰. With G above .01, modulus above .94 and readings rounded to 10⁻¹², a conservative allowance of 10⁻⁶ on displayed ratios covers the signed and intensity rounding using the [amplitude bound](../spatial_pair/README.md#precision-and-replay). This is a numerical check without physical shot error. The tests reject wrong returns, a forgotten mark, a change of gain and redistribution between channels at fixed total.

The [published criterion](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127) asks for variation with scale and its onset. The [M5 precedent](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L189) credits a resolved form factor in part. Here the profile, its independently measured extent, the held upper bands and the coherent control support that limited reading. The [maintainer's answer](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) leaves the status of declared inputs to review. The equal amplitudes and charge dictionary are specified, the enrolled addresses and propagated contrasts are measured. Expect 🚧 conservatively, with ⚠️ possible if this composite response qualifies. No official mark has changed.

There is no additional scale dependence once the measured profile is accounted for. A decisive further experiment needs a separately calibrated incident probe with a transfer strength measured on an identified charged object. Change its resolution without changing the apparatus returns. Predict the transition from a separate size measurement and test it on a second arrangement. A sharp-source response or an independently measured profile explaining the entire change would defeat a claim of additional running.

## Replay

From this directory with the RER Python environment run

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 -B replay.py
python3 -B check.py | diff - check.json
python3 -B -m unittest -v test_balanced
~~~

Use `--archive-only` on the first command without a mounted release. The last two commands use the receipts alone. Follow the [source replay](../spatial_pair/README.md#precision-and-replay) for the Collider exporter, original readings and Lean checks.
