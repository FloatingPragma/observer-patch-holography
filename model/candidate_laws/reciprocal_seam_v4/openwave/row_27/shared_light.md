# Can two receivers recognize one pulse without a mirror?

**Yes on the first live loop.** G can send one previously undisclosed sign to H and I. They can separately recover it from different ports. They can also check whether a particular pair of records carries the same fluctuating electric sample, even against unrelated launches with the same sign. No reflector, intermediate report or moving charge is required. This is a finite field comparison on the nine-holder range registration. Its identification as freely travelling physical light remains open.

[Receipt](shared_light.json) · [Calculation](shared_light.py) · [Tests](test_shared_light.py) · [Field and port calibration](fork_light.md)

## 1 · Same registration

Use the [nine-holder registration](fork_light.md) on `20261203-electric-seams-v1`, Level 202 radius 3,000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [60 local records](fork_light.json) fix the incidences. The measurements below are simulated follow-ups with held matter, fixed charge and central sector. Subtract the fixed longitudinal background. Use the [retained field construction](../../../reciprocal_seam/SPEC.md#declared-construction), including the declared face chart, h=1/3, one step per continuing write and matched starts.

* Sender G **1549354373** acts on port 3. It adds σε(F−C) to face flux, with σ a private fair sign and ε>0. F is the merged face of weight 16 and C the central hexagon of unit weight. This supplied displacement conserves total flux.
* H **1549354375** reads ports 8 and 2 facing 1549354372 and 1549354374. I **1549354418** reads port 8 facing 1549354419. These three receiving seams are distinct. None touches G.

## 2a · A single trial and a held prediction

Read together at the first continuing write. If U denotes the third face at H, the electric apertures are H8=U−C, H2=F−U and I8=C−F in potential units. No exterior completion is needed. The first potential shift is h times each applied flux divided by its face weight. Separate the signed responses by subtracting opposite launch means and dividing by 2ε.

| Sender and port | H8 | H2 | I8 |
|---|---:|---:|---:|
| G3 | 1/3 | 1/48 | −17/48 |
| P0 on 1549354416 | 1/3 | 0 | −1/3 |
| G10 toward D | 0 | 0 | 0 |

H guesses σ from the sign of H8, I from minus the sign of I8. Both report before G reveals its choice. Retain misses and wrong signs. H8 alone would also accept the comparison pulse from P. The held H2 changes by 1/48. An absolute error below 1/96 in this normalized mean resolves the alternatives with known equal launch amplitude. The D bridge cannot launch a transverse signal.

First calibrate h and d=1/weight(F) from H8 and H2/H8 in the G row, using the unit hexagon and known pulse scale. Reserve both I readings. On fresh trials with no earlier readout use the registered face step again. The principal incidence block from [the original aperture](fork_light.md) has diagonal 40,6 and off-diagonal −3. Thus

    I8(1) = −h(1+d) = −17/48,
    I8(2) = −2h(1+d) + h³(40d²+6d+6) = −403/864.

The ratio 403/306 cancels a fixed I gain and the pulse amplitude. These are responses of the same linear device, using separate copies for the two times.

## A joint check stronger than two similar means

The three equal-time electric readings commute. On **every matched sample**, including fluctuations,

    H8 + H2 + I8 = 0.

This follows by adding the signed apertures. Independently, sum the outward electric changes at H, G and I. The two internal seams cancel, I has no third active seam and the D bridge carries zero change by leaf removal. The same identity follows from charge conservation. It holds on blanks too. It checks a shared sample, while the unrevealed sign and the P control test the sender. Identical means alone do neither.

For example, suppose blank calibrations give centred Gaussian noise in each electric reading, with maximum standard deviation S and I8 deviation s>0. Take independent fresh launches and fixed linear response so displacement changes only the means. No independence between monitors on one trial is assumed. Suppose each instrumental error including offsets is bounded by s/24 in common electric units.

* At ε≥13S both sign margins exceed four standard deviations. Across twelve private bits, the probability of either receiver making any sign error is at most 12 erfc(4/√2) < .000761. An independent guesser matches G's entire word with probability 1/4096.
* Accept a paired sample only if the absolute measured sum is at most s/8. Every correctly paired ideal reading meets this after rounding. Substitute I's record from an **independent** launch with the same code bit. The true sum is then Gaussian with deviation √2 s. Acceptance requires its magnitude at most s/4. The chance that twelve independent substituted pairs all pass is at most erf(1/8)¹² < 6 × 10⁻¹¹.

These are sufficient calibration conditions. No blank variance, achievable kick size or finite trial success is asserted for the archive. The second bound excludes independent copies under these conditions. Coordinated substitute reports, correlated repeats or unknown relative gains need separate controls.

## 2b · Range handoff

Use G3 → H8 and I8 with H2 retained for the joint check. Compare the marks on these same names, using fresh trials and an independently justified common clock convention. Both field responses start in the first bin with this alignment. The pulse already acts on two faces with extended boundaries. Two first-bin responses establish neither equality of physical ranges nor a unique light cone. On the original B-to-A and B-to-D fork the transverse obstruction remains. The field test also leaves a joint free step of matter and radiation open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.shared_light"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_shared_light" "$m.test_fork_light"
~~~
