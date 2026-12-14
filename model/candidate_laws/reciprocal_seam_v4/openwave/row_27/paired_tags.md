# Can 290 and 291 compare two signals across an arbitrarily long interval?

**Yes, for every supplied even separation D ≥ 2 on either preparation.** Holder 290 sends independent random signs. Observer 291 detects them statistically at counts 1 and D+1. The second contrast survives the first measurement, with both answers kept and all five holders continuing on the same trial. This is a test of a material signal. A proper clock inference needs separate assumptions.

[Calculation](paired_tags.py) · [Joint frequencies](paired_tags.json) · [Checks](test_paired_tags.py) · [Two proposed shell clocks](../row_26/paired_shells.md)

## 2a · Two signed exposures

Use A and B of the [matched comparison](../row_26/contrast_mass.md) on 291–290–481–483–480, release `20261203-electric-seams-v1`, Level 4, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This simulated follow-up keeps all four bridges active and the exterior fixed. Each holder counts continuing records since release. The trial supplies the horizon, alignment and single-holder address. No sealed primary journal is extended.

1. At 0 and D, just before the scheduled contact with 291, holder 290 applies the [port phase](port_pulse.md) exp(±iπP/6) on one transported ray P. Choose each sign independently and fairly. Do not read the colour at 290.
2. At each next record 291 uses the [weak sign detector](weak_contact.md) with ε=.002 and Z=2P−I. Its plus probability is (1−g)/2 + g Pr[P], where g=2ε/(1+ε²). No feedback. Take the plus probability with negative launch sign less that with positive launch sign. Average over the other setting and both first answers for the second signal. The common rotation symmetry allows the first colour as the ray. A test uses the actual complex port.
3. A read at 291 before the contact cannot carry the new sign. The local pulse commutes with every such test. On a timing control withhold the second sign until D+2. Its first response moves to D+3. A completely mixed five-holder input is unchanged by either phase and gives zero contrast.

| Preparation | First contrast | Second at 1025 | Second on delayed trial at 1027 |
|---|---:|---:|---:|
| A | .000218914 | .000210270 | .000212987 |
| B | .000218914 | .000210263 | .000213112 |

The receipt divides trials by first sign, first answer and second sign, plus before minus in each index. Divide `joint_plus` by 10¹² for the joint probability of that first answer and a second plus conditional on the two settings. A single answer does not identify an arrival. Absolute errors below .00004 per final plus frequency suffice for the all-separation bound below. They do not resolve the small difference between A and B.

## Why a second signal remains detectable

Let S exchange the pair. Its rotation-invariant initial table is aI+bS with b=(1−3w)/12 for odd frequency w. For both releases w≈.223876045. Conjugate the receiver test by (I+iS)/√2 and the two sender phases and take the difference in the stated order. On this pair the resulting Hermitian effect has trace zero, trace against S equal to 2 and Frobenius norm one. The first contrast divided by g is therefore 2b > .0547. With the three spectators the effect norm is √27.

Average over the first sign and retain both answers with their actual weights. Compare the resulting five-holder input after the first visit with that of an untouched trial at the same age. Direct calculation gives Frobenius distances below .00304705 on A and .00307247 on B, each below .00308. All later unprobed visits preserve the distance. The untouched comparison returns to launch after any even number of visits by sweep stationarity. Cauchy–Schwarz therefore bounds the second contrast below by

    g (.0547 − √27 × .00308) > .000154.

An independent, more conservative bound uses only the initial line weights and ranks, the odd signal and the known interventions. The initial purity Σ pᵢ²/dᵢ is below .00607. Averaging the two signs multiplies the cross blocks of P by cos(π/6). Summing over both weak answers multiplies cross blocks in the detector basis by (1−ε²)/(1+ε²). Both operations fix I/243 and contract Frobenius distances. Hence the first disturbance is at most

    (1−cos(π/6)+2ε²) √(.00607−1/243) < .00593.

This alone leaves a contrast above .000095. The all-D guarantee is for the specified averaged instrument. It need not hold after selecting the first answer. The code propagates every branch at D=1024 and 1026. Neither bound requires computing a large power.

## 2b · A conditional limit for static shell clocks

Suppose the inner and outer clocks of the [paired-shell test](../row_26/paired_shells.md) are 290 and 291. Require the signs to mark propagation in the same stationary geometry being tested, with unchanged net delay between the two sends in each preparation. Locate each emission and arrival within its reported one-count bin. Require stable proper duration per count at each end, and the same ratio of these units across preparations. Absolute origins can differ. The physical correspondence has to survive the pulses and readings, including any disturbance to supports or timing. A scheduled contact alone establishes none of this.

If z is received over emitted proper interval and q is proper duration per count at 291 divided by that at 290, each trial type requires

    (D−1)/(D+1) ≤ z/q ≤ (D+1)/(D−1).

Consequently z_B/z_A ≤ ((D+1)/(D−1))² < 1.00392 at D=1024. This separates the proposed zero-offset increase above 1.0119. For D≥1024 the upper excess is 4D/(D−1)² < 4.01/D. For any fixed positive L with a proposed excess above .0064 L, choose an even D≥1024 larger than 4.01/(.0064 L). No one finite D resolves all positive L. The conclusion for arbitrarily small L requires the physical timing assumptions to continue to those separations.

The calculation supplies a detectable response for every finite protocol in this family. It measures no stationary lifetime, free-flight marker, proper lapse or gravitational shift. A changed relative clock calibration or a delay drift proportional to D can invalidate the inference. The first pulse alters the material register even when its sign is ignored. Small disturbance for the second colour reading is no bound on a change of geometry.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.paired_tags"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_paired_tags"
~~~
