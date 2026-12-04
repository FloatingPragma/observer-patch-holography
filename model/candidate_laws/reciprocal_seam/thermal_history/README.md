# Thermal histories in Reciprocal Seam

This study documents the December 1 preparation and its original pair thermometer. For the current December 3 electric release, use the fresh eleven-run journal and contact comparisons and the flux-traced matched-axis counts. [Current cosmology results](../cosmology/settled.md)

Observers on both preparations record local relaxation. The Level 13 whole sphere runs out of directly repairable pairs and its nominated observer finishes receiving initial reports. The Level 202 interior still delivers reports at its certified cutoff. These results establish three distinct facts about observers' histories. Identifying an early plasma or a terminal thermal state requires an additional measurement that distinguishes those interpretations from the measured repair and delivery processes.

| Observer record | Level 13 full sphere | Level 202 safe zone |
|---|---|---|
| Receipts at a named observer | Observer 0 received 1,338,637,098 distinct origins. One last report arrived at version 49,151. It sealed at 49,152. | The centre received 13,113,716 origins through version 3,000, including 8,754 at that last version. Version 3,001 is the first that could depend on the halo. |
| Same observers' own loads, first → second → third accepted contact | Vacant or double in 28.28% → 24.81% → 21.66% of 67,034 three-contact histories in one radius-256 neighbourhood. | 28.62% → 25.11% → 21.86% of 67,149 histories in a radius-256 neighbourhood entirely within the safe zone. |
| One observer witnessed both a vacant and a double neighbour, each on an enrolled contact | 208 such observers in the audited radius-64 neighbourhood around observer 0. | 246 around the central observer at the same gateway radius. |
| Original formed pairs, idle, equal corrected signs on matched axes | 0 of 34,516 comparisons. | 0 of 341 comparisons wholly inside the core. |

Journal versions order a receiver's reports. A report preserves the originating observer's **initial** reading. To ask whether the material itself changed, we used successive, mutually verified readings of the **same** observer. Neither test calibrates an elapsed microscopic lifetime. The certified Level 202 prefix can end while many further observations are possible. The time coordinate of a reconstructed cosmological epoch would require its own clock comparison. [Journal measurements](heat/history.json) · [Repeat-contact measurements](scale/README.md) · [Observer history plot](observer-histories.png)

## What exhausts itself on Level 13?

Each successful primary comparison turns a double and a vacancy into two singles. A station with a single never becomes extreme again under these primary operations. If an enrolled edge ended with a double and a vacancy, both would already have been extreme when it was served, and the pair would have undergone the strict repair. This rules out a residual complementary pair on any served enrolled edge. The argument uses the three completed offers, their mutual eligibility and the monotone load change. Observers' two seam copies give the measured witness for each selected encounter. [Executable primary comparison](../coupled/coupled_run.cpp#L132) · [Contact census](heat/contacts.json)

The complete sphere initially recorded 383,479,781 extreme bookings. Exactly 57,481,380 strict pairs neutralized two each. The resulting 268,517,021 terminal extremes comprise 20.0061% of all bookings. Observer 10 witnessed a vacancy at 13 and a double at 57 on separate enrolled contacts. Those neighbours' own later records preserve the readings. The native operation consumes a complementary pair on one eligible seam. The surviving two-seam contrast gives a concrete test for a future work probe. Its extractable energy has yet to be measured.

In four equal-length quarters of observer 0's journal, the share of newly received origins reporting an initial vacancy or double was 28.5675%, 28.5735%, 28.5730% and 28.5657%. New arrivals fell from a peak of 42,911 per version to one. The first-to-last change in composition was −0.00175 percentage points, 0.38 standard deviations from the ingress-conditioned permutation expectation. An injected change of 0.5% of first-quarter labels was readily detected. The Shannon entropy of that single recorded label stayed near 1.149 bits per origin. It characterizes the messages received. To infer thermal equilibrium or heat death requires a relationship between those records and the energy or work accessible to observers. [Versions, controls and original file digests](heat/history.json)

## Does the Level 202 interior record a plasma?

The calibrated weak-Z appointments provide a test of spatial charge compensation. Compare one signed component per independent formed booking, require the active receiver and original partner to agree on copies of the measurement, and exclude incomplete spatial patches. The signed code distinguishes a lower charged and upper neutral branch. It does not sample both signs of a mobile electric charge. An imbalance statistic alone can test these recorded marks for spatial structure. To infer plasma screening, a charged probe would have to elicit a reproducible collective response over distance or a clocked oscillation. [Charge comparison and controls](plasma/README.md)

Among 24,723 distinct weak-Z bookings in the core, 12,322 returned the lower code and 12,401 the upper. At 1,024 cells per complete patch the measured variance was 3.77% below the shuffled expectation. Conditioning on the same enrolled stations, the registered detector draw from each source address and the run seed reproduces **all 24,723** active recorded signs, hence the entire variance deficit. The central observer's own terminal fields contain no booked detector reading. The other receivers supply the charge sample. The membership of that sample and correlations with a partner are separate observables. The collective electrical response of the medium remains undetermined. [Spatial census and detector check](plasma/results.json)

The weak pair supplies an independent check. On idle formed pairs, observers never saw the same sign on parallel axes at either level. Under a registered one-port rotation, the three-axis estimates of the triplet probability are 0.06673 on Level 13 and 0.06251 in the Level 202 core. Both agree with the singlet rotation prediction sin²(π/12) = 0.06699 at the reported resolution. This rejects an independently randomized high-temperature weak **pair** as the explanation of the idle bookings. A plasma could contain strongly correlated pairs. These selected repair-formed pairs cannot by themselves report the temperature of the wider material. [Measured axis tables and conditional intervals](pair-thermometry.json)

For an illustrative thermometer with singlet energy zero and three triplets at gap Δ > 0, the matched-axis equal-sign probability in an isotropic Gibbs pair is 2/(exp(βΔ)+3). The conditional simultaneous 99% lower bounds on βΔ are 9.47 and 4.84 for Level 13 and Level 202. They assume independent prepared trials and the specified Gibbs energy assignment. The triplet probability follows from half the sum of the three measured equal-sign probabilities. Assigning the energy gap to the singlet instead reverses the inferred energy change under the same measured rotation. There is no independent energy comparison of those alternatives in the archive. The OPH register asks for declared species in hot thermal radiation on a common physical clock. These measurements leave that premise open. [Thermometer replay](pair_thermometry.py) · [Premise PR-114](../EVALUATION.json#L1163)

## Which run would resolve the interpretation?

The same-seed Level 10 and 13 radius-256 interiors give identical decoded local readings in the same order. Levels 1–4 also show local equalization. Each v3 station has at most three primary material comparisons, however long its later journal grows. Enlarging an unchanged sphere can reveal a longer-range spatial correlation and improve precision, but cannot extend that observer's own series of material readings. [Seven-level comparison](scale/README.md)

The next discriminating experiment is a repeated, clock-referenced measurement on the same patch. Compare a local charged perturbation with a sham on independent preparations. Measure the signed response at several distances and delays on held-out observers. Check whether compensating charge or a collective mode moves across successive receivers. To test heat death, calibrate one reversible work probe on an early, recorded load difference, then repeat it late on both an exhausted seam and a witnessed two-seam difference. A resolved collective response, or a reproducible change in available work, gives a dimensionless observable to follow across seeds and sphere sizes before assigning SI units.

## Reproduce

Use Python 3.11+, NumPy and SciPy. Apply the accompanying source archive to the [pinned public model](https://github.com/FloatingPragma/observer-patch-holography/tree/3318f625489d51c5a17bfb2be1b1d381b24f28f2). The archive includes the required experimental readers and receipts. The primary files are the published Level 13 observer-0 journal, the authenticated Level 13 material manifest, summary, detector counts and five local shards, the whole-sphere Level 10 material and the Level 202 radius-3,000 material arrays. Input digests are verified during the replay. The plot uses the stored measurements and requires Matplotlib. [Original download register](https://floatingpragma.ai/experiments/lss202-files.html)

From the checkout root, the formed-pair test runs as follows. Substitute paths to the respective release folders.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.thermal_history.pair_thermometry LEVEL13_RELEASE LEVEL202_MATERIAL --verify
~~~

The other replay commands are in the [journal and contact study](heat/README.md), [charge study](plasma/README.md) and [size comparison](scale/README.md).
