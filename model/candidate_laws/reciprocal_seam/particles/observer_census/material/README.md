# Can two prepared singles show a material response when the idle detector reads zero?

**Yes, in a comparison across matched preparations.** On Level 202 at radius 7,904, 802,553 pairs of reporting observers met the [selection rule](DESIGN.md). Each end started and settled as a single. Neither end participated in a strict formation. In the sharp electric preparation both observers recorded zero change on their common quiet seam, then zero change on exchange and on return. On separately prepared copies, one observer sent a stock and the other applied a signed pulse and the inverse chart. The issuer compared the returned stock with its held reference. Both observers kept the same two comparison bits.

## What the observers can distinguish

The positive and negative pulse groups use distinct bookings. Each entry below counts corrected plus outcomes divided by all trials of that sign. Port is the receiver’s native pulse label, separate from the gateway slot. The analyzer at the issuer is blade 2, the diagonal comparison `22-33`. The predicted contrasts use the declared [apparatus calibration](../../../coupled/ELECTRIC_READERS.md#joint-signed-detector-response).

| Port | Positive pulse | Negative pulse | Difference in plus frequency | Simultaneous 95% interval | Predicted |
|---:|---:|---:|---:|---:|---:|
| 4 | 844/1,352 | 551/1,419 | 0.2360 | [0.1537, 0.3182] | 0.2436 |
| 8 | 862/1,332 | 552/1,419 | 0.2581 | [0.1756, 0.3407] | 0.2436 |

Of 288 port and analyzer combinations, **49 distinguish the pulse signs** at this resolution. All 288 intervals include the supplied calibration. The material detector sums over the unread link. Its code gives exactly one half on blades 22 and 23 at each pulse sign. None of those 24 controls resolved a difference. This null is forced by the detector. Flipping one receiver bit broke the correspondence as required.

This finding concerns an induced response on initially prepared stocks. A search restricted to strict endpoints or nonzero idle electric transfers would miss this population. Neither the supplied response table nor these counts establish a new freely propagating excitation. The sharp idle assay and the signed material assay have different preparations. The comparison leaves electric transfer during the material trial unread. Equal sharp charges in one assay do not identify the components in the other.

## Which records enter

Use release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Start with every certified reporting issuer of an admitted held-code comparison, single-port trials 1 through 24. Of 2,412,415 such comparisons, 292 recipients fall outside the reporting core, 586,603 are reporting recipients without a prepared single, and 1,022,967 pairs of reporting singles transfer charge on their matched idle exchange. The 802,553 remaining pairs have equal sharp settled charges, with 72,924 pairs at −3, 72,778 at 0 and 656,851 at +1 in thirds of e. This is a conditional population. No claim is made about failed reservations.

Read [the two local receipts](../../../coupled/row_schema.json) using reciprocal slots and certified owner addresses. Check both stocks and every primary guard at the two endpoints. The shot-0 [electric reader](../../../coupled/electric_run.cpp) records a primary reading at the booked slot, a reading after the exchange and a reading after the inverse. Here all three are zero. In the [material reader](../../../coupled/coupled_run.cpp), the recipient at incoming slot t stores `8 + 2 × raw + corrected` in byte `37+t`. The two signs agree with issuer bytes 31 and 32 on every selected booking. Each pair contributes once through its recipient’s corrected bit. Each selected observer belongs to one pair. These counts require no elapsed time or inferred trajectory.

The signed trials at port p have indices 1+2p and 2+2p. Pool charts 30 and 31 only on the corrected arm, where their calibrated probabilities agree within 5 × 10⁻¹². Use one difference of means per port and analyzer. For counts n and m of the two pulse signs, the simultaneous half width is

```text
sqrt((1/n + 1/m) × log(2 × 288 / 0.05) / 2).
```

This is the two-sided Hoeffding bound on weighted independent indicators, with a union bound over all 288 comparisons. It assumes independent Born draws conditional on enrollment, matched electric selection and settings. The frequencies themselves are exact for this seeded release. The bounds describe repeated detector draws under that model. The two highlighted settings tied for the largest calibrated absolute contrast. They were fixed before reading this subset. The broader held-code counts were already known. The displayed intervals round outward.

## Same-route control

After counting, replay the native terminal sign comparison at the smallest issuer offset for each of the four highlighted settings. [The offline check](check.py) reproduces each raw and corrected outcome from the calibration and native draw. Change the pulse sign alone, leaving the chart, analyzer and corrected draw fixed. On issuer offset **1359241735**, slot 2, and recipient **1359241732**, slot 1, chart 31, the corrected bit was 0 on trial 18. Replaying trial 17 gives 1. The other three paired comparisons stay unchanged. This extra calculation tests the apparatus and adds no observations to the reported counts.

The detector compares a 53-bit word divided by 2⁵³ with the calibrated plus probability. Exactly `ceil(2⁵³ × p)` words give plus. The two signed thresholds at that chart and setting differ by 2,194,427,158,085,323 words. Either forced blind blade gives identical thresholds on both signs. Repeating that comparison with more draws cannot make those blades sensitive.

## Reproduce

Use Python 3.11 or later with NumPy. The offline check verifies the supplied counts against the parent signed histogram, recomputes the simultaneous bounds and replays the four settings. To verify selection and local receipts from the original Level 202 records, run the second command with the [archive mounted](../../../RUNS.md#local-data-and-collider). Use `--material PATH` for another copy of the material directory with its manifest in that directory or its parent.

```sh
python3 -B check.py
python3 -B detector.py --verify
```

[Reader](detector.py) · [All counts, settings, witnesses and input hashes](signed.json)
