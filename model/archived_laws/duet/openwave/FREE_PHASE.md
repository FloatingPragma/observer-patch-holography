# The phase forecast on two free releases

**The archived phase answers weakly favour the work prediction.**
Across all 148 handoffs, the gain over removing the link phase is
1.13 nats. Two passages from 3 to 2 account for 1.01 of those nats.
These records give little leverage on the strength of the link.

[Reader](free_phase.py) · [All forecasts](free_phase.json) ·
[Stopped releases](row_04/MOBILE.md) · [Archive](row_04/mobile.json.gz).
From reverse-engineering-reality run

~~~sh
python -m model.candidate_laws.duet.openwave.free_phase --audit
~~~

Omit `--audit` to skip the additional comparison of all five predicted
probabilities at every handoff with a native replay of the same answers.
Neither mode draws new records.

## 1 · Reconstructing each crossing

Use the original D and T archives in full through their two panel
decisions. The altered loss run is excluded. Each release starts
with one double at 0, singles elsewhere, blank edges and reserves 19.
The double carries \(e_3\) or \(e_0\). The singles have the standard
[opening hand](../candidate.py).

The compact record contains proposal addresses and settings, ready
masks and the work and phase labels. Reconstruct local ticks, reserve
payments, faces and loads from those records and the opening. **The
reserve changes are inferred from the classical rule.** The archive
contains no separate balance meter. At each odd transfer take \(W\)
as the combined reserve debit in whole units. With \(d=+1\) for
motion from a lower to a higher address and \(-1\) for the reverse,
the [work comparison](WORK_PHASE.md) gives the incoming edge reading

\[
  e=d(1-W)/2 .
\]

The noisy work answer is a different measurement. It affects the
forecast but does not specify \(W\).

## 2a · Predict the next fine answer

If the double travels \(i\to j\), the single at \(j\) travels back
to \(i\). Observer \(i\) reads that single on the transfer tick.
Propagate its preparation through the recorded filters for every
ready and wait, including skipped repairs, and through all accepted
turns using the registered port for the recorded address and setting.
At transfer use the noisy work label and rotate the doublet relative to the
triplet by \(de\theta\). The independent [two-quadrature calibration](WORK_PHASE.md)
gives \(\theta=0.27777778\) radians. The work filter and link commute.

Before reading the phase answer, compute the five probabilities in
the actual analyser at \(i\). After scoring, the answer selects a
sharp preparation there for subsequent questions. The travelling
double's hand never enters the predictor. Its readiness answers and
the entire intervening history remain in the record.

Compare three predictions on the same histories.

* **Deleted** sets the link angle to zero, retaining earlier phase and turns.
* **Reversed** changes only the sign of the link angle.
* **Erased** removes triplet–doublet coherence just before each final
  phase measurement. This divides the combined probability of 0 and
  3 equally. It also changes some forecasts on blank edges.

Only the split between 0 and 3 can vary. Merging them makes all
three controls indistinguishable on that question. The
[coarse-history result](BACKREACTION.md) explains the corresponding
loss over repeated contacts. With fine answers retained the
post-measurement ray given each answer is common to all four models.

## 2b · Which records carry the comparison?

For each answer sum the natural log of the native probability divided
by the comparison probability. Positive favours Duet. Every move
enters, including those where the models agree.

| Release | Offers | Moves | Nonzero edge | Gain over deleted | Reversed | Erased |
|---|---:|---:|---:|---:|---:|---:|
| D | 9,485 | 59 | 22 | .127 | .332 | 3.986 |
| T | 22,083 | 89 | 36 | 1.000 | 2.731 | 3.678 |
| Both | 31,568 | 148 | 58 | 1.126 | 3.063 | 7.664 |

Removing the link changes the probability of outcome 0 by more than
\(10^{-10}\) on 26 moves. Of these, 23 have answer 0 or 3. The sum
of the conditional relative entropies \(D(P\Vert Q)\) at the observed
prefixes is .334 nats against deletion, 1.303 against reversal and
5.228 against erasure. These are conditional information measures.
The stopped histories need no assumption of independent answers.

The only two \(|e|=2\) passages are in T. At both the double travels
3→2 and the combined debit is −3. Observer 3 sees work label 0.
The two sites can match their receipts by the following ticks.

| Tick at 3 | Tick at 2 | Answer at 3 | Probability of that answer | Deleted | Reversed |
|---:|---:|---:|---:|---:|---:|
| 1,087 | 1,134 | 0 | .538 | .334 | .161 |
| 1,098 | 1,146 | 3 | .515 | .302 | .135 |

On the 56 unit-magnitude crossings alone the gains are .115 and
.513 nats against deletion and reversal. This breakdown is
retrospective. The larger erasure score tests coherence more broadly.
It supplies no independent measurement of an absolute charge, a
force law or a phase on the [persistent double](CARRIED_CURRENT.md).
