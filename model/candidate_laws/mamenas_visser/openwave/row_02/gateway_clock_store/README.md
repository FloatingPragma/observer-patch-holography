# A cold store reads the launch phase on the arriving charge

Two simulated stations recorded a launch-phase-dependent energy deposit on **189 of the 201 eligible gateway routes**. They sent the actual arriving charge into a local cold store without reading or replacing its orbital in flight. The store contrast uses the public first comparison sign. Pooling that sign made the two mean deposits agree. The same-stock source-only reading independently predicts the store contrast, including cases that remain below resolution. This establishes a phase-sensitive transfer of internal clock energy on the retained apparatus. [Design](DESIGN.md) · [Complete level records](records.json.gz) · [Archived gateway inputs](../charged_gateway_phase/README.md)

The far owner uses the smallest-labelled neighbour of the arrival port for a marked cold store. Four local seam label pairs occur. For each pair the stations separately measured both adjacent Ramsey gaps at both endpoints. The model uses the same local turn at every owner with that port pair. All simultaneous gap intervals lie within **[0.33459, 0.33796] radians per active local service**. Cold, axial and upper spectra fix the three level readouts in the common principal clock convention. The launch setting and first sign enter the analysis only after acquisition. The 39 original routing refusals and every later stay remain in the record. No target mass enters the calibration.

| Compared reading | Outcome |
| --- | --- |
| Opposite-phase difference in first-sign-weighted store gain | Resolved by both stations, with the same direction, on 189 routes |
| Largest observed difference magnitude on one route and station | 0.32499 local clock rungs |
| Largest difference from half the independently read source contrast | 0.001782 rung |
| Largest observed difference with the first signs pooled | 0.001176 rung, within its simultaneous interval |
| Initial location recorded | No resolved phase-dependent store gain |
| Ordinary fresh comparison at the store | Store remains on its cold line |

The statistics are seeded simulated draws from the complete finite instruments. Each arm, phase, route and station uses $2^{27}$ original starts. The conditional reading uses the realised far arrivals. The simultaneous 99% Hoeffding budget covers the mean and calibration comparisons. For a signed difference, the interval combines both cohort errors before multiplying by the measured local gap range. In the largest measured contrast, this gives **[0.10693, 0.11169]** in local clock-generator units. The sign weighting compares readings from different recorded cohorts. Individual store deposits are nonnegative. [Acquisition and comparison](measure.py)

## The finite implication

In the matched local clock, label the incident orbital populations $p_0,p_1,p_2$, with the store at level zero. The retained comparison with sign $s$ acts on the actual two stocks by $(I+sS)/2$, with $S$ the exchange. The common booked turn preserves each endpoint level. Each nonzero $p_j$ for $j=1,2$ gives two signs for leaving the source at $j$ and two for giving level $j$ to the store, each with probability $p_j/4$. The cold component gives the single plus-and-cold record of weight $p_0$. Thus each positive receiving level comes with the source at zero, the total level distribution is preserved, and the store receives exactly half the source's expected excess. The full local instrument agrees with these record laws on the actual arriving material. The half-transfer identity gives the same relationship for the launch-phase contrasts.

This closes an internal-energy consequence of the retained phase relay under one common independently read clock. The earlier gateway test still gives phase-independent travel. The four-momentum premise needs a calibrated linear momentum and a rest-to-moving energy comparison on one freely released charge. The energy accounted for here is local to the two occupied clock registers. [Conserved-effect theorem](../../row_09/native_energy_transfer/TransferLedger.lean) · [Finite mass-shell implication](../../../../../../Lean/Geometry/MassShellKinematics.lean)

Replay from RER.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.gateway_clock_store.measure
~~~
