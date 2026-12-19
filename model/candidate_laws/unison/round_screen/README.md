# Unison Arc

A [response calculated from two runs with shared noise](spectra/identification/IMPULSE.md) supplies the calibration for [two estimates of the step](spectra/identification/UNITS.md) and [local detection of replies](spectra/identification/RANGING.md). The reference law is Unison Arc. The final law has not been found.

With separate settlements the receivers can [estimate both scales](spectra/identification/STANDARDS.md) and [read the replies](spectra/identification/SINGLE.md). On new Collider records three homes [locate a pulse and recover its age](spectra/identification/BEARINGS.md). A [moving interference pattern](spectra/identification/TURNS.md) fails the proper clock test with a common signal delay. The [uniform response](spectra/identification/RESONANCE.md) remains consistent with the installed pin alone.

**Home 0 and home 15 can compare a low-frequency field, a clock signal and five round trips on one fully settled sphere.** The round wave description has a small joint error over a specified part of their records. The same data leave more than one physical clock possible. The two field channels give conditional predictions at depth. No observer has independently verified that depth or a physical de Sitter geometry.

[Single settlement](records/series/) · [Conditional 3+1 decoder](BULK.md) · [Six settings and two more](CHORDS.md) · [Two clocks](NEIGHBOURS.md) · [What the echoes test](RADAR.md) · [Two field readings](READINGS.md) · [Mathematical limit](CONVERGENCE.md)

## One rule and one additional instrument

Keep [Unison repair](../SPEC.md). At each seam take two independent noisy readings of the same weighted difference. The sign of their contrast allocates the spare. Their mean reads the difference. The actual transfer kicks the measured memory. A rate comparison and a closing position comparison finish each pass. Each home commits one version per active pass. Load consent stops these measurements. Delivery and sealing do not generate extra field points.

In [Arc](law.py) replace the equilateral weights with the [round ones](SURFACE.md). At both position comparisons also read each corner relative to zero with coefficient m = √(3/2)/(2R), using the same quadratic kick as the difference readings. Take s=h=1/3. The pin makes the uniform position visible. Its conformal value, the round metric, the instrument precision, the enrolled homes and the time step are supplied. No target frequencies, light times, cosmological rate or latitude profiles are used to generate the pointer histories. The receivers use [packets with checked commitments](receive.py), including the recorded interventions. A pulse, a detector or a mirror is an experimental operation, separate from the repair rule. Results for the original Unison meter stay with that meter.

## The single-history test

On Level 3, seed 4804, 1,280 homes on 642 corners completed 195 active writes. Home 0 received the last packet at 242 and sealed at 243. Home 15 received the last packet at 239 and sealed at 240. They agree on the same active history. A local field report belongs to its source's active count. A fit requiring the whole inbox is retrospective even when every measured number was written during settlement. The preparation was chosen for a known duration. This is a simulation with archived reports, not laboratory evidence about our universe.

1. **First 96 writes.** No external launch. Ordinary repair impulses remain. On the four modes through degree one, the calibrated round field differs by at most **0.00645** in event probability on 1,152 readings together. On nine modes through degree two the numerical bound is **0.06239** on 2,592 readings. These bounds condition on the allocation path, include the uniform oscillator and retain the measurement noise and backaction. [Joint law](FIELD.md) · [Results for this prefix](series.json)
2. **Opening 97.** Home 0 launches a recorded impulse of 2¹⁸. Fit five frequencies on the next 64 active rate readings, including that write, and predict the remaining 35. Independently fit the closing positions. Held waveform errors are below 1% in the two zonal comparisons. The high precision of this large impulse can expose small departures from continuum propagation. The [later probes](QUARTETS.md) resolve two split frequencies absent from this launch. [Spatial calibration](MODES.md) · [Two readings](READINGS.md)
3. **After writes 173, 177, 181, 185 and 189.** Send differential probes. Home 15 replies on receipt. Home 0 detects the answers at 179, 183, 187, 191 and 195. Muting reply five removes the final detection. Times on the proposed logarithmic clock fit a de Sitter echo law closely. The same five trips take exactly six ordinary writes. With angles from earlier pulses the constant-duration model gives smaller one-way phase errors. [Sequence](RADAR.md) · [Two local clocks](NEIGHBOURS.md) · [Width and timer control](WIDTH.md)
4. **At the stop.** An adjacent-rate clock would need an extra reading. Its final value is missing. A closing-pin estimate uses different information. [Meter limits](SERIES_MEMORY.md) · [Repeat and late false detections](QUIET.md)

The [muted control](records/series/muted.json) stores the
325 changed readings as flat indices and values relative to
the active tape. The log and hand readings coincide. The
[replay](series.py) rebuilds the commitments and checks both
receivers against the original digests. A fresh simulation
checks its own commitments. Floating point rounding can
change its digest. The test compares every fresh detector
entry at absolute tolerance $10^{-12}$ and requires the
same decisions at the same local counts.

## What the premises support

| Question | Scope on this construction |
| --- | --- |
| 1 · Fair repair | Exchangeable, independent pointer noises give a symmetric continuous contrast independent of its mean and of the kick noise. Conditional on past reports each spare is fair. Finite binning retains the sign before grouping. |
| 1 · Consensus | The [legal order](../SPEC.md) fixes each endpoint's contact list. Incomparable contacts commute. The new weights change no list. All kicks in a position half step add at fixed position, and feedback reads only the last completed local report. Delivery verifies every committed column, drive and seal. Arbitrary reordered services sharing an endpoint are outside this result. |
| 1, 2a · Gauge forcing | The [five-level implementation](../ports/INTEGRATION.md) has the same two-amplitude compression on every load word. The added pin and pulses commute with the private hand. The [port theorem and panel](../ports/README.md) require the declared control class. These Arc runs leave the two-level implementation observationally equivalent. No experiment here forces that class or propagating gauge dynamics. |
| 2a · Sharp Lüders conditioning | The [sharp hand and load branches](../PREMISES.md) retain their original instruments before reset. The field pointers are unsharp. A reset loses unknown logical information. The recorded signs alone do not fix every post-measurement operation. |
| 1, 2a · Maximum randomness | [Reference-relative maximum](ENTROPY.md) on completed records under stated constraints. In particular the simple opening result retains the conditional protocol in the reference. It cannot derive that protocol. |
| 2a · Effective 2+1 field | [Finite record probabilities](FIELD.md), [one-history angular contrasts](ANGULAR.md) and [fixed-band convergence](CONVERGENCE.md) use a specified instrument. The giant impulse gives a separating event. An unrestricted claim for every measurement fails for this comparison. The pointer probabilities also have a classical Gaussian realization. |
| 2a → 2b · Two holographic channels | The [equatorial identity](LATITUDE.md) gives value and normal derivative covariances for a quiet conformal field. [All-pair comparison](PAIR.md) includes the conditional prediction from count 96. [Measured fluctuation estimates](READINGS.md) are noisy. Higher bulk Gaussian moments and a physical detector away from the equator remain open. |
| 2b · Physical de Sitter | The [interval theorem](INTERVAL.md) gives a modular time for a limiting quiet line. The [independent hand](STANDARD.md) favors ordinary phase. On [four unforced level 4 spheres](spectra/identification/INTERVAL.md) the hand fails the common interval clock test even with free placement, gain and width under the stated optical calibration and phase bounds. The [multiple placements](CRESTS.md) distinguish a fixed latency after matched subtraction. Free observers, a common proper calibration in three spatial directions and the metric scale remain open. |
| 1 · Finite quantum memory | [54 qubits per corner](SERIES_MEMORY.md) suffice for the specified binned field instrument through 256 active counts, plus the stated classical payload, private hands and control. The construction bounds a finite approximation. The stored simulations used ideal Gaussian sampling. |

## Other preparations and reproducibility

The [initial plan](PLAN.md) covers levels 0–3 on six settled allocation paths. Those archives and the series are complete under [records](records/). The [one-way tests](TRANSIT.md), [first radar trials](RADAR_PLAN.md), [pulse clock proposal](CLOCK_LIMIT.md) and [finite budget](MEMORY.md) specify their own preparations. Additional controlled runs store reduced measurements and commitments, with code to reproduce full settlements. Timing, field and memory results belong to their indicated domains.

From the repository root using the project Python environment, the following reads the existing files and exercises the small controls.

```sh
python3 -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/unison
```

For complete regeneration use the modules in order. Some comparison modules check stored values by default and document a separate write option. The launch generator and the series generator write full archives. The single-shot calibration in radar.json must exist before the series.

```sh
python3 -B -m model.candidate_laws.unison.round_screen.law
python3 -B -m model.candidate_laws.unison.round_screen.bands
python3 -B -m model.candidate_laws.unison.round_screen.hand
python3 -B -m model.candidate_laws.unison.round_screen.radar
python3 -B -m model.candidate_laws.unison.round_screen.echo
python3 -B -m model.candidate_laws.unison.round_screen.series
python3 -B -m model.candidate_laws.unison.round_screen.quiet
python3 -B -m model.candidate_laws.unison.round_screen.repeat
python3 -B -m model.candidate_laws.unison.round_screen.response
python3 -B -m model.candidate_laws.unison.round_screen.neighbours
python3 -B -m model.candidate_laws.unison.round_screen.bulk
python3 -B -m model.candidate_laws.unison.round_screen.chords
python3 -B -m model.candidate_laws.unison.round_screen.gain
```
