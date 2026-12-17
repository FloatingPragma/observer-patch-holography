# How a surface history gives an observer a local three-dimensional view

[Predict the same tracked and untracked motions from three surface measurements](rail_space.md) · [Coherent returns](rail_transfer.md)

**2a · Measurements.** At the eleven homes of the Level 202 guide, two panels receive separate, shuffled records of the same monitored release. Each packet gives four sums per direction. Neither panel receives the sequence, the positions, or the dates of its individual visits. Both recover all 72 four-visit histories. Two unused directions check the result.

**2b · What is shared.** After fixing the bearing convention, clock reference and display units, P and Q pair their 72 histories uniquely. They agree within errors on all 216 displacement rates. They can describe the same readings in both fixed and expanding spatial charts. An independent light comparison would distinguish the proposed clock laws. The measurements here do not choose a de Sitter radius or a source of gravity.

[Surface packets](rail_screen.json) · [Decoder](rail_history.py) · [Answer and errors](rail_history.json) · [Checks](test_rail_history.py) · [Counting and echo identities in Lean](RailHistory.lean) · [Paper](../../../../../paper/tex_fragments/OBSERVER_VOLUME_HISTORY.tex)

## What one observer would measure

For an optical event at date \(t\) and position \(x\), a plane wave on bearing \(m\) reads a phase offset \(U=t-m\cdot x\). Compare opposite signs of the normal momentum. Their half sum and scaled difference are the value and normal channels on the 2+1 dimensional measurement section. The measurement section and the observer’s eventual sky are distinct objects. The two surface momentum components and frequency determine the magnitude of the normal momentum. The second channel retains its sign.

On a complete sky the mean of one event’s offsets is its date. The first angular moment times \(-3\) is its position. Relative to the observer, take the vector’s length and two angles. Its change over two matched clock readings is a secant velocity. An event can follow another causally exactly when its calibrated offsets are later or equal in **every** direction.

For \(N\) unit pulses there is a finite inverse even without names or ordering. The first \(N\) sums of powers determine all offsets on each bearing by Newton’s identities. A false event can match a true event on at most three directions if no four bearings are coplanar. On \(3N+1\) such bearings at least one true event has to be identical. Remove its contribution and repeat. This is a sufficient count. The twelve port settings in the experiment are a different design.

The [paper](../../../../../paper/tex_fragments/OBSERVER_VOLUME_HISTORY.tex) gives the map to the two effective continuum fields, the inverse on an open patch for analytic pulses, and the causal comparison. It uses a known common Gaussian wave envelope and an optical chart. Arbitrary unsmoothed fields require the larger observations of the full field theorem. The finite experiment uses a programmed display, so it tests the inverse separately from the optical calibration.

## Which records entered the finite experiment?

Use release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. This is a simulated follow-up on the registered contacts. G is 1597177767. It is the launch home of this experiment. Observer 0 retains its own home record and time origin.

1. Start with tag 1 at G and mark the first three returns. Use all positive-weight words on the [marked release](rail_motion.md). The simulator enumerates these words to prepare the records. An unmarked release is a separate experiment.
2. For each recorded electric difference use [fresh angular probes](rail_modes.md). The two banks P and Q use opposite ends of the ten comparisons, with orientations fixed by the outward convention from G. Each uses its own [G clock](rail_clock.md) on matched unmarked reference copies. Transferring that trigger and supplying a common polarization reference are apparatus assumptions. [Changing the reference](rail_reference.md) reverses the measured signed gap.
3. For each direction and visit sample a binomial total corresponding to \(2^{34}\) sign trials on held records. The display subtracts ten times the mean sign from the panel’s own date and rounds to a millionth. It sets the relative display scale. It never measures light speed. Keep sums of the first four powers of these integers. For the opposing normal momenta keep sums and differences of these sums. Randomize packet order separately for P and Q.
4. Invert the moment lists and verify the integer answers exactly. Use settings 0, 1, 4 and 6 as an invertible basis. Test every assignment of peaks across settings against the first eight readings with propagated errors. Only 18 packets per panel leave one assignment. Four stationary writes at dates 0, 1, 2 and 3 even give the same first eight lists as replacing the last two by simultaneous writes at 2.5 and heights \(\pm\sqrt5/2\).
5. Settings 8 and 9 distinguish the remaining assignments in all 72 packets per panel. The closest discarded assignment misses an added comparison by over 26 allowances. Hold 10 and 11 aside throughout. The largest withheld residual is below .000396. The extra sign sampling failure is at most .0005 in addition to the [clock calibration](rail_clock.md).
6. Order the dates, then pair packets by overlapping position balls and clock intervals alone. Position radius is below .001491 and date radius below .001454. Matched positions differ by at most .000474. Every other pairing differs by more than .9997 at some visit. Only after matching, unseal the site survey and marked trial labels. All words agree and 171 of the 216 steps resolve motion. [The receipt](rail_history.json) includes the G → B → A → J velocity intervals.

This establishes recovery of monitored histories at the stated precision. A tag on this preparation leaves open whether independent observers identify the same freely propagating excitation on a different apparatus. The [one-bin experiment](rail_tomography.md) gives changes of the unmarked distribution directly.

## What would the observer see in an expanding chart?

Take one observer as origin. Let \(s\) denote its clock with conversion \(C\) to length, \(k\) a trial expansion rate, \(x\) a comoving displacement and \(R=e^{ks}|x|\) its proper length on the proposed slice. The last radius at emission date \(s\) that can report to the origin by date \(S\) is \(C(1-e^{-k(S-s)})/k\). In the flat limit this is \(C(S-s)\). The region surveyed by a later deadline grows in both cases. At an instantaneous reflection with a measured bearing, send and return dates recover the radius as \(C\tanh(k(s_+-s_-)/2)/k\). A full sphere at one date has volume \(4\pi R^3/3\) on the assumed flat spatial slices. A single received sky mixes emission dates.

For the marked records to describe one continuous causal signal, \(C\) must reach the largest separation divided by the corresponding integrated optical duration per unit \(C\). For every visit to be able to report eventually, \(C\) must strictly exceed the second threshold below. Entries enclose both panels after measurement errors.

| Interpretation of the spatial display | Travel threshold | Eventual report threshold |
|---|---:|---:|
| Fixed flat chart | 35.97–38.45 | 0 |
| Comoving, \(k=2\pi\) | 149.55–160.01 | 178.57–182.18 |
| Proper, \(k=2\pi\) | 40.08–41.35 | 32.05–32.08 |

The display coefficient one fails all 171 resolved steps even in the flat chart. Taking \(C=201\) as a counterexample admits all three interpretations. This gives an explicit ambiguity of these records. The [threshold calculation](rail_ball.py), [results](rail_ball.json) and [independent quadratures](test_rail_ball.py) include the assumed conversion and range checks. The [first field responses](rail_light.md) fail the constant-speed travel test. They cannot supply the missing calibration.

## Which short experiment would decide more?

* [Four optical correlations](rail_circle.md) separate the proposed circular clock from a directly calibrated modular interval even with 15% error in each input.
* [Two equal comoving echoes](rail_expansion.md) would select or bound the expanding branch under the interval and clock agreement assumptions. None of the dated appointments alone supplies this measurement.
* [Six matched events and five rate comparisons](rail_overlap.md) test which optical reconstruction can be shared by observers without aligned clocks or compasses. The 252 reserved projections there use supplied optical data. The result is conditional.
* [Two bearing registrations](rail_glue.md) and [the anonymous material survey](rail_metric.md) isolate four distances where local angular agreement is insufficient.

An actual conclusion about curvature requires the same identified light paths, clock conversion and physical ranges on the tested law. An Einstein response further requires the corresponding change when the measured source is changed. These field and clock comparisons can be performed on small preparations without assuming one global time or simulating a cosmological volume.
