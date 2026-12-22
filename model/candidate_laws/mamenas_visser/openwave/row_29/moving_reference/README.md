# A moving reference on retained level-202 comparisons

A second moving mark recovers a remote phase after the first native negative SWAP sign. That phase records the launch winding and has zero resolved time increment when the first negative contact is fixed. Admitting several negative histories gives nonzero time increments in opposite-circular comparisons. The increments depend on the observed time window and on which circular comparison is used. [Fixed-sign protocol](DESIGN.md) · [Repeated-sign protocol](SIGNED_DESIGN.md) · [Fixed-sign count banks](full_archive.json.gz) · [Repeated-sign count banks](signed_records.json.gz)

## What the archive contributes

Two native cycles from the 79,268,446-owner LSS 202 archive cross six and fourteen owner boundaries. They contain 22 and 44 addressed ports. Every enrolled port has an archived first-sector reading. The geometry verifier checks each native seam and both directions of each gateway against the level-202 protocol. The small LSS 202 archive supplies a third 22-port first-sector cycle and the occupation words along the four retained loop apertures with 24 to 336 ports. All runs prepare the common ground and the moving phase reference separately. The archived formation instrument supplies address, sector and local detector records. [Full run and array digests](../../row_11/large_slice/aws_run.json) · [Small run and array digests](../../row_11/large_slice/benchmark.json)

The portable fragments keep the 48 observed sweeps on the six full-run owners and sweeps 1 and 48 on the fourteen full-run owners. Both fragments carry the original object URI, its unchanged S3 ETag, and the topology and four array digests from the same archived run. The active replay also records the SHA-256 of each decompressed fragment. The pilot fragment preserves the same two cuts on 101 owners and binds the small-run array and topology digests. [Six-owner fragment](full_observer_fragment.json.gz) · [Fourteen-owner fragment](long_observer_fragment.json.gz) · [Pilot fragment](pilot_observer_fragment.json.gz)

## A fixed first negative gives a remote launch phase

The two simulated labs read a coherent path label at a port on a different owner from the active comparison. A reference mark travels with the same polarization through the same bookings as the test mark. The labs read two independent real and imaginary detector quadratures after 4, 8, and 16 words of the two-match calendar. Separate adjacent-dimer readouts calibrate the launch phase per dimer. Each bank keeps terminal outcomes, the refusal at the fixed negative contact, and refusals in subsequent words. The computed outcome law supplies the independent count draws. The simultaneous intervals propagate the count error through the phase of the terminal comparison, conditional on the counted arrivals.

On the 44-port route the first positive winding reads 0.2855993 radians per dimer. Across the enrolled stops, stations, and axes, its remote phase is between −1.4314 and −1.4258 radians. The longest supplied loop reads its first winding at 0.03740 radians per dimer. All 224 nonzero-winding time-increment intervals across the seven loops contain zero. The largest simultaneous 99% radius is 0.01946 radians per word, on the 336-port loop. The radius on the 44-port full-archive route is at most 0.002329. Copying the path label gives zero resolved contrast. The same detector with a supplied clock phase resolves 0.167 radians per word. The held local polarization analyzer also distinguishes the native 0.880437-radian rotation from the parked turn. [Complete counts and refused starts](full_archive.json.gz)

For a shared ground fixed by the active turn, let $(s_i,s_j)$ be the incident amplitudes of a single excitation in a fixed polarization. The first negative projector outputs the position vector $(|i\rangle-|j\rangle)(s_i-s_j)/2$. The native turn applies the same polarization rotation to this vector in both arms. On each later common admitted branch the two arms reach the receiver as multiples of the same vector, with coefficients $d_s=(s_i-s_j)/2$ and $d_r=(r_i-r_j)/2$. The normalized complex detector contrast is $2d_s\overline{d_r}/(|d_s|^2+|d_r|^2)$ at every stop admitting a receiver click. This holds also for sums of downstream admitted branches on the same detector. The finite implication fixes the phase of this comparison once the first negative contact is recorded. At zero winding the test-arm difference vanishes. The executable checks the reduction on the full four-port first-triplet tensor. [Replay and independent tensor check](measure.py)

## Repeated admitted negative signs give a time-dependent comparison

The broader read permits all signs at each contact whose native turn fixes the prepared ground. It gives the signal and reference opposite circular polarizations, read by the same linear analyzer. On the 44-port route fourteen contacts admit compatible negative signs. Two have a nonidentity native turn. The decoder measures the admitted cohort containing one or more compatible negative signs. The all-positive cohort and failures at other contacts remain in every initial-start denominator. A separate direct pair-projector calculation checks the ensemble reducer. [Counts, admitted contacts and controls](signed_records.json.gz) · [Exact reducer](signed_ensemble.py)

| First positive winding on the 44-port route | Time increment, words 4 to 8 | Time increment, words 8 to 16 |
| --- | ---: | ---: |
| Signal circular sign +, native turns | +0.01550 | +0.01104 |
| Signal circular sign −, native turns | −0.00853 | −0.00657 |
| Signal circular sign +, parked turns | +0.00565 | +0.00301 |

Values are rounded station means in radians per word. All 48 resolved nonzero-winding station and circular comparisons across the three first-sector loops have disjoint 99% phase-increment intervals at the two time windows. A single oscillator phase would give \(e^{i(\phi_{16}-\phi_8)}=e^{2i(\phi_8-\phi_4)}\). All 48 comparisons exclude that recurrence with phases taken modulo \(2\pi\). When the labels are copied the complex comparison vanishes within resolution. A supplied phase adds 0.167 radians per word to both measured increments. Changing the native turns changes the measured phase while preserving the terminal admission law. [Full time and calibration banks](signed_records.json.gz)

### Late clock stops and line isolation

On the same 44-port route, both stations compare signed receiver counts per original start at each word from 48 to 128. A damped-line fit using only the first station’s words 48 to 95 misses all 33 held words at both stations for each of the eight nonzero-winding and circular-sign preparations. Independently of that fit, every such preparation at both stations excludes \(C_t C_{t+2h}=C_{t+h}^2\) for at least one equally spaced triple. The smallest best-triple deviation is 4.87 times the simultaneous 99% count radius. The first positive winding’s planted arm changes the fitted phase increment by \(0.16699 \pm 0.01631\) radians per word. [Late-stop protocol](MODE_DESIGN.md) · [Held and calibration counts](mode_isolation.json.gz)

The finite transfer calculation diagnoses which poles couple to this receiver. Compressing the final matching leaves 29 position directions and 841 cross-matrix coordinates. Its complete trace prediction agrees with the independently applied port word through all 81 enrolled stops. Subtracting the all-positive contribution cancels the unit pole. The remaining numerical poles with modulus at least 0.95 and net residue at least \(10^{-10}\) have moduli between 0.959903 and 0.959931 and absolute phases below \(5.1\times10^{-6}\) radians per word. The two winding magnitudes share the same diagnostic pole locations where they have visible residue. Circular reversal conjugates them. The held counts establish changing temporal response. The calculated poles locate its slow attenuation scales for this fixed receiver. [Transfer and residue diagnostics](mode_isolation.py) · [Observer count and diagnostic receipt](mode_isolation.json.gz)

These records distinguish an active retained phase comparison from the passive-reference attenuation test. They constrain the specified first-negative and repeated-sign receiver protocols. The Maxwell implication takes the oscillator-frequency identification on the same propagating transverse mode. Physical momentum, transverse origins, and coupling to a native source and absorber require a matched measurement with that mode. [Finite Maxwell implication](../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean) · [Native emitted and absorbed lines](../emission_reception/README.md)

## Replay

Run from the root of `reverse-engineering-reality` with the registered `protocol.json`. The three compressed fragments supply the exact observer rows used here and require no full archive download.

```sh
protocol='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
path=model/candidate_laws/mamenas_visser/openwave/row_29/moving_reference
module=model.candidate_laws.mamenas_visser.openwave.row_29.moving_reference
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m "$module.measure" "$protocol" \
    --cycle-file "$path/enrolled_zero_cycle.json" \
    --cycle-file "$path/full_zero_cycle.json" \
    --cycle-file "$path/full_long_zero_cycle.json" \
    --fragment "$path/pilot_observer_fragment.json.gz" \
    --fragment "$path/full_observer_fragment.json.gz" \
    --fragment "$path/long_observer_fragment.json.gz" \
    --receipt "$path/full_archive.json.gz"
.venv/bin/python -B -W error -m "$module.signed_ensemble" "$protocol" \
    --cycle-file "$path/enrolled_zero_cycle.json" \
    --cycle-file "$path/full_zero_cycle.json" \
    --cycle-file "$path/full_long_zero_cycle.json"
.venv/bin/python -B -W error -m "$module.mode_isolation" "$protocol"
```
