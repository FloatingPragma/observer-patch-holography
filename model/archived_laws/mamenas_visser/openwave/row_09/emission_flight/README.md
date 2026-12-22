# What frequency does the emitted neutral product carry in flight?

**The receiving specimen from the decay enters a coherent spatial interferometer. Its measured rest frequency depends on how the flight apparatus is operated.** At the active clock setting the lower branch has rest frequency 0.880437 radians per circuit period. At the first nonzero winding on 320 cells both laboratories measure a *lower* frequency. Their simultaneous intervals are [0.82474, 0.86071] and [0.82288, 0.85870]. The same emitted specimen on the idle-coin guide has a zero-gap ballistic phase. These results identify a moving mode of the selected guide. An intrinsic light rest mass for the decay product remains unresolved. [Complete detector banks](results.json) · [Independent charge and terminal release](../physical_decay/README.md)

## How the same excitation enters both experiments

The donor on seam (0,1) starts one clock rung above the receiver. The emitted mode e is the middle eigenray of the sector-zero clock, and g is its ground ray. Retain the sharp SWAP comparison and read the two output clocks. On half of all initial hot starts the donor is in (g) and the receiver in (e). Recompare those very two stocks. For each second sign \(\sigma\) the arriving and parked branches are \((|g,e\rangle+\sigma|e,g\rangle)/\sqrt2\). The native common turn multiplies both assignments by the same phase, so the recorded sign suffices to interpret their interference. Both signs and every non-emission are counted. A cold donor and separate ordinary delivery produce zero enrolled starts. Reading which site contains the excitation after the split removes the entire temporal fringe. [Six-level source and splitting measurement](source.py) · [Sharp phase and energy records](../phase_transport/README.md)

Keep the donor stock as the parked phase reference. Refill its vacated guide position with a ground stock. The arrived stock is already at port 1 of owner 0, the first material site of the row-30 circuit. Use the actual ground ray as its blank. The original row-30 chart uses (e) as blank; placing this decay excitation in that chart would register a blank. For this experiment two polarization filters enroll \(R=(e+f)/\sqrt2\) and \(L=(e-f)/\sqrt2\), where \(f\) is the third clock eigenray. All three rays are in the very same measured charge sector. No operation recreates the excitation at the entrance. The apparatus supplies the parked store, blank refill, polarization filters, temporal reference, physical wiring schedule and final joint analyzer. [Registered port circuits and instruments](../../row_30/native_record/DESIGN.md) · [Full-pair splitter and filter tests](test_flight.py)

## What the counters determine

| Federation | Winding-one angular wave number | Lower laboratory frequency with active clock | Across both 99% intervals, rounded outward |
| --- | ---: | ---: | --- |
| 20 cells | 0.785398 | 0.443954 | [0.43600, 0.45263] |
| 80 cells | 0.392699 | 0.739439 | [0.72858, 0.75144] |
| 320 cells | 0.196350 | 0.841264 | [0.82288, 0.86071] |

Fresh Ramsey banks use the (g,e) and (g,f) pairs separately. The active turn gives frequencies \(\gamma\) and \(2\gamma\) against the same blank. For one admitted period the matter amplitude is attenuated by (1/4). The complete clock/position law of the port circuit in this chart is

\[
\omega_\pm(q)=\mu\pm\epsilon(q),\qquad
\mu=3\gamma/2,\qquad
\cos\epsilon(q)=\cos(\gamma/2)\cos q .
\]

The offset \(\mu\) is measured against the parked excitation. At zero winding the injected middle ray occupies the lower branch only. The upper frequency there follows from the independently calibrated upper rung. Subtracting the offset gives the frequency of the envelope. The stored laboratory phase retains it. The equal-energy critical setting has \(\gamma=0\) and the two phase branches are \(\pm|q|\) throughout the enrolled band. On the active lower branch all three nonzero-winding squared frequencies lie below the positive squared rest frequency, ruling out a positive kinetic slope there. The proof relates the signed change in squared laboratory frequency to the measured rest and envelope phases. [Clock-frequency implication](FlightRecords.lean) · [Real-port propagation and independent temporal recurrence](./__main__.py)

The localized launch supplies all windings. The joint terminal detector measures both quadratures against the parked arm at stops 0, 1 and 2. Phase inference uses the three complex returns, the separately measured two-gap clock, the initial emission probability and the known survival of the actual instrument. In each of two simulated labs, each bank contains \(2^{34}\) draws from the finite outcome law. The six outcomes are both analyzer signs, an accepted orthogonal result, a divider refusal, a wire timeout and no emission. The shared 99% bounds cover the calibrated phases and signed quadratures in both labs. On 320 cells one period of wiring completes with probability 0.99939746. The original-start moving probability after one period is that number divided by 64; the parked half of the emitted amplitude bypasses the two dividers. [Counting record and calibration](results.json)

The original flight calculation gives equal outgoing populations in the lower and upper excited rungs after one completed period. A separate terminal readout tests that calculation directly. At launch every moving excitation reads one rung. After one period on 320 cells the two simulated labs give 1.50017 and 1.49953 rungs per arriving excitation, each within 0.00409 rungs of its population mean at simultaneous 99% coverage. The expected value is three halves. Each bank retains all 16,777,216 starts, including every bypass, refusal, timeout and non-emission. The polarization filter has energy-commutator norm γ/2. The guide can therefore change the source’s measured energy. [Terminal design](terminal_energy/DESIGN.md) · [Complete terminal counts](terminal_energy/results.json) · [Full-pair energy identity](test_flight.py)

For the separate-material release in the pin nomination, an isotropic remote stock \(P_b/3\) is fixed under every sector-preserving local turn. Conditioning on any public settings and iterating proves the same result for any length of booking history on that stock. The complete source checks all 60 edge orientations at both settings, with maximum matrix error below \(3\times10^{-16}\). A deliberate exchange transfers the polarized source and gives a unit polarized readout at zero contrast. These controls concern the ordinary remote material; the recorded comparison stocks supply the other flight experiment. [Ordinary delivery check](source.py)

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_09.emission_flight --check
~~~
