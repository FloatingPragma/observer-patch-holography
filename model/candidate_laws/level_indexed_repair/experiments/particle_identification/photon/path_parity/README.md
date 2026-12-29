# Can a single released unit read two independent phase signs?

**From source 1940, one unmarked release reports whether two switch settings agree with success ½, ¾ or 1.** The three results follow the number of switches actually encountered. When two alternative paths are available and each flight uses only one, even the complete set of payment and closing records gives chance success. On a rerouted apparatus the same single release can visit both switches in sequence. Observer 328 then receives every equal-setting flight and observer 1850 every unequal-setting flight. [Experiment plan](PLAN.md) · [Paid books](books.json.gz)

### Preparation and positive controls

Every scientific release starts at 1940 and makes the original angular source payment to 2035. The first six-site circuit selects the line. Two later switching cells implement the independently chosen binary settings $a,b$. Changing $a$ changes ready doors only at 1877 and 1884. Changing $b$ changes them only at 1841 and 1845. The earlier routing archive independently calibrates both entrance-to-exit permutations at both settings. Here the two switches are prepared lossless routes. Each alternative is physically installed before launch. The experiment uses a different downstream instrument from the angular flight ending at 160. [Earlier switch calibration](../routing/README.md)

All four settings 00, 01, 10 and 11 receive equal enrollment. Each scientific exposure admits exactly one extra unit; every other working register begins with at most one. The native labels are zero and no controller reads a route or funds another transfer during the flight. Each subsequent positive payment advances the sole surplus until a vacant receiver takes it. Four independent closing payments then let 1898, 1861, 328 and 1850 count net arrivals through a positive event on their own clocks. Their net science receipts sum to exactly one on every funded trial, and zero in every blank. The reader matches both ends of every payment.

| Mounting and first route | Terminal for 00 | 01 | 10 | 11 | Fraction issuing at both switches | Best agreement/ disagreement reading |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Separate paths, toward $a$ | 1898 | 1898 | 1861 | 1861 | 0 | ½ |
| Separate paths, toward $b$ | 1850 | 328 | 1850 | 328 | 0 | ½ |
| Permit the usual $a$→$b$ connection, toward $a$ | 328 | 1850 | 1861 | 1861 | ½ | ¾ |
| Connect the other exit of $a$ to the second entrance of $b$, toward $a$ | 328 | 1850 | 1850 | 328 | 1 | 1 |

Starting toward $b$ leaves the second row unchanged on all three mountings. The single-route calibrations read the local bit perfectly in every case. Combining two distinct releases on matched fresh copies, one on each separate path with the same hidden settings, also decodes parity exactly. That comparison uses two source payments. In the last table row the receiver reads parity from **one source payment**, whose two successive switch encounters appear in the paid journals. Both readings are positive controls for the counters.

### The finite distinction

For an ordinary single surplus, consider its first access to either setting. Until an issue reaches a door whose preparation depends on the other setting, every prior issue and receipt is invariant under flipping that other bit. This follows inductively from the native local issue rule. The decision to stop before that second access is also invariant under the flip. With two independent fair bits, such histories have equal even and odd probabilities. Histories reaching both settings can succeed at most once per trial. Thus for a receiver with no other channel from the settings,

$$
 P(\mathrm{correct})\ \le\ \frac{1+P(\mathrm{access\ to\ both})}{2}.
$$

The argument allows either order, repeated visits to the first switch, correlated instrument noise independent of the settings, and arbitrary processing of the complete resulting journals. The independent reader enumerates the two-bit decision trees and separately scores the terminal identity, the four receivers’ books, and the complete settled-and-closed books. All three observables attain the same bounds in the table. It retains all trials. A decision conditioned on detection, a settings-dependent source, a later funded query to the unused switch, or a second channel carrying its setting requires separate accounting. [Independent reader](read.py)

**Prediction for a coherent path experiment.** A balanced single excitation in two coherent paths can acquire local phase factors $(-1)^a$ and $(-1)^b$ and then recombine. The two ideal output probabilities are $[(-1)^a+(-1)^b]^2/4$ and $[(-1)^a-(-1)^b]^2/4$. They recover parity with certainty. For a normalized two-path input with off-diagonal element $c$, a balanced analyzer with an independently aligned reference gives success $1/2+|c|$. This relative-phase comparison needs no nonzero mean field on a number-one input. A genuine test requires a calibrated coherent splitter, two phase-only controls, common-mode recombination and a bound on settings information reaching the receiver by another route. The current physical switches steer a single unit and preserve its paid route. The controls establish exactly how a perfect truth table can arise from serial steering and how well its single-path counterpart performs. They leave the excitation's electromagnetic polarization and field quantum open.

Run `python3 -IBS read.py` for the standard-library check and `python3 -IB acquire.py` in the simulator environment to repeat all 48 trials. The two physical Level 202 collars of widths 16 and 17 agree, and no science or closing payment reaches the collar boundary. Unvisited exterior working stations can remain parked. [Native acquisition](acquire.py)
