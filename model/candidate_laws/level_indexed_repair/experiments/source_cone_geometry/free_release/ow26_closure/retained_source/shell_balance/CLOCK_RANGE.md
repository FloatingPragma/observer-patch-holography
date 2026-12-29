# One local clock interval encloses a return through all three source sites

After its 26th receipt, W sent a grant. B received it, then A, then B again. It later reached C, returned via B, and became **W's 27th receipt**. W is the exterior observer whose physical name ends in 788144. On this diagnostic copy W's returning word carried the supplied B and C markers. The unmarked copy took the same path.

| Position along the paid path | Observer's own receipt |
|---|---|
| 27, 39, 49 | B15, A11, B16 |
| 51, 53, 55 | A12, A13, C15 |
| 65, 67, 76 | C16, B17, W27 |

Each number in the first column counts matched payments after W sent the probe. Each number in the second column belongs to the named observer. The [independent reader](clock_range.py) reassembles the path and verifies every local number up to W's first return. No other observer had to synchronise a clock to W.

### A measured constraint on clocks

Three complete local intervals fit **one after another** between W26 and W27: B15–16, A12–13 and C15–16. In any common dating of these events that preserves their paid causal order, the sum of their assigned durations is at most the duration assigned to W26–27. At least one of the three takes at most a third of that W interval in the common account. Four stationary, co-moving observers who assigned the same positive time to every receipt interval could not reproduce this ordering in a flat laboratory. Local receipt counts remain exact on each observer's own clock. Their readings determine neither a universal tick length nor a modular-to-SI calibration.

### A bound on two distances

Suppose the observers describe W, A, B and C as fixed sites in one flat inertial laboratory. Each leg can carry information no faster than $c$. Write $\rho_{ij}=r_{ij}/c$ and let $\Delta_W$ be the actual proper duration of W26–27. Constant period at W over other intervals is unnecessary. The clock origins, fastest available route and time spent waiting at each relay can all remain unknown.

Take the recorded itinerary W→B→A→B→A→C→B→W. Each leg uses at least its endpoint separation in light time. Even discarding the extra residence at A and C gives

$$2\rho_{WB}+3\rho_{AB}+\rho_{AC}+\rho_{BC}\ \le\ \Delta_W.$$

Since $r_{AB}+r_{AC}\ge r_{BC}$, **$r_{WB}+r_{BC}\le c\Delta_W/2$**. This bounds the sum of two physical separations from one actual receiver interval. W's distance to C is also at most this sum. Arbitrarily slow relays only tighten the available travel budget. If W can calibrate that particular interval in seconds, this immediately gives the bound in metres. A positive lower bound or a unique distance needs more information about transit or handling.

For example, assigning **one Planck time to this W interval** gives $r_{WB}+r_{BC}\le \ell_P/2$. In that reconstruction at least one of the three enclosed local intervals lasts at most a third of a Planck time. This illustrates exactly where the chosen SI calibration enters.

The same records give a joint budget. Let $\delta_B$, $\delta_A$ and $\delta_C$ be the three complete local intervals above, expressed in the stationary laboratory's time units. Preserve those intervals whole and bound travel only between them. Then

$$2\rho_{WB}+\rho_{AB}+\rho_{AC}+\rho_{BC}
  +\delta_B+\delta_A+\delta_C\ \le\ \Delta_W.$$

These are finite implications for a specified reconstruction. The experiment identifies the actual clock events on their hypothesised legs. Applying them across moving sites or a curved region requires the corresponding time-of-flight metric and clock comparison. [Checked inequalities](ClockRange.lean)

### What a return proves about the source

On a quiet bank, at most one unit is stored at each working home. Inject one extra grant. After each payment the stock still equals the original holdings plus the travelling grant at its current site. A home can forward it only if the home already held one unit before launch. This induction holds for every choice of doors and for a path that revisits the same homes. The return through B and C thus **certifies that both were occupied at launch**. This inference uses the measured route and the finite `payer_was_filled` theorem. It needs no spacetime assumption.

The native control changes just the opening work at the tested sites. With B vacant the original payment sequence ends at B on edge 27. With C alone vacant it ends at C on edge 55. W receives a fresh return only when both sites start occupied. The unchanged prefixes, local task prices and swapped diagnostic labels agree on two collars. [Vacancy controls](marker_flights/vacancy/README.md)

W's echo was its sixteenth admission after four completed exterior sweeps. The two opening work profiles A+B and A+C respectively gave local job prices (1,1,2) and (1,2,1) at the three homes. At the driven echo openings both gave (1,1,1). The probe can therefore supply a clock and range comparison on that instrument. Testing how gravity changes when one stored unit moves from B to C needs an independently measured source contrast that survives until release. An exterior probe that stays clear of those stores could test that response. [Native shots, clock records and controls](marker_flights/README.md) · [Three-preparation mass test](SOURCE_SWAP.md)

Run `python3 -ISB clock_range.py` here and `lake env lean /path/to/ClockRange.lean` in the RER Lean project.
