# Local polarization after a free release

$$
K_j(e,s)=W(e,s)P_j,\qquad
p_{+}(\rho)=\frac{1+\operatorname{tr}\rho^2}{2},\qquad
\big|p_{+,n}-p_{+,0}\big|\le 2n\,9\sqrt{1-f}+4\sqrt{\eta}.
$$

At a port, $p_+$ is the positive-sign probability when two independent copies share a posted booking history. The occupied sector has dimension three at each addressed endpoint. $f$ bounds each joint Bell-pass probability from below against the specified one-register turns. $\eta$ bounds the launch weight outside the occupied sector. A cell observer posts the appointment after $n$ completed bookings. Each port retains its own preparation and terminal signs.

**Scope**: The calculation establishes finite persistence of one spectroscopy-prepared polarization on the homogeneous 12-port Mamenas–Visser cell with matched histories, independent copies and stationary local services. Electron identification, binding energy, continuum lifetime and dynamics on other carriers require separate evidence.

## From the law to a reading

The two endpoints receive the product of the one-register channels. In the occupied sector each endpoint undergoes a unitary rotation. The donor prepares one pure qutrit and uniform triplet material at every other port. Every finite word of the posted services preserves their purities. Thus the terminal plus probability is **1 at the launch port and 2/3 at each of the other eleven ports**, including exposures beyond 150. The result holds for any pure donor orientation, rotation angle and service order. Removing the polarization gives 2/3 at all twelve ports. One excitation suffices. Its fixed-axis spin projection can and does change. [Endpoint operators](https://github.com/FloatingPragma/observer-patch-holography/blob/2b09a4b32adf80fc0da71e1bde102c001009fdea/model/candidate_laws/mamenas_visser/candidate.py#L105-L150) · [Donor and detector](https://github.com/FloatingPragma/observer-patch-holography/blob/2b09a4b32adf80fc0da71e1bde102c001009fdea/model/experiments/mamenas_visser/__main__.py#L110-L149)

The channel test prepares a Bell pair between each port and an isolated reference. The normalized joint Choi state has trace distance at most $\sqrt{1-f}$ from the pure target. Every normalized two-port input with reference can be obtained by a reference map of operator norm at most $\sqrt 9$ on the Choi input. One contact therefore differs operationally by at most $9\sqrt{1-f}$ on the occupied input. Telescoping with the ideal service on the earlier steps keeps each input used in this comparison inside that sector. Two independent terminal copies add the factor of two. Projection of the raw launch at both appointments contributes $4\sqrt{\eta}$. The Lean file checks the accumulation and threshold implications given their one-step bounds.

Both copies share the booking orientations and fresh comparison signs. A terminal receiver commits twelve plus counts. It resolves an address only if exactly one lower bound exceeds $5/6$ and eleven upper bounds fall below it. The launch and held decoders take only these counts. The auxiliary fixed-axis reader has the donor address. The raw file retains sign tapes, sector and terminal bank totals. Its large binomial and multinomial banks are seeded **draws from computed probabilities**. Labs A and B are independently seeded instances of the same simulator.

## Outcomes and controls

| Model or comparison | Terminal consequence |
| --- | --- |
| Native service | The decoder recovers the launch port for all 60 source orientations in each lab at 0, 1, 11, 37 and 150 bookings. |
| Calibrated inference at 150 | Launch draws, Bell and sector banks imply a home lower bound of 0.95456 and background upper bound of 0.71790. Independent terminal draws give 0.98893 and 0.68386. Bounds round outward and have at least 99% simultaneous coverage under the sampling model. The exact native probabilities carry the scientific claim. |
| Exchange endpoints with probability 1/4 | Joint Bell probability 7/9. At 11 bookings the labs resolve 23/60 and 25/60 launch addresses. At 37 and 150 both resolve zero. |
| Coherent half exchange | Joint Bell probability 5/9. The historical control covers calibration at one active edge. |
| Erase both serviced spins into their occupied triplets | Joint Bell probability 1/81. At 37 and 150 both labs resolve zero addresses. Under uniform bookings an untouched home has probability $(5/6)^n$. The ideal matched-history home-plus ensemble mean is consequently $2/3+(5/6)^n/3$. |
| Change only the local turn | The copies co-rotate, so the purity result survives. It tests transport and loss of polarization. The direction and rate of turning require the separate spin reader. |

A uniform host provides a blank. A displaced or erased polarization can return a wrong or unresolved address. A source-sector failure, a failed Bell match or an unresolved address can defeat the recorded inference. Changed-law arms share the native tape to compare identical imposed appointments. Autonomous rebooking under a changed law is outside this test.

The joint error allocations are 0.004 for 240 Bell banks, 0.001 for 120 launch-sector banks and 0.005 for 23,400 terminal means. The first two use exact one-sided zero-failure binomial limits. The simultaneous Hoeffding radius for a terminal mean is 0.011067. The intervals describe ideal simulated instruments. Physical implementation errors need separate calibration.

## Reproduction and inspection

The pinned candidate implements the unitary and its product completion. The historical `channel.py` forms Bell projectors on the actual joint Kraus outputs. Its `flight.py` computes terminal probabilities, samples histories and decodes counts. The compact check reconstructs the intervals from raw arrays, checks every native address, the two final failures and the three Bell controls. Its imports are `argparse`, `json`, `math`, `fractions` and `pathlib`. The full author replay uses NumPy, SciPy and the pinned carrier, donor and endpoint modules. [Small offline check](headline.py) · [Published law](https://github.com/FloatingPragma/observer-patch-holography/blob/2b09a4b32adf80fc0da71e1bde102c001009fdea/model/candidate_laws/mamenas_visser/candidate.py)

OpenWave's public stability display shows the eleven-record Interval Echo preparation. The source freeze supplies the Mamenas–Visser calculation and its raw banks. [Public stability display](https://floatingpragma.ai/oph/simulation/openwave/row-4/) · [Standing decision](https://github.com/openwave-labs/openwave/pull/754)
