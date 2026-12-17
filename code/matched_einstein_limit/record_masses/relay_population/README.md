# Measuring an overlap repair by adding ordinary material

Two exterior observers give identical initial release records when all eight admitted overlap chains are repaired and when ordinary material is added to eight original chains. They can tell what produced that reading. A source observer adds known numbers of single loads on fresh copies, counts ordinary message deliveries, and predicts the reading of a separate exterior receiver. A second local observer can instead read the joint return records directly. This is a simulated material experiment on a previously selected circuit of 121 contacts. [Frozen design](DESIGN.md) · [Complete count banks](records.json)

## The finite implication

There are 960 communicating positions. On one of the eight returned four-owner chains let $X$ mark a partially transmitting head, let $a$ be the chance of a blank transmitting head and let $b=E[X]$. The native gate passes every blank head. On a partial head it passes a quarter of the attempts plus another quarter if the target holds a single. Let $S$ count the already present singles across the whole pool. After adding $d$ singles and uniformly mixing them, the local ordinary-message success is exactly

$$p(d)=a+b/4+E[XS]/(4V)+bd/(4V),\qquad V=960.$$

The gate census verifies this identity in both orientations. The expectation allows the head and the background stock to be correlated. All additions use the same underlying law and sufficient empty positions. The native original and repaired partial-head shares are $b_0=5/14$ and $b_1=379/1078$. For a mixture with repaired fraction $f$ the measured slope gives

$$f=\frac{4V[p(720)-p(240)]/480-b_0}{b_1-b_0}.$$

The unknown stock cancels. Matching both readings forces equal repaired fractions in this family, even if the two candidate backgrounds have different zero-dose readings. Once measured, the two contact probabilities predict the contact probability at every admissible held addition. Shortest route times and the sum of squared ranges after release then give the exterior statistic in the same clock units. [Lean identities](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/Lean/ObserverPatchHolography/EinsteinBranch/RelayPopulation.lean) · [Native gate, stocks and target sampling](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/code/matched_einstein_limit/record_masses/relay_population/material.py) · [Exterior ruler](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/code/matched_einstein_limit/record_masses/relay_population/ruler.py)

There is an independent local way to read $f$. The original four joint head frequencies are $t=(3,11,7,7)/28$. Repair preserves each single-head distribution and produces their product $u=(5,9,5,9)/28$. Scoring the measured cell against the original reference with $-\log t_j$ gives the excess

$$\Delta K=f\sum_j(u_j-t_j)(-\log t_j)=\frac{f}{14}\log(11/3)=0.09280592744 f\ \mathrm{nats}.$$

Along this family the product has the unique maximum entropy at the fixed marginals. A third local measurement, the coincidence of a partial head with a singly occupied target, supplies $h=E[XS]/V$. The complete zero-addition forecast is $a(f)+b(f)/4+h/4$. The coincidence is essential because $f$ leaves the amount of ordinary material and correlations with the target undetermined. The four-head banks and coincidence banks use independent preparations.

## What the receivers recorded

The matched ordinary preparation adds 31 or 32 singles with mean $2817616/88935$. The two calibrated additions distinguish it from full repair at every transmitting head. Across eight contacts the simultaneous intervals for $f$ lie within $[-0.031,0.033]$ on the ordinary preparation and $[0.963,1.034]$ on full repair. These are raw intervals before imposing $0\le f\le1$. The independent joint-head and coincidence readings forecast the fully repaired zero-addition release in $[0.2477110,0.2477258]$.

| Extra ordinary singles | Full repair, exterior reading | Ordinary equivalent, exterior reading |
|---:|---:|---:|
| 0 | [0.2476180, 0.2478140] | [0.2476184, 0.2478144] |
| 32 | [0.2398925, 0.2400854] | [0.2397814, 0.2399743] |
| 480 | [0.1463727, 0.1465293] | [0.1449906, 0.1451467] |

These are outward-rounded simultaneous 99% exterior intervals, in inverse squared blank-clock units. The zero-dose values agree exactly. At 32 the intervals overlap. At 480 they are disjoint, and the two-dose local forecasts are respectively $[0.1464361,0.1464724]$ and $[0.1450538,0.1450899]$. Restoring every native route gives exactly $8/13$ for the same exterior pair at every held addition and preparation. The full-network result follows by bounding all paid leg durations below by two ticks and retaining the all-blank routes.

In two additional preparations the repair flags come from the two observers' post bits on eight published 33-appointment journeys. The fractions range from $13/33$ to $16/33$. Choosing a shared appointment for all chains changes their joint stock. Choosing independent appointments preserves every local fraction. The exact ordinary-message rates then differ by at most $7.1\times10^{-9}$, below the count resolution. Both preparations leave the zero-dose exterior statistic at $1/4$. At 32 singles both exhibit a further inward change relative to the original chains. The appointment selection and intervening source repair are part of the apparatus.

Each local bank represents $2^{36}$ independent simulated trials generated from the finite law by binomial or multinomial aggregation. Each paid timing leg records the total failures through $2^{32}$ successes. All competing routes, failures, native-ticket spot checks and seeds are archived. The 99% guarantees apply separately to the complete local, exterior and individual-ticket families. The source is a measured precursor for this circuit. Giving it a gravitational mass requires its action stress and a common proper geometry at the ordinary gravitational coupling. Transferring it to the sky additionally requires independent spatial and temporal source predictions.

From the research root run `PYTHONPATH=code:. python -m matched_einstein_limit.record_masses.relay_population.measure`. From `Lean/` run `lake env lean ObserverPatchHolography/EinsteinBranch/RelayPopulation.lean`.
