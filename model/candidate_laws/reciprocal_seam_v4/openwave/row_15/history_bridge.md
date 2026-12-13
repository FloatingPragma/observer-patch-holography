# Which delay calibrations survive opening the bridge?

**The three-delay choice works throughout sector 1. It fails on the full guide even if we require agreement only at the two ends.** The obstruction comes from a different sector. One isolated product combination at 5.992313 reaches a joined line priced by the delays at .693511. Continuous transport of its initial price would give 6.976696.

[Checks](test_history_bridge.py) · [Bridge path](bridge_path.md) · [Endpoint comparisons](test_joined_delays.py) · [Source calibration](joined_action.md)

## The two readings

Use the [same six holders](local_join.md) from 1557806156 to 1557804864, release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the electric cost throughout the three counts. The simulated controls vary the strength r of the third exchange between a wait (0) and its registered value (1). Only these endpoints are used as physical comparisons. Intermediate values define the path for a proposed calibration.

On each stationary input v with return phase exp(−iq), q in [0,2π), supply coherent delays with no surviving time label. The first two visits A and B are fixed. Read three port frequencies

    p_j = ‖v + exp(i k_j/3) A v + exp(2i k_j/3) B A v‖² / 9,
    k_j = q + 2πj,    j = 0,1,2.

Select the largest frequency and its k_j in [0,6π). An adjacent comparison a averaging the three successive overlaps independently gives p_j = (1 + 2 Re[exp(i k_j/3)a])/3. The registered clock, phase standard and choice of window matter. At isolation this procedure returns the two individual prices added together for **all 19 sums on the 36 inputs**, including every superposition within a repeated sum. The [matrix checks](test_joined_delays.py) bound the winning margin above .019. An arbitrary nonstationary input requires a stationary label measurement first.

Let b₀ through b₅ be the six short isolated lines in increasing order on either triple. Use the prescribed mirrored embedding V, with all electric writes. Compare Y = V(b₅ ⊗ b₅) and T = V(b₄ ⊗ b₅ − b₅ ⊗ b₄)/√2 at isolation. At the joined end prepare the continued rays separately. No finite-rate adiabatic transport is assumed.

| Ray | Setting | Port 0 | Port 1 | Port 2 | Selected price | Continued from isolated sum |
|---|---|---:|---:|---:|---:|---:|
| Y | Wait | .12291 | .44804 | .42904 | 6.869886 | 6.869886 |
| Y | Joined | .11367 | .64231 | .24402 | 7.551256 | 7.551256 |
| T | Wait | .49072 | .29148 | .21781 | 5.992313 | 5.992313 |
| T | Joined | .93190 | .03429 | .03382 | .693511 | 6.976696 |

Absolute error .001 per frequency preserves these four winners. The delay prescription assigns Y one turn more than the [source path](bridge_path.md) at both ends. Agreement with additivity on Y alone would miss T.

## What the obstruction requires

Use the sectors 3N + R of [the six-holder action](joined_action.md#deriving-the-finite-action). Here N sums neutral-rank transpositions and R reverses the path. Sector 1 contains Y. Sector 5 contains T. The latter is a **simple line in its own sector** throughout the bridge path. Its full-space degeneracy at isolation does not license a change of branch. The full sweep depends analytically on r and is simple at the joined end. Thus it is simple away from isolated points by its discriminant. A continuous Hermitian generator commutes with N and R there and by continuity everywhere.

On the continued T line the price slope lies between zero and π/2. Indeed i U†∂ᵣU is an average of unitary conjugates of (π/4)(I − S). Thus the price starting at 5.992313 must end between 5.992312 and 7.563110. Only 6.976696 fits the measured endpoint phase inside this range. The three delays instead select .693511.

On this line any two continuous prices representing the same return differ by a constant integer multiple of 2π. The isolated additive mean fixes this integer because T is a sector eigenline. To have the joined delay price instead would require −.290872 at isolation. Consequently no continuous full generator gives all the isolated additive means and all the joined delay choices. This conclusion uses the specified interpolation. It does not exclude other paths, a calibration based on different records, or a correction measured by a [coherent switch](bridge_response.md).

## Numerical cover

The derivative of the sweep has norm at most π/2 by the integral formula for the varying exponential. At each centre take a lower bound g on the relevant chord separation. A step h changes the sweep by at most πh/2. For T use h ≤ g/4. The separated disk retains exactly one line along the step by continuity and the normal resolvent bound. Choose the nearest phase to the preceding one and unwrap there. The test obtains g above .00025 at the centres. Other lines may coincide.

For sector 1 check the entire spectrum. Use h ≤ g/(2π) so every chord remains at least g/2. In a parallel phase convention a normalized simple ray has derivative at most π/g by projecting the differentiated eigenvalue equation perpendicular to the ray. Each unwrapped phase has slope between zero and π/2 because the bridge generator derivative is positive. Starting between .41 and 6.87, the selected prices can therefore stay inside the window. On crossing the bare angle cut, relabel the three ports cyclically.

The normalized three-delay vector has speed at most π/g + √(5/3)π/6 < π/g + .7. A difference of port probabilities has derivative bounded by twice this number. At each step also require h ≤ .99 m / [2(π/g + .7)] with m a lower bound on the smallest winning margin. This keeps every winner continuous. The test reaches the joined endpoint with g above .011 and m above .0188 at the centres. Summing the selected prices times the continued projectors therefore gives a continuous generator in this sector.

This cover uses floating-point calculations conditional on 10⁻⁹ total operator error for the endpoint propagators and compressed comparisons. The checks require basis and eigenpair residual norms below 10⁻¹². They deduct 2 × 10⁻⁹ from chord gaps. On sector 1 the possible ray error up to phase is below 3 × 10⁻⁷ by projection off a simple eigenline, within the .0001 margin deduction. The same projection at the smaller T gaps costs less than .00001 in ray norm. The test establishes a calibration comparison and leaves the physical energy identification open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_history_bridge"
~~~
