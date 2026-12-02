# Can a finite work reservoir pay for the weak turn?

On two Level 202 formations, a driven local weak turn has a testable energy consequence. Suppose the lower and upper readings differ in energy and the only apparatus paying that difference is a weight with nine equally spaced rungs. Across all nonzero gaps of either sign, coherent weight preparations and energy-conserving gates, the maximum two-station fidelity is cos²(π/10), or **0.904509** rounded upward. The reference is the released stock's original partner. Reading both stations along Z alone can give perfect sign reversal under either explanation.

## Preparation and readings

The [source selection](../core_bookings.py) takes the first and last eligible endpoint pairs in the radius-64 Level 202 booking. Their offsets are (1597149965, 1597149967) and (1597173462, 1597173463). Their formation loads are (2, 0) and (0, 2). For each, the [strict write](../../../../../experiments/joined_seam/replay.py) and the trace over its written collar give the weak singlet. Two subsequent quiet services per endpoint restore the weak code with its reference intact. The verifier checks the [booking receipt](../core-bookings.json), both exact write columns and the full quiet-return identity. Both stations retain their quantum shares until readout.

On a matched replica, drive the lower-address endpoint with six repetitions of the positive π/6 command at port 1. The source of this command is the [signed port construction](../../../coupled/make_tables.py), evaluated by the [calibrated weak turn](../../row_01/regional_moments.py). The port-1 weak unit vector $w$ is equatorial. The rank-one projector $P=(I+w\cdot\sigma)/2$ gives $U=\exp(-i\pi P)=I-2P$. Thus each Z eigenstate goes to the opposite one with a specified phase. This repeat word and the weight coupling are supplied interventions. The archived runs contain the strict and quiet services.

For tomography, run all nine ordered pairs of X, Y and Z settings on separate replicas. Each station reports minus, outside or plus in its aligned frame with the [local weak analyzers](../../row_04/free_meter.py). A third observer reports the final weight rung. Every setting has 81 outcomes including zero-probability readings and blocked transfers. Marginalize all rungs when scoring the turn. For analyzer axes $i,j$, let $C_{ij}$ be the mean product of signs, scoring outside as zero. Let $R_{ij}=\mathrm{tr}(\sigma_i U\sigma_j U^\dagger)/2$. The singlet projector expansion gives the fidelity to the ideal turned pair as $F=(1-\sum_{ij}R_{ij}C_{ij})/4$ on this two-weak-stock support. The program checks this reconstruction against the direct projection for each arm.

## Isolated weight and sharp bound

The [registered work probe](../../../v3/thermal_probes/work/work_probe.py) supplies rungs $0,\ldots,8$, at spacing $\Delta>0$, and its sharp initial rung is 2. Here the weight also admits coherent superpositions, with an independently supplied phase reference during preparation. Assign energy zero to upper and $d\Delta$ to lower. The reservoir arrives independently of the formed pair. The gate acts only on the driven two-level stock and the weight, commutes with their total energy, and leaves the partner untouched. Possible controller work outside these registers violates the isolation premise.

For integer $d\ne0$, a switch from upper to lower at rung $n$ must deposit the weight at $n-d$. The reverse switch must reach $n+d$. Take first a pure weight with amplitudes $b_n$, extended by zero off the ladder. For final rung $k$, the ideal-reference projection receives only the two switched amplitudes. Each weighted transition matrix element has magnitude at most one, so

$$
 F \leq \tfrac14\sum_{k=0}^8 (|b_{k+d}|+|b_{k-d}|)^2.
$$

The map on the right is the adjacency matrix of disjoint paths of rungs separated by $|d|$. The longest has $m=1+\lfloor8/|d|\rfloor$ vertices. On a path of length $m$ vertices, the sine vectors with components $\sin(j\ell\pi/(m+1))$, for $j,\ell=1,\ldots,m$, have eigenvalues $2\cos(\ell\pi/(m+1))$. The maximum squared norm therefore gives $F\leq\cos^2(\pi/(m+1))$. Convexity extends the bound to mixed independent weights.

The gate attains equality. Apply $U$ on each resonant pair $\{|\mathrm{upper},n\rangle,|\mathrm{lower},n-d\rangle\}$, fix each unpaired boundary state and prepare the positive normalized sine vector on a longest path. Both ideal-reference amplitudes then add with equal phase at every final rung. The same gate can conserve code charge when the reservoir is assigned $Q(n)=-\mathrm{sign}(d)\lfloor n/|d|\rfloor$ in units where lower has charge −1. A phase-coherent superposition across different charge labels requires a charge reference for that preparation. The upper bound allows arbitrary coherent preparations, including this attaining one. A component gap assigned to the gate and the countercharge labels are calibration inputs.

| Hypothesized absolute gap in rungs | Maximum entanglement fidelity to the six-pulse turn |
|---|---:|
| 0 | 1 |
| 1 | 0.904508497187 |
| 2 | 0.75 |
| 3 or 4 | 0.5 |
| 5 through 8 | 0.25 |
| Greater than 8, or any noninteger gap | 0 |

With a noninteger gap no pair of opposite signs has equal total energy on an exactly equally spaced ladder. With zero gap the ordinary turn can preserve energy while the weight idles. Charge exchange for a powered turn belongs to its drive.

## Deciding records

Start at sharp rung 2 and assign $d=+1$. The ordered (candidate sign, partner sign, final rung) readings are (−, −, 1) and (+, +, 3), each with probability ½. Assigning $d=-1$ exchanges the two final rungs. The weight records the gap sign under the resonant exchange calibration. Its distinct final rungs also distinguish the switched alternatives, leaving reference fidelity ½. A Z phase appended to the gate gives identical joint Z and weight readings on every preparation but changes the transverse sign correlations. At the one-rung optimum, dephasing the initial weight reduces fidelity from 0.904508 to 0.490451.

For the finite-sample decision, use a shared random schedule. On each independent preparation it selects the axis pair $(i,j)$ jointly with probability $|R_{ij}|/L$, where $L=\sum|R_{ij}|$. Each station applies its assigned setting. Score the sign product times $\mathrm{sign}(R_{ij})$. Each score lies in $[-1,1]$ and $F=(1-L\,\mathbb E[\mathrm{score}])/4$. Use the midpoint of 1 and the largest nonzero-gap fidelity, **0.952254**. For independent repetitions with the declared preparations, settings and ideal analyzers, Hoeffding's one-sided error bound is $\exp[-2N(1-F_{\max})^2/L^2]$ for either decision. Here $L=3.683282$ and 3,426 repetitions bound each error by 1%. A powered control applies $U$ directly at fixed weight, which violates stock-plus-weight energy conservation for every nonzero $d$.

The [receipt](receipt.json) gives two seeded replica comparisons with 3,426 draws per arm per birth. The powered turn gave linear estimates 0.98483 and 1.00311. The optimized one-rung stroke gave 0.90527 and 0.91065. The linear estimator can exceed one on a finite sample. These draws test the reader on the calculated laws. The isolation assumption and the energy spacing have no independent measurement on these archived births. The experiment distinguishes closed energy accounts for an internal transition. A rest energy relative to a vacancy, an inertial response and the 511 keV scale require other readings.

## Reproduction

From the repository root, the two `--outcomes` examples emit all 729 joint probabilities per arm for a one-rung and a half-rung negative gap. The arms include the coherent preparation, its dephased control and each sharp rung. Use `--outcomes=GAP` for signed fractions and scientific notation.

```sh
package=model.candidate_laws.reciprocal_seam.openwave.row_02.finite_work_reference
python -B -O -W error -m "$package.measure" --verify
python -B -O -W error -m unittest "$package.test_finite_work_reference"
python -B -m "$package.measure" --outcomes=-1
python -B -m "$package.measure" --outcomes=-1/2
```
