# Can a distant timetable supply work to a released quartet?

**Yes under the registered schedule.** Changing only the order beyond the range of any arriving stock changes the electric readings near the launch, even at the same completed number of local visits. On the family of finite trees with unrestricted priorities and record horizons, there is **no upper bound independent of tree size and wait** on the cumulative signed work of switching the active contacts. The [derivation](WORK.md) uses four adjacent charges, a distant chain of priorities and a lower bound on the probability that all four end far apart.

[Plan](PLAN.md) · [Original generator](../../SPEC.md#the-local-comparison) · [Five-sweep experiment](schedule.py) · [Records](schedule.json) · [Checks](test_switch.py) · [Earlier small tree](../registered_persistence/SIZE.md)

## What the observers see

Imagine four neighbouring stations. From each one, a line of empty stations leads outwards. The four starting stations carry the [same compact signal](../registered_persistence/SIZE.md#a-bound-independent-of-the-walls) on every run. A station reports an occupied address, its signed link readings and, on other copies, the sign of an exchange with a neighbour. All four starting stocks can leave. Every run counts. Nothing is read on the way.

Use the same tree of 8,192 edges and the same initial prices. The only ordering changes start at least twelve arm links out. After five sweeps no stock has travelled beyond ten arm links. The order of visits on all reachable edges is the same. What changes is how many waits each observer includes before repeating that order. The waiting intervals matter because the electric phases keep advancing on every link. This experiment compares **equal visit counts**. The elapsed matched record counts differ. A priority is not a measured duration.

| Layers per sweep | Matched counts at stop | Mean sum of squared link readings | Probability sum exceeds 80 | Cumulative signed work |
|---:|---:|---:|---:|---:|
| 3 | 15 | 48.2154 | .09315 | −1.00224 |
| 100 | 500 | 24.2749 | .00363 | −1.20092 |
| 8,143 | 40,715 | 52.0520 | .12345 | +1.95413 |

The first matched setting costs 19.182889 bridge work units. Compare the final electric squares and the exchange signs just before the same setting starts again. The difference equals the sum of work changes at all switches, since the mean is conserved between them. This is a model comparison with supplied continuing clocks and assigned contact orders. No controller or laboratory was observed paying that bill. The tree is constructed, with no claim of that order in a sphere archive.

## What fails in the general argument

The earlier work proposal would bound mean diameter by 108 times the initial generator mean plus a uniform allowance for switching, both in phase units. The [counterexample](WORK.md) finds arbitrarily large sweep counts n and finite trees on which the probability of diameter at least 2n/3 exceeds 1/16. The work in bridge units exceeds n/432 minus the fixed starting price. An increasingly long interval between sweeps can bring the electric phases arbitrarily close to their starting values. Part of the signal then travels outwards coherently despite the increasing electric cost. The actuator implicit in the switch schedule would have to supply the difference.

For any fixed aperture this gives a schedule and a stop with **less than 93.75% retention**. The earlier 94% size target therefore cannot hold uniformly over unrestricted ordered trees. It was a research benchmark, never a published requirement of the row. A fixed priority cap, a specified archive, a typical distribution of priorities or a separately established finite operating horizon would require its own estimate. The [finite-window bound](../registered_persistence/SIZE.md) and the [all-wait private answer](../registered_persistence/README.md) still hold on their stated domains.

## Which small change helps?

**Charge the phase once per local visit.** In the first control use the same two-site exponential but include the electric square only on the edge being visited. The phase on edge e commutes with every exchange on other edges. Move those phases to the end of a sweep. This leaves the [local blocks](WORK.md#the-phase-of-a-sweep) at r = 0 on every visit and one exp(−iD) per sweep. Extending the remote priority chain now has no effect on this experiment. The mean sum of squares is 51.6861 and the probability above 80 is .11972 for all three orders. The same one-link calibration and protected booked current service remain available. This control removes the remote delay effect. It supplies no proof of bounded accumulated work under repetitions of the remaining local order.

**Hold all original exchanges active.** In the second control use H = D + g Σ(I−S) over the whole enrolled tree at once. No new coefficient, balance or tag is needed. There are no switches. Every exchange contribution is positive semidefinite, so the same Gauss comparison bounds mean diameter by 108 times the launch mean for every exposure. For this launch the four arm edges cost 4g, the two lower-colour edges cost 2g together and the alternating colour edge costs 2g. The bound is 6 + 864g links. This first-moment implication is uniform in apparatus size but coarse. The one-contact code is unchanged. The [registered range control](../../SPEC.md#three-terminal-comparisons) already detects an arrival two contacts away after one exposure under simultaneous exchange. It excludes treating that exposure as the old one-neighbour clock step. [Occupied contacts](../occupied_exchange/README.md) also test this alternative against the other rows.

These controls isolate two different obligations. A local comparison must specify what a wait costs. A claim of energy conservation must account for which interactions actually change. No alternative is promoted here.

## Reproduce

Run from the research repository root. The full independent replay also checks all 194,481 separated amplitudes at the end of the ten-sweep calculation. Use a single BLAS thread on small arrays if needed.

    m=model.candidate_laws.reciprocal_seam_v4.research.switch_work
    for t in schedule flight independent; do python -B -m "$m.$t"; done
    python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/research/switch_work
    (cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/research/switch_work/Work.lean)
