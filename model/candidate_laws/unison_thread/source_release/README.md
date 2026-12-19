# Can one measured source steer a probe and change a clock?

**Yes, through contact order.** A transfer at 0–4 changes what home
12 records on its next two writes. It shifts two local field readings.
Those readings set which neighbour gets the first chance to take a
moving load. They also set the order of the rotations of a stationary
hand. One interaction accounts for both observations with the ordinary
free turn. Neither observation identifies a gravitational clock shift.

[Release plan](PLAN.md) · [Missing setting](PHASE_PLAN.md) ·
[Prediction and error bounds](ANALYTIC.md) · [Finite count in Lean](Steering.lean)
· [Clock with fixed order](clock/README.md) · [Clock and movement on
the same preparation](PAIRED.md) · [Replay](REPLAY.md)

## 1 · Same repair, controlled settings

We ran [Thread](../law.py) through consent and seal on **2,352**
prepared L1 spheres. Each setting ran again under a second legal
order. The [816 releases](view/manifest.json) use four receivers,
and the [96 stationary trials](clock/view/manifest.json) and
[1,440 paired trials](paired_view/manifest.json) use six. In each
case the receivers agree on the complete active history. Reusing
an opening in several settings does not add independent samples.

Each home advances its modular reference by $\pi/(6\log 3)$ per
write. Only the order of contacts within a write enters. We supplied
the starting loads, first ballot class, selected opening contrasts
and some closing errors. The simulator still executes every
comparison and uses its outcome. Thread feeds the **noisy** closing
back into the next order. Conditioning an error therefore changes
the experiment. The same tests on [ordinary starts](../blind_release/README.md)
ask a narrower question about predicting a first movement.

## 2a · What 12 can read

On the five-home ring 0, 4, 8, 12, 16, let 0 start with $1-s$
and 4 with $1+s$. Their first meeting gives gain $s$ at 0 and
leaves two singles. Use $s=-1,0,1$, with zero the blank. Keep a
double or vacancy at 12 for two writes, $q=+1$ or $-1$. Another
home carries the opposite deviation. In the release experiment it
is 79. In the paired experiment it is 13, so the experiment can
also end in a read of the original hand at 12.

The first closing $C_s$ on 0–4 shifts by $s$. The even electrical
cost $(C_+^2+C_-^2-2C_0^2)/24$ is $1/12$ in all 272 matched release
triples, to $2\times10^{-16}$. The simultaneous first closings at
12 are unchanged. The common measurement error cancels in the
paired cost. A single noisy square has no such interpretation.

### Forecast a missing setting

At the second close 12 records the two complex block traces $R_s$
of corner 0. Use the negative and blank settings to predict the
positive setting. The central impulse rotates the two blocks on
the shared loop by the supplied angles. The common additive errors
cancel under differencing. Component by component,

$$
 R_+ = R_0 + (e^{i/9},e^{-i/6})(R_0-R_-).
$$

For $\Delta R=R_+-R_0$, add
$(2/25)(2\,\mathrm{Im}\,\Delta R_3-3\,\mathrm{Im}\,\Delta R_2)(1,-1,0)$
to the blank outward closings toward 8, 16, 15. Sort by descending
$q$ times the new readings. For an isolated probe the first, second
and third destinations have probabilities $4/8,2/8,1/8$, with
$1/8$ for no departure. Given the three fresh comparison directions,
the first success determines the recorded movement. The directions
are additional inputs only for this last check.

Across [all 272 predictions](report.json), the largest errors in the
two traces and three closings were below $5.4\times10^{-15}$ and
$9\times10^{-16}$ respectively. Every ranking agreed. All conditional
first movements agreed. Omitting the phase shifts gave errors up to
0.037 and 0.056. Retaining the blank ranking gave the following misses.

| Settings | Triples | Wrong ranking | Wrong movement with the directions known |
|---|---:|---:|---:|
| Narrow closing errors | 96 | 80 | 26 |
| Wide closing errors | 96 | 0 | 0 |
| Original closing errors on the calibration opening | 16 | 0 | 0 |
| 32 further starts with ordinary angle magnitudes | 64 | 1 | 1 |

This is a prediction between matched laboratory histories. A lone
observer on the positive run does not also have the negative and
blank runs. The [ordinary local forecast](../blind_release/README.md)
uses only that home's earlier readings as predictors.

### A step toward either side of the source

Count the **first** departure on write 3. The ring outlets 8 and 16
are one adjacency closer to the pair. A step to 15 is off the ring.
The table gives counts for each probe sign in the calibration run,
with six error permutations and eight equally weighted offer directions.

| Preparation | To 8 | To 16 | To 15 | Stay | Toward either |
|---|---:|---:|---:|---:|---:|
| Narrow, blank | 14 | 14 | 14 | 6 | 28/48 |
| Narrow, $qs>0$ | 24 | 6 | 12 | 6 | 30/48 |
| Narrow, $qs<0$ | 6 | 24 | 12 | 6 | 30/48 |
| Wide, every setting | 14 | 14 | 14 | 6 | 28/48 |

Reversing the charge exchanges the preferred outlet. Merging the
two outlets hides this large signed effect. The small increase
$1/24$ then looks identical for both charges. On the same calibration
opening with its original closing errors, all three source arms give
5/8. On the 32 additional starts changing the source altered just
one departure in the 64 comparisons against the positive setting.
The [Gaussian calculation](ANALYTIC.md) predicts an expected increase
above 0.000058 for the exceptional initial pulse band with fresh
second-close errors. It gives no such lower bound for ordinary openings.

### Separate motion from a clock reading

In the [paired check](PAIRED.md), 12 can instead keep its original
hand and record a sharp sign on 3. The two first writes agree between
the two choices. The moving trials reproduce the narrow table.
In the stationary trials the measured hand sign agrees with the
negative source sign in **261 of 384** designated trials. The
predicted order of the same pulses explains this asymmetry. With
[fixed order](clock/README.md) the source changes the field readings
but leaves the sign probabilities unchanged within numerical error.

## 2b · What the shared records establish

The [reader](read.py) and [independent checks](test_release.py)
match both ends of all 293,760 contacts on the first three writes
of the 816 release settings. The shared order carries a causal
prediction under the controlled source change. A common rule from
the paired cost alone to a clock and then to inward excess makes
the same prediction in the narrow and wide panels. It must miss one
by at least $1/48$. [Lean](Steering.lean) checks this implication,
the cost cancellation and the finite counts under the rank conditions.
A model using the measured closing errors can distinguish the panels.

The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
in “Released bodies fall towards energy” uses a weak stationary
source, its active mass including pressures, a measured radius and
geodesic motion in the Einstein regime. The [finite radial identity](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean)
in `uniform_cold_acceleration` assumes the source calibration and
the spherical reading. An electrical impulse followed by a first
step supplies neither. In particular the [area and entropy comparison](../entropy/README.md)
and an independent relation between [clock and range](../signal_clock/RETIME.md)
remain open. A gravity test must predict a second calibrated range,
bearing or release after accounting for these measured order effects.
No particle mass, gravitational coupling or spatial dimension is
inferred from this experiment.
