# How many more exterior measurements settle the calibration?

**2a and 2b · [Proof replay](identify.py) · [Two extra releases](additions.json.gz) · [Acquisition](additions.py)**

On the two L+ and one Z+ census, **two** added settings predict J's comparison on its sixth receipt, and **three** determine the entire preparation distribution. Both counts are minimal in the fixed measurement menu below. We allow any distribution over the 64 straight instructions. We recover which 32 occur, including their separate weights. This conclusion uses neither a chosen prior nor an entropy optimum.

The starting data are the [four exterior distributions](EXTERIOR.md) with the active C writer. Each added setting may choose any of the eight direct releases and register one of the nine writers before preparation. Record the three selected outlet signs and that writer's sign as delivered to an exterior reader. Settings use separate copies with the same distribution, independent of the setting. An identified distribution gives frequencies of observer records. It does not tell an observer which instruction occurred on an individual trial.

## What the three measurements cost

| Setting | Level 4 writer → receiver | Level 202 writer → receiver, widths 5 and 6 | Added payments | Receiver credit |
|---|---|---|---:|---:|
| Direct Z, first V writer on A | 1660 → 1551 | 32674388 → 32674431 | 2 | 1 |
| Direct Z, first V writer on B | 100 → 31 | 33360920 → 33360897 | 2 | 1 |
| Direct N, other V writer on B | 116 → 31 | 33360918 → 33360897 | 8 | 2 |

In the first two settings fund the three U stations with two units each and let ordinary service settle. Read the first signs at the three selected outlets. On the indicated branch grant two units to V, permit one payment, grant two units to its outlet Y and permit one payment to the receiver. The outlet is 1546 or 26 on Level 4, 32674426 or 33360902 on Level 202. The receiver gets the writer's credit. Zero means plus and one means minus. Compare with the original U sign on that branch. The replay checks that the **credit** supplies the correct comparison by tracing the [writing order and forwarding path](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/release/interface/REGISTRATION.md). The same permissions apply on every instruction.

The third setting reuses the [direct N comparison](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/release/interface/TWO.md). Its B outlet sign times the other writer's sign tells whether B and C have equal split status. The observed counts per 96 are $A=24$ unsplit on A, $B=40$ unsplit on B and $W=64$ matches between B and C. No one uses a private book to schedule a payment.

## Two settings predict J's comparison

Use split code $d=d_A+2d_B+4d_C$, with bit one for opposite signs. Let $N_d$ count the split and $D_d$ count positive original products less negative ones there. The [four-setting inversion](EXTERIOR.md#what-the-four-measurements-determine) gives, in order 0 to 7,

$$
D=(0,-12,12,0,0,-12,12,0).
$$

This inversion is valid on all 64 inputs. Nonnegativity gives $N_d\ge |D_d|$. The first added reading gives
$$
24=A=N_0+N_2+N_4+N_6\ge 0+12+0+12=24.
$$

Every term must saturate. In particular, **both branches are never unsplit together**. Thus J should record matching A and B statuses on $96-A-B=32$ trials. In the separate [private report experiment](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/README.md), J is 1028 on Level 4 and 32674306 on both Level 202 placements. Compare the incoming branches on receipts four through six. The C arrival lies in the middle exactly for opposite statuses. The archived reading gives **32 matches**. Delaying the reports makes the same rule count 96. That control breaks the transmission of the private comparison.

**Stability.** Normalize to probabilities. Without exact saturation the match probability is
$1-A-B+2(N_0+N_4)$, and $0\le N_0+N_4\le A-D_2-D_6$. If each measured distribution differs from the displayed census by at most $\epsilon$ in total variation, each agreement rate moves by at most $\epsilon$. The sum $D_2+D_6$ is the average of four signed product means, canceling the C partition. It moves by at most $2\epsilon$. Consequently the match rate lies between $1/3-2\epsilon$ and $1/3+6\epsilon$, clipped to the unit interval. This is a deterministic bound on the prediction, with no assumption of independent sampling.

## The third setting identifies all frequencies

C is unsplit 32 times. After determining the even codes, the C totals, $B$ and $W$ give
$$
N_1+N_3=20,\quad N_5+N_7=52,\quad N_1+N_5=40,\quad N_1+N_7=52.
$$
Thus the split counts are $(0,20,12,0,0,20,12,32)$. Together with $D$ this leaves exactly 32 possible instructions. In particular only positive original products can occur at splits 2 and 6. The zeros follow from the readings.

For each retained instruction form a column of indicators of the observed four-sign cells, sixteen cells per setting. Each row dotted with the unknown frequencies must equal the observed cell mass. On the remaining 32 columns the four starting settings have rank 28. With the three additions the rank is **32**. The [rational elimination](identify.py) checks consistency, solves the augmented equations and only then compares the unique solution with the [enrollment](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/device.py). Each allowed instruction has count 3 on an unsplit A, count 1 on positive original product and unsplit B, and count 4 otherwise.

The [one missing sign product](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/release/interface/REGISTRATION.md#the-one-missing-comparison) on unrestricted mixtures causes no contradiction. A menu can fail to identify every possible mixture and still identify this particular one by positivity. With these exact seven tables the feasible distribution on this finite preparation space is unique. Consequently [A3](OPTIMUM.md) cannot distinguish positive priors on this constrained problem. The experiment leaves the origin of the prepared frequencies and the physical choice of registration open.

## Why fewer additions fail

For a control, keep the product differences fixed. At each split start with $|D_d|/4$ copies of each original triple with the indicated product sign, zero for $D_d=0$. Add $x_d$ copies of **all eight** original triples there. The nominal vector is
$$
x=(0,1,0,0,0,1,0,4).
$$

Any nonnegative integral vector with first four entries summing to 1 and last four summing to 5 preserves every starting table. In these additional copies the selected three outlet signs are uniform at every split. The clock column compares C status, whose two totals are fixed.

For any added direct setting, the writer's sign divided by the selected sign on its own branch is a product of split signs. This follows from the [writer table](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/release/interface/REGISTRATION.md#what-a-single-registration-adds). Thus on these controls an added four-sign distribution can depend on $x$ through just one additional number
$$
\sum_d x_d (-1)^{k_A d_A+k_B d_B+k_C d_C}.
$$
The possible masks $k_A+2k_B+4k_C$ are 0, 1, 2, 4, 5, 6, 7. The totals already give 0 and 4. The replay enumerates the $4\binom{8}{3}=224$ integral vectors. For every one of the five remaining masks it finds another vector with that moment unchanged and different A,B agreement (mask 3). For each of the ten pairs it finds another vector with both moments unchanged. Hence no single addition predicts the match rate and no two identify this census in this menu. This count does not cover adaptive choices of the three outlets within the same trial.

Run `python3 -IBS identify.py` here. With the [native dependencies](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/README.md#replay), run `python3 -IBu additions.py` to reacquire the two Z series in both traversal orders. The [four original settings](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/release/interface/check.py), [N reader](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/release/interface/check_two.py) and [J's test](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/check.py) have separate replays.
