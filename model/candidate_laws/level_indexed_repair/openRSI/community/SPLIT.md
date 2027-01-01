# One private comparison changes the minimum dimension

**2a · [Replay](split.py) · [Preparation and public readings](../measurement/clock/PREPARATION.md)**

A buyer and two private readers compare one trial. Their four probability rows require exactly **three** dimensions if all preparation information reaches one fixed measurement through a single quantum system. The buyer's separate public readings fit two. The private comparison changes what the proposed description must explain.

## A comparison on the same records

Use the [straight junction](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/README.md) at setting 0. On complete Level 4 the buyer is 1028 and the first pair is 1566 and 1563. On each bounded Level 202 placement they are 32674306, 32674422 and 32674421. Each reader calls mask 7 minus and 3 or 5 plus. The buyer multiplies its first three incoming signs to give $A$. Each member of the pair reads its first incoming sign. Write $S=1$ if the pair disagrees, 0 otherwise.

The group computes $B=(-1)^S A$. This just relabels the joint record $(A,S)$. Only the matched setting-0 records enter. On a separate run with the same instructions at setting 1, the buyer's L sign agrees with $B$ in every case. An actual second choice on the original trial is unnecessary for the calculation.

Use the indicated [enrollments](../measurement/clock/README.md) with their census multiplicities. Each row totals 32 on each of the three placements.

| Preparation | $A+, B+$ | $A+, B-$ | $A-, B+$ | $A-, B-$ |
|---|---:|---:|---:|---:|
| Z+ | 8 | 24 | 0 | 0 |
| Z− | 0 | 0 | 24 | 8 |
| L+ | 8 | 0 | 24 | 0 |
| L− | 0 | 24 | 0 | 8 |

The private bit alone has frequency $24/32$ in every row. Disclosing it together with the sign retains more information. The grouping of observers and access to the first pair are supplied. The buyer alone has no such access in the [public experiment](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/completed/PUBLIC.md).

## Can the exterior observers work it out anyway?

Hold the setting and command to the exterior fixed. Keep the source instructions private. Compare *all* the archived operation words outside the 39 preparation readers, including every delivered mask, through settlement. At each placement there are eight such records for the 64 straight instructions. Fixing the initial sign triple fixes the exterior record.

For example, at first signs 0 the instructions with split codes 1 and 2 give identical exterior records and opposite first splits. At Level 4, 1566 reads mask 3 on its first receipt in both cases. Observer 1563 reads 7 versus 5. In the [writer](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/device.py) the order of the two payments writing the first pair's second sign changes. On release, the selected member pays its partner and then the outward relay before receiving the partner's reply. What the relay hears depends only on the selected sign. The later issue returns inside the private apparatus. The [preparation](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/acquire.py) creates no private pages, and [neither registered clock](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/layout.py) is on these active sites. At release the private masks stay the same or grow to 7. Thus no missing page or clock mark carries the split across that boundary. Exterior readers can form pages from the identical arrivals.

The **frequency** also fails to transfer. The complete exterior histograms on L+ and R+ coincide. The group records 32 versus 8 positive $B$ answers in 32. Even L+ versus a mixture of one part Z+ and three parts Z− keeps both the exterior histogram and the split frequency. The joint reading gives 128 versus 80 positive $B$ answers in 128. No fixed rule of the exterior records with independent randomness can give different frequencies on identical input distributions. A message from the private pair would change this conclusion.

## A tight test of the two-dimensional account

Require one density matrix per preparation and one positive operator valued measurement for the four answers. There is no extra preparation label or correlated memory at the detector. In dimension two, the certain opposite answers to $A$ on Z+ and Z− force its two effects to be orthogonal rank-one projections. Indeed the positive effect for $A+$ has eigenvalues 1 and 0. Each positive summand of a rank-one projection is proportional to it. Thus $B$ must be sampled from $A$ alone. This is the [sharp sign argument](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/CLOCK.md) applied without assuming balance of the private record.

Keep the measured $A$ frequencies exact. Under equally likely L+ and L−, guessing which was prepared from $A$ succeeds at most $3/4$ of the time. The observed $B$ succeeds every time. At least one row must therefore miss by **at least 1/4 in total variation**. Choosing $B=-A$ attains this bound on all four rows. A qubit can give the required $A$ probabilities by ordinary diagonal mixtures. Without the split, even both public settings separately fit the pure qubit calibration with squared Z+, L+ overlap $1/4$.

Three dimensions suffice for this table. In the four outcome coordinates take the unit vectors

$$
(1,\sqrt3,0,0)/2,\quad (0,0,\sqrt3,1)/2,\quad
(1,0,\sqrt3,0)/2,\quad (0,\sqrt3,0,1)/2 .
$$

The first two sum to the sum of the last two and the first three are independent. Compress the four coordinate projections to their three-dimensional span. The effects sum to its identity and the squared components reproduce the table. A classical draw of the outcome pair also works. This determines a representation size for this experiment alone. It assigns no dimension to the underlying hardware or to a particle.

## How this changes a test of sharp conditioning

Qingyun Qian's [filter proof](https://github.com/QingyunQian/OpenProblemHunter/blob/28d65362a5619d03d900f4eb9770a1c540eae474/problems/PC-001397-result/proof.md) uses the [Mayer–Knill criterion](https://arxiv.org/abs/1805.04491). On a calibrated rank-two pass subspace, two distinct nonorthogonal pure probes suffice to test preservation under a common quantum operation with that sharp effect. Each preserved probe must emerge from the isometry as itself times an environment vector. The nonzero inner product forces the two environment vectors to agree. Their inputs span the subspace, and the sharp effect kills its complement. This supplies the invariance step of the [instrument selection theorem](../../../../../Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean) conditional on the operation model and probes.

**Check the probes before testing preservation.** The public Z+ and L+ would have amplitude overlap $1/2$. For any measurement on two pure probes $u,v$, the recorded probabilities obey

$$
|\langle u,v\rangle|\le \sum_j\sqrt{p_j q_j}.
$$

Insert the sum of the effects and apply Cauchy–Schwarz to each term. For the joint records above only the first column is common to the two positive preparations. The sum is **1/4**. Even changing each row by total variation at most $0.01$ leaves it at most $0.26+2\sqrt{0.01}=0.46$. Bound the shared column first, then group the columns absent from one row and the remaining columns absent from the other. This error allowance concerns the joint rows at fixed assumed overlap.

Thus those two public probes cannot be the complete input to the enlarged comparison. To use the reduction, justify which side records are unavailable, establish the sharp effect and common operation on that domain, and check unchanged outputs on the two probes. The census alone supplies neither that operation nor the [full effect domain of the Born theorem](../../../../../Lean/EventAlgebra/OperationalBornBridge.lean).
