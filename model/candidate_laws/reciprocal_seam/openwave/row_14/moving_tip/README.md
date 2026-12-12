# Does the negative shell travel with the positive core?

**The negative mean stays at launch.** In a Level 202 comparison a one-unit deficit reaches six successive owners. Each new tip registers a mean positive charge contrast of +e/2. The balancing −e/2 in the neutral comparison lies one, two, three, four, three and finally two enrolled links from that tip. Those are exactly the ranges back to the original sender. Changing the total contrast to +e leaves every non-source sharp comparison and every primary current identical under matched draws.

A second signal does follow the moving centre. The covariance of its charge with the charge one link away is −e²/4 after every transfer. **Both** preparations give it. A detector using that correlation alone could assign the same shell to both.

[Design](DESIGN.md) · [Acquisition and replay](read.py) · [Receipts](receipts.json) · [Controls](test_read.py) · [Original load comparison](../../../particles/observer_census/free_material/README.md)

## Observer, preparation and calibration

Use release 20261203-electric-seams-v1 at radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The earlier census selected the longest 2→1 deficit with a later internal witness. At native offset 1427772578 compare the original double with a trial single. The trial setting selects either the lower weak charge −e or the upper charge 0. Relative to the double these start with total charge differences 0 and +e. They are controlled charge comparisons, with no proton or neutron labels assumed.

The [sharp comparison theorem](../../row_04/material_flight/SharpFlight.lean) selects the next owner by the unit load difference, independently of electric signs. The replay reconstructs the 51 causal comparisons for this intervention from the mounted files. The receivers, their original sharp inputs and both oriented electric changes on the path are checked against the [Collider](https://github.com/muellerberndt/large-defect-collider/tree/3740a9a/science/electric_catalogue) and the earlier primary receipts. The next contact after the sixth transfer lets owner 1427772624 distinguish 1 from 2 at 1427772576. Each owner uses its own contact comparisons. The ranks order dependencies and carry no duration. Distances count the shortest mutually enrolled routes. The combined list is a comparison across owners, with no evidence of delivery to observer 0.

| Transfer | Receiving offset | Rank | Range back to launch | Original outward change at previous owner in thirds | Paired tip difference in e |
|---:|---:|---:|---:|---:|---:|
| 1 | 1427772579 | 18 | 1 | 0 | 0 |
| 2 | 1427772577 | 19 | 2 | 0 | 1 |
| 3 | 1427773330 | 34 | 3 | 0 | 0 |
| 4 | 1427773331 | 36 | 4 | 0 | 0 |
| 5 | 1427773328 | 40 | 3 | +3 | 1 |
| 6 | 1427772576 | 41 | 2 | 0 | 1 |

Only the original measurements are archived. For the controlled trial use the [same shot-zero convention](../../../coupled/electric_run.cpp#L140) on changed strict contacts and the same outcomes on unaffected contacts. The last column is the resulting trial minus original comparison. The final neutral list in path order including the launch is (0, −1, +1, 0, −1, 0, +1) e. It gives +e at the tip and −e together one link away. One shot alone would suggest a different profile from the unselected comparison.

## Finite inference on these same contacts

The original path loads alternate 2,0,2,0,2,0,2. On odd transfers only the original pair undergoes a strict write. On even transfers only the trial pair does. [Each strict write](../../../electric.py#L42) assigns one lower and one upper weak reading. The two collar outcomes for either assignment have squared amplitudes 1/4 each. Quiet contacts preserve the stock. The two omitted stationary comparisons have no charge transfer. The six strict writes on the two copies act on fresh extremes. For the independent sharp preparation this gives 64 equal-weight possibilities. The actual keyed shot is a separate check.

Set b₀ to 0 or 1 according to the launch contrast in units of e. Let bⱼ be the new tip reading in these units. The transfer comparison gives bⱼ = 0 or 1 with equal probability, independently of earlier b's. The previous tip loses exactly bⱼ, by the two opposite current readings. After transfer j the trial minus original list on the visited owners is therefore

    b₀ − b₁, b₁ − b₂, …, bⱼ₋₁ − bⱼ, bⱼ.

Every list sums to b₀. The [direct replay](read.py) evolves the native charged terms first and checks this identity on each branch. The mean vanishes at every intermediate owner. At the launch it is b₀−1/2, at the tip 1/2. The neutral signed second moment in e times squared enrolled range is −1/2, −2, −9/2, −8, −9/2 and −2. A negative cloud attached one step behind would instead give −1/2 throughout. The covariance follows by multiplying each entry by bⱼ−1/2 and averaging. Only the last two entries contain bⱼ. This gives opposite covariances of magnitude 1/4 on the centre and first shell, verified with all shortest-path ties included. The covariance calculation was added after seeing the mean.

## What can a rest detector distinguish?

The trial single at the launch experiences only quiet contacts. Its two settings differ at that owner alone. Every non-source path reading has exactly the same probability law under both choices, even jointly with all the measured primary currents. The launch meter separates the choices exactly. Flipping the last sharp transfer changes the terminal reading by one elementary unit. Thus the agreement away from launch survives a detector that can resolve that difference.

For a common initial electric reference F, any energy **change** calculated from the same displacements d gives identical results for both trial settings, including the term 2Fd in the squared field. This is a relative comparison. A balanced absolute experiment must also account for the compensating charge and its field. Even if two such openings differ by a pure gradient, the free face update leaves that difference fixed since a gradient has zero circulation. The [three-appointment field test](../../../particles/observer_census/free_field/rest_term/README.md) using circulation alone then sees no difference. Its measured free-field intercept does not weigh this moving contrast. An absolute longitudinal reading can reveal the static source. A material rest and recoil comparison still needs an identified carrier.

This excludes identifying these two moving tips as distinct charged and neutral bodies by the stated records. It leaves other preparations, material phases, absolute field references and responses to applied forces open. [OW-14](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L116) remains **Open**.

From the research repository with the project Python packages, run the first two commands offline. The last uses bounded memory-mapped lookups and the sibling Collider. It checks the manifest and kernels without rehashing the entire external slice.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.moving_tip
python3 -B -m "$m.read"
python3 -B -m unittest "$m.test_read"
python3 -B -m "$m.read" --archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904"
~~~
