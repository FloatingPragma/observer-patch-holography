# Do the three disks distinguish the jobs by entropy?

**2a and 2b · OW-26 and OW-27.** All three groups of observers distinguish which of the two jobs can be paid. After the ten-unit test they also make exactly the same distinctions about the earlier route. Their joint record entropies therefore have **zero odd and even contrasts** for any common distribution of these experiments. The overlaps can lose one distinction, but it concerns only the route taken when both jobs were absent.

## Which records are compared?

Use [1477 low](THIRD_GRANT.md), placement zero, 265 loads, with the private jobs $Y,Z$ tested on separate copies at 1350 and 1852. On the survey copy spend [five grants](WORK_FACES.md) and then [challenge 1475](JOB_COUNT.md). Each intake priority has 16 cases from crossing the four private choices with four programs.

* A gives one each at 2136, 2136, 3647 in order, clearing between grants.
* B starts with 3647 and gives the two units to 2136 together afterward.
* C gives all three together. D gives two at 1854 and then one at 3647.

All four finish the survey with one each at 1354 and 720. Each station supplies **one unsegmented byte string**, from the private addition through the indicated final clearance. Keep the order on each book, the signed door or receipt slot and the five-bit mask, which always reads zero here. Omit laboratory batch boundaries, grant labels and cross-book timing. These archives include no additional packet clock marks or copied pages in this reader. This differs from the [one-grant experiment](APERTURE.md).

## A complete list of distinctions

The closed contact disks of radius 13 about 1338, 1116 and 1580 are labelled $0,+,-$. Each contains 406 stations. The entries count classes of identical pooled books. A string of disk names means intersection.

| Additional units at 1475 | 0 | + | − | 0+ | 0− | +− | All three |
|---|---:|---:|---:|---:|---:|---:|---:|
| None | 10 | 6 | 10 | 6 | 6 | 6 | 6 |
| 9 | 10 | 10 | 10 | 10 | 10 | 10 | 10 |
| 10 | 10 | 10 | 10 | 10 | 9 | 9 | 9 |
| 11 | 10 | 9 | 10 | 9 | 9 | 9 | 9 |
| 3 then 7 | 10 | 10 | 10 | 10 | 9 | 9 | 9 |

**Equal numbers here mean identical partitions.** The reader checks the assignment of every case, including silence, separately at both priorities. Every class identifies $Y,Z$. Six classes also distinguish program B when $Z=1$. Nine add the ability to distinguish D on any nonempty purchase. Ten distinguish D even on the blank. Every union in the table gives the finer partition of its members. All 13 distinct nonempty regions obtainable by repeated unions and intersections were checked.

For both ten-unit tests the books of just 1721 and 1465 recover all ten classes in disk 0. In + use 1465, 1130 and 1350. In − use 1993 and 1465. Dropping even the door and slot numbers, keeping only the order of issue and receipt signs, gives the same **seven** classes on every region. These identify the jobs and distinguish D only on nonempty purchases.

## Why overlap corrections cannot identify the displacement here

Call the ten-class entropy $H_{10}$. The nine-class entropy differs by exactly

$$
H_{10}-H_9=\Pr(00)\,h\big(\Pr(D\mid 00)\big),
$$

where $h$ is binary entropy and the term is zero if the blank has zero weight. At ten, any linear combination of region entropies whose coefficients sum to zero thus depends only on this split. This includes differences of identically formed inclusion-exclusion expressions. Transferring probability from $01$ to $10$ with the blank unchanged leaves the result unchanged. The proposed [displaced weight](THIRD_GRANT.md#a-prediction-that-distinguishes-location-from-amount) instead changes the odd reading by $24/26$ per unit probability. At eleven, the blank split affects the + disk itself. This checks that the comparison can detect a difference.

**A separate obstruction at uniform weights.** Fix one program, priority and deterministic report per disk on the four private inputs. Transfer probability from $00$ to $10$. For each disk the derivative of its Shannon entropy is $L_i=\ln R_i$, where $R_i$ is the size of the report class of $00$ divided by that of $10$. The possible ratios are $1,2,3,1/2,1/3$. The target requires

$$
L_+-L_-=4\big[L_0-(L_++L_-)/2\big],
\qquad R_-/R_+=(R_0/R_+)^4 .
$$

The exponents of 2 and 3 on the left are at most two in absolute value. Both must vanish, forcing all three ratios equal. Thus no nonzero even response can accompany the required odd response. Over all 125 triples of ratios, every nonzero residual $|3L_++L_--4L_0|$ is at least $\ln(32/27)$ nats per unit probability. Exchange the shifted disks for the $00$ to $01$ test.

More deterministic readings pooled into one report per disk do not change this argument. Conditional entropy within a record sector, a separately calibrated rim term and random instruments would need their own tests. These exclusions concern the stated classical entropies, with the physical first law and area premise still open.

Run **python3 -IBS joint_disks.py** here. The [reader](joint_disks.py) rechecks the [survey](outside_work.json.gz) and [later books](job_count.json.gz), including the recipient checks for the two independent jobs.
