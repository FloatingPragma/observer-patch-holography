# Can the purchased tetrahedron supply the boundary area?

On this Level 2 four-observer aperture, **18 independently purchased grants per buyer suffice to measure all six limiting work ranges exactly**. At every one of the 54 recurrent settings the squared range from 0 to a leaf is 5/9. The squared range between any two leaves is 2/3. The tetrahedron built from these six readings keeps the same area and volume as the central observer's last recipient changes. The independently observed exterior door capacity changes from nine possibilities to six. [Registered forecast](PLAN.md) · [Native purchases](books.json.gz) · [Exterior histories](../README.md)

Each buyer starts on its own fresh copy with one resident at each home. Its funds run through ordinary repair to the collector. Write $N_{ij}$ for the number of issues at observer $i$ after buyer $j$ spends $k$ grants. The squared work range is $(N_{ii}+N_{jj}-N_{ij}-N_{ji})/(3k)$. We matched every working payment to the opposite receipt, checked the order on every book, and counted every final collector issue at its working payer. The four homes are 0, 7, 33 and 65.

| Survey on one seed and inlet order | Settings | Settings with all six predicted prices | Distinct six-price records | Donor purchases restoring the initial doors |
|---|---:|---:|---:|---:|
| Recurrent, 18 grants | 54 | 54 | 1 | 216 of 216 |
| Recurrent, 17 grants | 54 | 0 | 21 | 0 of 216 |
| Transient, 18 grants | 27 | 27 | 1 | 0 of 108 |
| Transient, 17 grants | 27 | 0 | 12 | 0 of 108 |

Both seeds and both inlet priority orders gave the same costs and final doors across 2,592 purchases. On the recurrent settings, the buyer at 0 produced 27, 9, 9 and 9 issues at the respective homes. A buyer at 7 produced 9, 21, 3 and 3. Permuting the leaves gives the other columns. All counts are full three-door turns, so the grounded work balance has zero remainder. On a transient setting at budget 18 the raw counts shift by a vector that is the same for each buyer on that setting. The paired ruler cancels that shift. Recovering the same prices therefore cannot identify a recurrent history by itself.

**Embedding the six readings.** Treat each work range as a straight Euclidean edge and put 0 at the origin. The Gram matrix of its three leaf displacements has diagonal 5/9 and off-diagonal 2/9, with a positive determinant of 1/9. It determines a tetrahedron of volume **1/18** in cubed work-length units.

**Where the cut goes.** For inside vertices 0 and 7, join the four midpoints on edges to outside vertices 33 and 65. The resulting parallelogram has sides half the two opposite edges. Those edges are perpendicular by the six measured lengths. The squared area is **5/216** in fourth powers of work length. The affine map interchanging the two inside vertices with the two outside vertices exchanges the two pieces. As a vertex permutation it preserves the magnitude of the tetrahedron’s volume, giving **1/36 on each side** under uniform affine volume. Relabelling the inside leaf as 33 or 65 independently reproduces both results.

The parent experiment recorded actual last issues after six uninterrupted purchases and verified the next paid doors on independent copies. Its recurrent settings have the same working holdings and next-door signatures used here. The ordinary unmarked cost depends on those holdings and doors. The absolute positions in the old books retain their own history.

Let $p$ be the probability that 0's last issue crossed the cut. Under the measured stationary reference $p=2/3$. Varying $p$ as registered, the interior entropy changes at **+ln(3/2)** nats per unit probability and the mean log exterior door capacity at **−ln(3/2)**. The midpoint area changes at **zero** while the volume stays fixed. No constant times this area provides the cancelling entropy slope on this variation. Straight work edges, affine midpoints and uniform affine volume define the geometric reconstruction tested here. Identifying the observers’ proper area and volume requires an independent physical calibration.

The same obstruction applies to every fixed area or volume formula whose only inputs are these six 18-grant prices and the same labelled cut. Each setting supplies exactly the same six inputs. A proposed physical area with a nonzero slope therefore needs an independent reading that changes on this family. Individual histories, directional signals and lower-budget work records remain distinguishable.

Run `python3 -IBS read.py` for the receipt, geometry and entropy checks and `python -IB acquire.py` in the native environment for the byte-for-byte acquisition replay.
