# Can observers read the carrier refinement without a cosmological rate?

On three complete Reciprocal Seam spheres, a reader given only the cyclic lists of neighbours finds respectively **2, 4 and 8 primitive edges** between the closest fivefold sites. On the registered uniform subdivision family those readings identify Levels 1, 2 and 3. The reader receives no archive name, cosmological measurement, clock, physical unit or owner address as a scale. Around observer 0, the same port survey out to six owner hops has **exactly the same outcome on Level 3 and Level 202**. Neither surface's full size follows from that local comparison. [Measured distances, equivalence and archive hashes](readings.json)

## A length that doubles under refinement

A survey starts by matching both ends of each shared port and the cyclic order of each triangle's three ports. Owners are triangles. Walking from one owner to another follows the dual graph. A corner of a triangle belongs to a different graph, on which two neighbouring corners share one primitive edge. Following the next cyclic port after entering each triangle walks around one corner. Closed walks of length five or six distinguish the two kinds of corner. Across a shared owner edge, the two opposite walks circle its two ends. This reconstructs the primitive graph from the recorded incidence. Every owner in all three preparations has exactly three neighbours, even beside a fivefold corner.

In the specified family twelve original corners have five triangles around them. All new corners have six. Give the original planar faces of a regular icosahedron edge length one as a mathematical realisation of this incidence. Each midpoint subdivision halves the straight edge length. Any path of $k$ primitive edges between two original corners has Euclidean chord length at most $k/2^L$ by the triangle inequality. Every two distinct original corners are separated by at least one original edge length in this realisation. An original edge connects two of them by exactly $2^L$ primitive steps. It follows that the shortest such path has precisely $2^L$ steps. This proof uses the subdivision family. It assigns no physical length to an observer's port.

The reader relabels every owner and rotates each local port zero before running breadth-first searches from the recovered fivefold sites. A complete scan verifies the Euler relation, that every directed incidence closes, and the valence of every site. Thirty of the 66 unordered corner pairs attain the minimum on each sphere. Independent closed-chart surveys using the original address and port labels give the identical answers.

| Whole native sphere | Owners | Primitive sites | Minimum corner separation |
|---|---:|---:|---:|
| Level 1 | 80 | 42 | 2 |
| Level 2 | 320 | 162 | 4 |
| Level 3 | 1,280 | 642 | 8 |

## What can observer 0's records distinguish?

On each of the radius-2,582, 3,000 and 7,904 cuts, look up the three geometric ports for the 64 owners within six dual hops of observer 0 (1597151118), retaining the identity of every outside peer they name. The three local charts agree, including the original addresses. Exactly 18 primitive sites are completely circled. All 18 have valence six. The reader detects the open survey boundary and abstains.

There is an explicit alternative. Start the same survey at owner 4 of the complete Level 3 sphere. Rename each owner by its first encounter from the root, order neighbours at each later owner starting from its link back to the sender, and keep each outer peer identity. All 64 cyclic port lists are then identical to observer 0's readings. This comparison concerns the static port geometry. It does not equate their repair histories or physical clock readings.

Even granting the buffer, the largest supplied Level 202 chart contains 96,012,001 triangle owners. Their incidence can witness at most 288,036,003 distinct primitive vertices. A shortest corner-to-corner path on the specified Level 202 carrier needs $2^{202}+1$ distinct vertices. None of the three supplied charts can contain such a survey. The shared central local view acquires no second landmark by comparing the copies. The archive's refinement label and any level digits embedded in an address are construction inputs. The finite journals record reports moving over enrolled ports. They do not supply the missing connected survey of the complete carrier.

An independently measured corner separation on a **physically identified** carrier would test its integer without using BAO, stellar ages or a vacuum rate. This experiment calibrates that comparison inside the model. It supplies neither a physical identification of the complete carrier nor the proper area per primitive cell or its relation to a round vacuum horizon. In OW-28, Level 202 remains the fixed reverse-engineered input. [Fixed-screen calculation](../CLOSEOUT_20261206.md) · [What independent sky measurements admit](../../../../../../code/cosmology/level202_screen/LEVEL_CHECKS.md)

## Reproduce

The portable sample contains the exact original three small neighbour arrays and the 64 selected large-chart rows. The checker verifies the full small-array digests and reconstructs every graph. The mounted command independently verifies all six release-manifest hashes, each selected file extent, every small neighbour-array digest and the saved larger samples. It reads selected large rows by memory map. The full multi-gigabyte arrays are not rehashed during this bounded acquisition. All acquisitions use release `20261203-electric-seams-v1`. [Archived inputs](charts.json) · [Checker](measure.py) · [Release and coverage](../../../RUNS.md)

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.carrier_ruler.measure
python3 -B -m "$m"
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m "$m" --archive "$archive"
```
