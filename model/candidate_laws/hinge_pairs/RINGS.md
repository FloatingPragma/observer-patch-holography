# Can the observers recover the surface and predict a second repair?

[Plan](RINGS_PLAN.md) · [Graph reader](surface_fit.py) · [Two releases](rings_trial.py) · [Tests](test_rings.py)

**From 66 bytes per home, the observers recover all 858 corner rings on four screens.** They can then predict a third of the directed transmission coefficients on different releases with the same contacts. All 1,700 predictions agree on Hinge Pairs. The [Hinge Corners control](../hinge_corners/README.md) also passes. The final law remains open.

**1, 2a and 2b · OPH-09 to OPH-11.** Use the [late one-byte comparison](BYTE.md) on two independent openings per level. Keep the same anonymous labels, lane permutations and offsets within each pair. The two integer repairs run separately and the multiplicative readout factors change. This tests whether the surface and transfer constraints survive a new repair. The observer input still assumes three lanes at each home, complete successive deliveries, a specific return equation and the stated lag range.

## 2b · Which comparisons meet around a corner?

Recover the paired lanes from the first reports. Give the graph reader only this pairing. For a proposed interpretation as a closed triangulated surface with five or six triangles at each corner, a corner must appear as a simple cycle of five or six homes. Enumerate all such cycles. Test the following before looking at any original addresses.

* Every contact belongs to two rings. The three possible turns at each home occur once each. Thus the triangles around every reconstructed corner close and the link at each vertex of the contact graph is a circle.
* The graph of adjacent rings is connected. Orient one ring arbitrarily. Require adjacent rings to run in opposite directions on their shared contact, checking every revisit.
* With one face per ring, the number of homes minus contacts plus rings is two. These checks give a connected closed orientable surface of genus zero. The dual triangles are the homes.

On each of the four graphs all tests hold and the reconstructed incidence sets agree with the controller. In this class a competing set of simple five- and six-sided faces would have to select from the same list. Dropping any listed ring would lose a required turn. Orientation remains free up to reversal. This identifies a combinatorial surface under the specified interpretation. Metric distances, depth, independence of clocks and gravity require separate evidence.

## 1 · What survives another repair?

On the second release, let $a_{ij}$ be the directed transmission measured from $i$ to $j$ in the reader's field. It includes a gain, a send sign and the ratio of the two readout scales. The product in opposite directions is $-K$, where $K$ is the measured squared gain. The two candidate square roots are $g$ and $-g$.

In the actual corner order the product of the send signs on each ring is one by the settled vote. The readout ratios cancel. Hence on an oriented ring of length $m$ the product of transmissions must be $g^m$ for one common choice of root. Reversing all rings changes that root's sign because each reversed transmission contributes a reciprocal factor $-K$. This is a prediction from the vote constraint about the measured coefficients, with no supplied corner order.

**Completion.** Use a spanning tree of the home graph. Fit the directed transmissions in both directions on the tree, take the common squared gain and try both roots. On each ring with one missing side divide the predicted product by the known factors to get that side. The opposite coefficient follows from reciprocity. Repeat and check every product.

Why does this finish? The edges outside the tree connect all rings in the dual. Otherwise the boundary between two classes of rings would lie in the tree. Each home has even boundary degree so a nonempty boundary would contain a cycle. Euler's count leaves exactly one fewer such edge than rings. Thus these dual edges form a tree and each leaf gives a ring with one unknown.

**One additional contact.** Colour the home tree alternately by $b_i=\pm1$. Replacing $a_{ij}$ by $-b_i b_j a_{ij}$ leaves every measured tree comparison fixed, preserves reciprocity and changes every ring product by $(-1)^m$. This gives exactly the other completion. One contact joining equal colours selects the root. Such a contact exists because of the odd rings.

These $N$ undirected measurements suffice for $N$ homes. They are necessary in the following restricted problem. Give the reader only measured directed coefficient pairs on chosen contacts, the reconstructed graph, the product constraints and $K$. Allow arbitrary nonzero fixed readout factors per home and both global orders. A disconnected set of measured contacts leaves a common rescaling of any component invisible and changes a coefficient across the cut. A connected set of fewer than $N$ contacts is a tree and leaves the two completions above. This bound concerns coefficient measurements in this class. It places no lower bound on packet storage or on other inference procedures.

## 2a · Predict later measurements

Fit the second release on the tree and one additional contact only. Obtain each response from the comparisons incident to that home. Pass just these fitted values to the completion procedure. It has no access to the first coefficients. Use the completed rule and three common groups to predict eight groups beyond the latest training report. Then fit the omitted directions directly and compare them. The training totals at a home include all its inputs. This test withholds **coefficient fits**, while the later reports are withheld in full.

| Level | Root | First and second openings | Rings | Omitted directed fits | Changed responses on Pairs | Correct future bytes per release and law |
|---|---|---|---:|---:|---:|---:|
| 0 | 0 | 14130286 and 14130290 | 12 | 20 | 11 | 480 |
| 1 | 12 | 14130287 and 14130291 | 42 | 80 | 35 | 1,920 |
| 2 | 7 | 14130288 and 14130292 | 162 | 320 | 155 | 7,680 |
| 3 | 5 | 14130289 and 14130293 | 642 | 1,280 | 619 | 30,720 |

Use reversed priority at odd levels. [Pairs](rings.json) and [Corners](../hinge_corners/rings.json) give the digest of each kernel trace. Both laws change the opening. The Hinge Corners response stays fixed at all 1,700 homes. The Hinge Pairs response changes at 820. Thus agreement on the surface does not fix a response rate.

| Control on the second release | Wrong future bytes on Pairs | Wrong future bytes on Corners |
|---|---:|---:|
| Ignore the additional contact and use the other completion | 25,313 | 25,340 |
| Change both signs on the first omitted contact | 3,787 | 3,653 |

The second control keeps reciprocity intact and violates the two incident ring products. The tests also check every omitted contact at Level 1, reverse all ring orders and remove a required tree comparison.

```sh
python -B -m model.candidate_laws.hinge_pairs.rings_trial
python -B -m model.candidate_laws.hinge_pairs.rings_trial --control
```
