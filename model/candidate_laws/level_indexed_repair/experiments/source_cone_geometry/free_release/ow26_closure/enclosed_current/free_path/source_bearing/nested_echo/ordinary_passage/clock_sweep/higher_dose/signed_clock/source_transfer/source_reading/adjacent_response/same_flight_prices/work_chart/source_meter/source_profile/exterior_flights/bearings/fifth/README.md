# Two more observers test the geometry of the turn

Observers 0 and 10 each made a six-unit bid at the incoming signal receipt. With the four original bidders they measured all fifteen pair ranges. On the signal launched from 52, **fourteen ranges agreed when the source changed**. Only the squared range between 0 and 5 changed, from 13/18 to 12/18. Observer 18 received from 35 in both cases, then paid 9 or returned to 35. All twelve new bid books reproduced the [advance forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/93ad0c5e2c) in both service orders. [Signed journals](books.json.gz)

| Launch and receiver | Changed pair numerators in squared work units, denominator 18 | Other pairs |
|---|---|---|
| 7 → 16 | 0–5 went 13→12, 0–7 went 11→10, 0–16 went 18→16, 0–29 went 18→17 | 11 identical |
| 52 through 35 → 18 | 0–5 went 13→12 | 14 identical |

At either junction the five homes excluding 0 gave an identical instrument across the two source profiles. The routed replacement preserved all fifteen ranges and the outgoing contact. [Full reader and controls](read.py)

**What geometry fits one passage?** Each additional home completes a five-point distance table with the original four. In a three-dimensional space of constant sectional curvature the five points on a sphere or hyperboloid would give five unit vectors in a four-dimensional Euclidean or Lorentz space. Their five-by-five Gram determinant must vanish. Both tables must satisfy that condition at the same curvature on this single survey. The [exact-curvature check](curvatures.py) excludes a simultaneous solution separately for each junction and source. It includes flat three-space, every radius of hyperbolic three-space and all admissible radii of a round three-sphere measured by shortest arcs. The result uses rational bounds and applies at the recorded work prices.

With home 10 alone, the same ten distances at detector 16 admit a spherical sky in which the departure moves from 98.834° to 94.748° relative to beacon 5 and a hyperbolic one in which it moves from 5.061° to 5.160°. Home 0 supplies the further distances that exclude every common constant curvature for all six homes. [Five-home witnesses and six-home exclusion](CURVATURE.md)

**Can a three-dimensional space still describe the distances?** Yes. The fifteen ranges satisfy the strict triangle inequalities needed by the earlier [closed three-dimensional chamber construction](../../../../../GLUED.md). Give each home a small octahedral chamber. Join five of its faces to the five other homes. Each direct passage has its measured length and is uniquely shortest. The [reader](read.py) checks the margins and also verifies an ordinary flat embedding in five dimensions. The minimum dimension of a *flat* fit is five. This ranks a finite work ruler and leaves physical spatial dimension open.

At 16 assign the faces for contacts 7 and 29 the directions (1,1,−1) and (1,−1,−1), normalized to unit length. Give beacon 5 the face (1,1,1). The two outgoing directions make angles 70.53° and 109.47° with that beacon. Giving the beacon the opposite face exchanges the angles. Both constructions preserve all fifteen ranges, both source preparations and the recorded turn. A local angular standard tied to the beacon, or a measured small displacement and a new beacon range, could distinguish them. A mass and independently identified light signal also enter the OpenWave inference.

Run `python3 -IBS forecast.py`, `python3 -IBS read.py` and `python3 -IBS curvatures.py`. The native model environment repeats the twelve bids with `python -IB acquire.py`.
