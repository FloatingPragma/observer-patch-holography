# Can these work ranges place the released unit on a central-force orbit?

**No on the fixed 96-grant ruler.** For both matched launchers, in every preparation, C and the first three successive locations of the released surplus form a nondegenerate Euclidean tetrahedron. A flat-space orbit under only a central force about stationary C lies in a plane through C. Neither release speed, the radial force law nor a change of the time parameter can reconcile these four measured points with that interpretation.

This is a retrospective test of the [free-flight records](README.md). The ruler purchases and transfer books already exist on the 14- and 18-wide Level 202 collars. Let X be the launcher, Y the first recipient and Z the next. Every pair below was enrolled in the independent source-off calibration. The vacant and direct-deposit controls visit the same three positions.

| Launcher and preparation | Six measured squared ranges in units of 1/288, ordered CX, CY, CZ, XY, XZ, YZ | Leading principal minors of 576 G | Independent squared-range margin |
|---|---|---|---|
| …788043, formed C | 374, 337, 282, 192, 282, 188 | 748, 234791, 66515844 | 60/288 |
| …788043, vacant or direct C | 374, 337, 361, 192, 285, 191 | 748, 234791, 77581150 | 69/288 |
| 12, formed C | 313, 282, 343, 192, 288, 191 | 626, 190655, 65227210 | 69/288 |
| 12, vacant or direct C | 313, 282, 189, 192, 288, 193 | 626, 190655, 45809414 | 49/288 |

**The geometric test.** Put C at the origin. For U,V among X,Y,Z, the measured squares fix their scalar products by \(G_{UV}=(d^2_{CU}+d^2_{CV}-d^2_{UV})/2\). The three positive leading principal minors certify a Euclidean realization of rank three in each case. The last column of minors is the exact determinant of G multiplied by \(576^3\). Planarity would give determinant zero. Each margin in the last table column permits independent changes up or down of that absolute size to *every* measured square, simultaneously. The reader checks positive definiteness at all 64 extreme corners. The matrix depends affinely on the six squares, so convexity guarantees positive definiteness throughout each box. Each margin is the largest passing multiple of 1/288. The margin quantifies the robustness of the exclusion. The physical calibration error has yet to be measured.

**Why an orbit would have to be planar.** Write its relative position as r. If its only acceleration is radial, then \(r''=f(t)r\) along the orbit. The component perpendicular to the span of the initial position and velocity has zero initial position and derivative. Uniqueness for this linear equation gives zero throughout a regular trajectory. Zero angular momentum restricts it further to a line. This conclusion holds at arbitrary sampling times.

The excluded interpretation makes three assumptions together. Its stationary source-off work ruler measures flat spatial distances throughout the flight. The successive ticket recipients locate one freely moving test body, and that body feels only a central force about fixed C. The finite records resolve a persistent formation history in the local routing. Calibrating physical distance, body identity and dynamics remains necessary to evaluate gravity on this law.

Run `python3 -ISB plane.py` from this directory to check the [signed books](books.json.gz) on both collars. No additional settlement or fitted parameter enters the test.
