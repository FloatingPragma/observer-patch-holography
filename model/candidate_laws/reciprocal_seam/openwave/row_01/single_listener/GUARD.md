# How many nearby faces does the listener need?

Observer 1553752691 compares its seam with 1553752689 against a matched
idle copy. Give either A→H or A→B a unit impulse before the first field
update. Leave all other writes and incoming records matched. These are
simulated responses on the [archived contacts](DESIGN.md).

| Faces | Active edges | A→H after update 2 | A→H after update 3 | A→H after update 4 |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 15 | −41/162 | −157/486 | −7073/26244 |
| 9 | 68 | −13/54 | −137/486 | −49801/244944 |
| 30 | 160 | −13/54 | −137/486 | −49661/244944 |

**Nine faces suffice through update three.** Both inputs agree with
the wider calculation that far. For A→B the first three readings are
$1/9,13/54,91/324$. Delaying this input by one or two updates gives the
other two calibration columns in the [receipt](record.json).

To see why, let $C$ be the signed edge-by-face incidence matrix and $K$
the diagonal of corner counts, retaining corners across absent seams.
Eliminating the face field at step size $1/3$ gives the electric contrast
$E_{n+1}=(2I-P)E_n-E_{n-1}$ with $P=(2/3)CK^{-1}C^\top$ and
$E_{-1}=E_0$ equal to the impulse. Thus $E_3=(I-6P+5P^2-P^3)E_0$.
Each term visits at most three faces. Both faces at each source are
included. An intermediate face is either a listener face or one of its
neighbours. The nine faces cover both cases. Retaining every rim edge
preserves the diagonal of $C^\top C$. A fourth update can reach the next ring.
The 30 faces cover that ring. The fourth readings differ for both inputs.

Run [the independent check](guard.py) from the RER root with the
[archive](../../../RUNS.md#local-data-and-collider) mounted and the
Collider checkout alongside RER. Pass `--archive` to change the observations
directory. The check reads only blocks 1485 and 1486 of five material
arrays, using the hashed Collider index. It uses no electric assignments.
Release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.single_listener.guard
~~~
