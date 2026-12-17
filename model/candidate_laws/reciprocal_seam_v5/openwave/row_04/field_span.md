# Three reversible transfers at observer 0

**2a · One release protocol.** Observer 0 can send a localized charge
contrast along three independent World directions in three successive
contacts. In a second comparison, two opposite phase preparations reverse
all three net transfers. The panel uses four homes, the minimum for three
independent differences of positions.

[Recorded inputs](../../cloud/receipts/level202-r13952/catalogue/central.json) ·
[Replay](field_span.py) · [Calculated probabilities](field_span.json) ·
[Interval checks](test_field_span.py)

## A sharp start and a sign test

Use Level 202 v5 job `20261216-v5-r13952-02`, shot 0, [manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1597150000 to the names below. Observer 0 (1118) has exactly three
enrolled neighbours. The recorded order is 1113, 1106, 1119. In the
archive 1118 carried a double through these contacts. **This test is
a simulated follow-up** using the same three appointments on fresh
copies, isolating their four homes and supplying new stocks and links.

Use the [same contrast as the wave guide](../row_30/README.md), one
negative 5 among neutral 4s. With 5 at home all three outgoing links
are −1. With 5 at one neighbour its link is +2. These choices require
the same exterior, zero at home and −1 at each neighbour in thirds.
Every [primary](../../SPEC.md#primary) sees only single pairs. Keep
the links coherent and give no pulses after release. Each neighbour
asks on fresh copies at its first continuing visit whether it has 5.
Observer 0 can check the missing probability at its third visit.
No trial is discarded.

| Receiver | Sharp start at 1118 | Positive phases | Negative phases |
|---|---:|---:|---:|
| 1113 | .499966 | .341572 | .150260 |
| 1106 | .250000 | .308016 | .125794 |
| 1119 | .125008 | .291960 | .056916 |
| 1118 | .125025 | .058452 | .667030 |

In the sharp trial each neighbour starts at zero. In both phase trials
each of the four tag positions has initial probability ¼. Give the three
neighbours phases ±(π/8, π/4, π/2) relative to home, using one sign
throughout. A neighbour sees exactly one contact. Its gain is therefore
its listed rate minus its launch rate. All three gains change sign,
even at .005 absolute error per initial and final rate. These are tag
flows. Multiply by −3 for signed charge in thirds. Copying position
at launch and ignoring the answer leaves a uniform mixture with zero
net flow. The sign test uses supplied phase control. The sharp test
needs none.

## 2b · Why this is movement in three directions

In every [receiver reconstruction](../world/README.md), subtract the
home position. The three rows of the displacement matrix are

    ( 0, −b,   −2)
    (−2, −b,    0)
    ( 0, −2−b,  0)

where b is zero or one according to the chosen axes. The absolute
determinants are 8 and 12. At each visit the only changing probabilities
are the two ends of that contact, with opposite changes. The change
of mean position equals the corresponding row times the neighbour's
gain. Thus **each column of the table separately** gives three
independent successive movements of the distribution. This makes
no claim about one tagged trajectory visiting three neighbours.

A check using only the final distributions changes one neighbour phase
at a time to ±π/2 with all others zero. Half the difference of its two
three-neighbour reports gives one row of

    ( .249961, −.245960, −.126751)
    (       0,  .251995, −.246977)
    (       0,        0,  .255832).

The zeros follow from contact order. The diagonals exceed .249.
Multiplying by the displacement matrix gives three independent
differences of mean final positions. The smallest singular value
before projection exceeds .101. At .005 error per rate the matrix
perturbation has Frobenius norm at most .015.

**Independent check.** Dropping a common electric phase leaves diagonal
prices 0 at home and 1/36 at each neighbour. For each turn use
$g=π/4$, $d=1/72$, $w^2=g^2+d^2$. The two active amplitudes evolve by
$e^{-i(g+d)}[I\cos w + i(dZ+gX)\sin(w)/w]$ in home-first order.
Every waiting neighbour accrues phase $-2d$. The sharp neighbour rates
are $h(1-h)^k$, $k=0,1,2$, with $h=(g\sin(w)/w)^2$. The tests enclose
all rates with interval arithmetic and compare to the native release.

The [twelve isolated paths](FIELD_SITES.md) still span only two
directions together. This star resolves four distinct positions in
all 28 views within its aperture. On ordinary axes the three neighbours
share their positions with other names in the larger 41-home extract.
Identification uses the names and the held exterior. No claim follows
of whole-survey uniqueness, a proper length, an isotropic propagation
law or autonomous confinement. The counts are local appointments.

From the repository root run
`python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.row_04.field_span`
and `python -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam_v5/openwave/row_04/test_field_span.py`.
