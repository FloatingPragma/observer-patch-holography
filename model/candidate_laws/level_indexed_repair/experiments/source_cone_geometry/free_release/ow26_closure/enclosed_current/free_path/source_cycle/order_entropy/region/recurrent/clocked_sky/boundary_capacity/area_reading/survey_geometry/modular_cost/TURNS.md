# A signed triangle prices the direction of a transfer

**2a and 2b · OPH-15 and OW-26.** At a terminal issue keep the whole [passively recovered payment path](PASSIVE.md). In exactly three issues a unit can pass between different leaves via 0. The two possible sources on the same terminal clock have equal work distances, yet their reference counts differ **three to two**. One oriented area measures the entropy differential of this choice on all six terminal clocks.

[Ordinary signed books](books.json.gz) · [Independent work surveys](../../../../../work_area/README.md) · [Exact replay](turns.py)

## A reference price from work and endpoints

Use the Level 2 four homes, seed 2026 and reversed priority. Work $W$ counts issues including the terminal one. A matched receipt adds nothing. Let $A$ be the starting buyer and $C$ the leaf making the terminal payment. The three doors of 0 pay leaves in cyclic order $33,7,65$. For distinct leaves put $\sigma=+1$ if $C$ immediately follows $A$ in this order, and $-1$ otherwise.

At each numbered terminal outlet there are 36 marks per balanced census. The following count $m$ gives each individual path probability $m/36$ and reference price $\ln(36/m)$. The same rule applies on every clock.

| Work | Further comparison | $m$ |
|---|---|---:|
| 1 | First collector door after the door back to 0, or second | 12 or 21 |
| 2 | None | 6 |
| 3 | Return to the buyer | 6 |
| 3 | Distinct leaves, $\sigma=+1$ or $-1$ | 3 or 2 |
| 4 | None | 2 |
| 5 | Return to the buyer, or distinct leaves | 2 or 1 |
| 6 or more | None | 1 |

Indeed a path fixes the opening door at every home it visits. The other doors may vary subject only to the preceding doors not pointing to one another. For a single issue the preceding door at the active leaf either points to 0, leaving two possible preceding directions at 0 and $2\cdot3$ other choices for each, or points to collection, allowing another $3\cdot3$. For a path through 0 each untouched leaf gives three choices, reduced to two if 0 previously pointed there. This gives the three-issue asymmetry directly. The untouched leaf loses a choice exactly when the buyer does not precede $C$. The reader checks the table on all 51 paths.

## A volume held independently of the marks

On the 18-grant work survey all 54 recurrent settings give squared ranges $5/9$ from 0 to any leaf and $2/3$ between leaves. Thus the tetrahedral work volume is fixed. Project 0 onto the plane through the leaves. Its projection is the centroid by equal radii. In the sweep from the source direction to the terminal direction seen at 0, use the signed area of the triangle with that centroid and the two named leaves. The leaf order fixes positive orientation. The projected triangle is a third of the equilateral face, so its reading is
$$
 T=\sigma\frac{\sqrt3}{18}.
$$
This construction uses a common calibration on measured copies. The observers need no purchase boundaries to recover the path, and the calibrated triangle is independent of the unknown opening. Reversing the orientation negates the reading. Unsigned ranges or the work count alone cannot distinguish the two prices in this comparison.

At each outlet keep just three-issue paths between distinct leaves. The probability $p$ of positive sense is $3/5$ at balance. For **any** distribution on these two paths, its binary entropy $H$ in nats satisfies
$$
 \Delta H+3\sqrt3\ln(3/2)\,\Delta\langle T\rangle
 =-D_{\rm Bern}(p\Vert 3/5).
$$
Expand the binary relative entropy. The log odds at balance are $\ln(3/2)$ and the distance between the two area readings is $\sqrt3/9$. Thus a single coefficient cancels every first variation of this conditional entropy at balance.

## A change of buyers

Use the [funding comparison](README.md) on the ordinary banks, each with 864 science purchases after warm-up. The transfer changes the relative funding weights of 7 and 65 from one each to $3/2$ and $1/2$, with 0 and 33 unchanged. The count rule predicts the original count of each path multiplied by its buyer's relative weight when this funding applies uniformly over the openings. The [reader](turns.py) uses only the four signed books after the known warm-up. Both funding orders agree with all 51 predictions, including the following at either numbered outlet of each terminal leaf. This is a retrospective check.

| Terminal | Balanced $+,-$ | Transferred $+,-$ | New $p$ |
|---|---|---|---|
| 7 | 12, 8 | 12, 4 | 3/4 |
| 33 | 12, 8 | 6, 12 | 1/3 |
| 65 | 12, 8 | 18, 8 | 9/13 |

Thus the mean signed area decreases at 33 and increases at 7 and 65. When mixing circuits, pool the marked counts before normalizing separately at each outlet. The slopes of entropy at the original circuit have the opposite signs.

The comparison tests a directed transfer and an oriented work triangle. Its change comes from how often each direction occurs at fixed work lengths. It supplies no change of a proper boundary area or identification of this conditional entropy with the full bulk term.

Run `python3 -IBS turns.py` here.
