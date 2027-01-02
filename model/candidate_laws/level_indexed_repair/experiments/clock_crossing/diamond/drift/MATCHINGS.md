# Change the partners, keep the same events

**Level-indexed repair v0.1 · 2a and 2b.** A wider comparison in the [same settled books](README.md) raises the necessary relative error above **8% in squared flight time**. This is a retrospective test of a common positive quadratic form in the chosen contact chart. The final law remains open.

The key change is to use each event once in a successful comparison and once in a failed one. The instruments may now have different handling costs at every event. The proof uses no assumption about how much time passes between two closes.

## What the readers can compare

Number the six entries in each row cyclically from zero.

| Release | Role | Stations in order |
|---|---|---|
| Complete Level 4 | Send | 18, 208, 3174, 3324, 1866, 1598 |
| Complete Level 4 | Receive | 3230, 1874, 1584, 118, 250, 3114 |
| Bounded Level 202 | Send | 3456, 3810, 1340, 120, 446, 2438 |
| Bounded Level 202 | Receive | 22, 750, 2756, 3830, 3424, 1100 |

For instance, on Level 4 at close 18, station 3230 has station 18's first close but lacks station 208's first close. Each receiver likewise knows the close at its own index and lacks the next sender's. For starts k from 1 through 8 the latest sender closes at receiver close k+17 are k and k−1. The first pair means credits 3 and 0. Zero means no positive sender credit yet.

Use the [original survey](mount.py) with the same bases. Let R(x,y)=(−y,x+y), and take senders pᵢ=Rⁱ(−9,1), receivers qᵢ=Rⁱ(8,1). The shorter displacement qᵢ−pᵢ is 17aᵢ with aᵢ=Rⁱ(1,0). The longer qᵢ₋₁−pᵢ is 9bᵢ with bᵢ=Rⁱ(2,−1). Here shorter and longer refer to contact distances 17 and 18.

[Verification](matchings.py) uses four releases across two levels and two priorities. It uses 45 stations per release and two additional comparisons on four-corner panels. For each panel take all four corners as senders at close k and as receivers at k+h. Match each sender to its partner along one side, then along the other.

| Panel | First side hits | Second side misses | h | Paired questions per release and priority |
|---|---|---|---:|---:|
| Six ordered pairs of different axes | 8a | 9a′ | 8 | 408 |
| Three axes with their transverse directions | 11a | 6b | 11 | 168 |
| Two lists of six stations | 17a | 9b | 17 | 48 |

The axes up to sign are (1,0), (0,1), (1,−1). In the second row pair them with (1,−2), (2,−1), (1,1) respectively. These are the three b directions up to sign and permutation. The code fixes every corner. Every start from 1 to 25−h gives the stated result. All 2,496 paired questions reuse the original books. At k=1 a backward trace through the individual tickets independently checks all six final cuts per release and priority. The separate native monitors of the [shorter experiment](ERROR.md) were not used for these longer links.

## What follows before any geometry

Give the source event u a date tᵤ and a sending cost sᵤ. Give the receiving event v a date tᵥ and an intake cost rᵥ. A mark is known exactly when

    tᵥ − tᵤ ≥ sᵤ + Lᵤᵥ + rᵥ.

Sum over either assignment of partners. Both use the same source and destination events, including the precise local close numbers. Hence the total flight delay L on the successful assignment is strictly smaller than on the failed one. Even the event costs drop out. This is the coordinate-free conclusion. Different delays depending jointly on both partners, or a missed report above threshold, need a separate model.

## How large a correction does the chart need?

Take a single positive quadratic form Q. Suppose every directed flight on displacement z obeys

    (1−e)Q(z) ≤ Lᵤᵥ² ≤ (1+e)Q(z).

Assume e≤0.08 and put r=(1+e)/(1−e)≤27/23. Write Aᵢ=√Q(aᵢ), Bᵢ=√Q(bᵢ). Over all six rotations, ∑Bᵢ²=3∑Aᵢ² by summing the outer products. The same identity holds for any choice of one sign per direction.

* The 11 and 12 contact panels alone force 121(1−e)<108(1+e), by squaring each panel comparison and summing as in the [first bound](ERROR.md). That already requires e>13/229.
* The 8 and 9 contact panels give max Aᵢ / min Aᵢ < (9/8)√r < 5/4. Put m=min Aᵢ and S=∑Aᵢ. Summing (Aᵢ−m)(5m/4−Aᵢ)≥0 gives ∑Aᵢ²≤9mS/4−15m²/2≤27S²/160, by maximizing over m.
* The six matches give 17√(1−e) S < 9√(1+e) ∑Bᵢ. Cauchy's inequality gives (∑Bᵢ)² ≤ 6∑Bᵢ² = 18∑Aᵢ². Together these require 289 × 80 × 23 < 243 × 81 × 27. But the left side is 531,760 and the right side is 531,441.

Thus e>0.08. The 8 and 9 comparison and the six matches suffice. We claim no optimum on all these links. In particular squaring a sum as if it were the sum of squares would lose the effect of anisotropy.

These additional directions explain why the [sharp example on twelve links](ERROR.md) cannot extend to all the books with the same dates. For small positive δ it puts 6b at 10.5+1.5δ closes, allowing the report by 11, while the books withhold it. The comparison tests a common linear interpretation of roster displacements. It cannot alone exclude a nonlinear reconstruction, a signal extracted from other readings, or a history-dependent route. The [four-station test](../GEOMETRY.md) uses other preparations without this linear interpretation.

Run `python3 -IBS matchings.py` from this directory. The [archive hashes](README.md#replay-and-custody) are unchanged.
