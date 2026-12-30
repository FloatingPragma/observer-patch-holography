# A signed return and its closed work price

**Observer 32674309 can send a positive or a negative ternary current with a grant received through the same physical port.** Its choice of outgoing neighbor sets the sign. Either neighbor returns one job. The catcher and neighbor then restore both of their original doors and holdings. The joint price is three grants for a positive, negative or neutral arriving source. Preloading an independently signed grant at the neighbor reduces each price to two. The charge calibration resolves opposite currents in a measurement whose work bill is insensitive to their signs. [Bilateral tickets and refused bids](books.json.gz) · [Independent reader](read.py)

### 2a and 2b · Send the three sources to the same catcher

Start a freely moving job at X = 33360896, Z = 32676864 or Y = 32674305 on separate copies. Independently calibrated increments for a direct grant there are respectively +1, −1 and 0 modulo three. Both X and Z pay Y. Y pays forwarder 32674310 and the forwarder pays catcher C on C’s first receipt. Use each of the two physical catchers C = 32674307 or 32674309 on a separate mounting. All three sources produce exactly the same incoming ticket at each C. The calibrated remainder crossing each inbound edge is zero because every payee has zero stock coefficient. The nonzero source remainder stays in its original donor’s changed door. A direct loading at C gives the same work prices without that first receipt. [Independent charge calibration](../../../../../../../../charge/README.md) · [Harmonic calibration at these catchers](../README.md)

Choose a neighbor D of C other than the forwarder. Prepare their doors to face each other. On separate trials give D either no grant or one grant **after arrival**, holding D until the purchase. At the right catcher 32674309, the two choices of D give genuine opposite local increments for this grant. At the left catcher 32674307 both independently read zero. D was already occupied in every arm, including the blank. For a fixed C and D the mounting and receiving contact are held throughout the source comparison.

| Catcher C | Neighbor D | Current on C → D | Current on D → C |
|---:|---:|---:|---:|
| 32674309 | 33360898 | −1 | 0 |
| 32674309 | 32674332 | +1 | 0 |
| 32674307 | 32674328 | 0 | 0 |
| 32674307 | 32676868 | 0 | 0 |

Buy one issue at C, then one at D. Supply a grant only after a refusal. C pays D, then D pays C on C’s second receipt for an arriving source. D has its previous holding again. A fresh paid door test at each station gives changes of $+q_D$ at D and $-q_D$ at C relative to the pre-purchase panel, including when D had its own grant. The currency here is the same conserved three-valued reading on both stations. In particular the nonzero change at D after the return sits in its next-door reading. It is independently resolved even when all the work bills below agree.

### Close both stations and account for the exterior

Let D buy its remaining two issues and then C its remaining two. Each station has paid every door once. Bids on new copies confirm that both again hold one unit and face their original partner. Exactly four outward payments cross the two-station boundary, one through each of its four other doors. The exterior retains those payments and the upstream launch records.

| Added grants to finish six jobs | Reference absent | One grant initially at D |
|---|---:|---:|
| No source | 4 | 3 |
| Positive, negative or neutral arriving source | 3 | 2 |
| Direct loading at C | 3 | 2 |

Each deposit saves one grant whether or not the other is present, so their interaction in this closed work price is exactly zero. Conservation of work predicts the entire table from the four exterior payments and restoration of both holdings. On each fixed mounting the full purchase tickets, refusals, return bids and final bids also agree across the three arriving sources. The result tests two opposite reference grants at **different physical neighbors** of the same right catcher. The source comparison does use the identical final contact, even at the byte level. A single incoming job at either catcher changes its local ternary reading by zero for any guide, since a receipt changes its stock and leaves its door fixed.

### A calibration that would select the integer reading

Suppose the same real, residue-compatible, additive meter applies when the former terminal catchers are opened to pay all three doors. The [original bank equations](../README.md) with supplied adjoining gains $h_X=+1$ and $h_Z=-1$ give $h_Y=3k$, $h_W=9k$ and $h_L+h_R=24k$. In one complete turn a catcher's three outgoing gains must sum to three times its stock gain. Both catchers pay W once. Subtract those two W payments to get a prediction for the **four indicated neighbors together**:

$$\sum_D h_D=3(h_L+h_R)-2h_W=54k.$$

If all four integer gains have magnitude at most 14, their residues $(0,0,-1,+1)$ restrict the sum to $[-51,51]$, forcing $k=0$. The bound is sharp for these four gains. Allow magnitude 15 and both $k=+1$ and $k=-1$ have realizations satisfying the old bank, the actual new full turns and all measured residues. The reader constructs both. Alternatively, an independent real calibration finding **equal and opposite** gains at the two signed neighbors would cancel their contribution. Then magnitudes strictly below 27 at the two zero-remainder neighbors would suffice. These predictions require transfer of the same meter across the held and opened apparatus.

The measurements above give the four residues and work prices. They put no real-gain bound on any neighbor. The [earlier circulating-current challenge](../../../../../../../../families/cyclotron/NATIVE.md) used the two signed neighbors for injection and recorded the left catcher's work. The reciprocal purchase here also resolves the right catcher's outgoing current and restores both participating stations.

Run `python3 -IBS read.py` to reconstruct all 40 trials from their books, including 240 successful jobs in the closing purchases and 108 grants paid after refusals. Run `python3 -IB acquire.py` to reacquire identical records on the prepared Level 202 collars of widths four and six. The clock labels are local receipt numbers. The charge orientation, guides, inspected copies and issue permissions are supplied. [Replay](replay.json)
