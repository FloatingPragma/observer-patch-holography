# Two return periods from one buyer's bills

**2a and 2b · Level-indexed repair v0.1, two bounded Level 202 placements.** P prices the same job after each of 25 consecutive intakes. Without reading which inlet paid, the prices identify two repeating patterns of periods **eight and three**. They predict every later arrival in the next 48 intakes and every reserved price. The faster pattern pays for **one** job per cycle and the slower for **three**. One conversion from jobs per cycle to frequency fails even with no further funding of the release.

[Payment books and purchases](books.json.gz) · [Native acquisition](acquire.py) · [Replay and forecast](check.py)

## Preparation and predictions

The [earlier two streams](../README.md) had periods eight and four with an extra active donor on the faster side. Here P is the only donor to either branch. We selected the geometry by looking for a two-station branch S–X and a single station T beside the same buyer, with no additional working neighbours on either branch.

| Width | Buyer P | Clock partner H | S | X | T |
|---|---:|---:|---:|---:|---:|
| 5 | 7317592 | 7317599 | 7317581 | 7295026 | 7317571 |
| 7 | 167772 | 167763 | 167749 | 167750 | 167775 |

Start P and H with 321 units each and S, X, T with one each. Other stocks, hands, masks and books start empty or zero. For the control move just T's initial hand from door zero to door one. Allow ordinary service to settlement. Purchases and passive registrations use copies. A P intake is the group of receipts after a full turn of three issues and before the next turn. Each contains one payment from H. Count those receipts locally. P and H are guaranteed enough stock for the first 96 turns even without income.

The [branch balance](../COUNTS.md) gives eight inputs to S per repeat with three turns at S and one at X. A single T repeats after three inputs and one turn. Each full turn pays P once. These give the predictions to check against the actual books. In 48 intakes the branch counts should be 18 and 16. The first 24 increments of P's price, between intakes 24 and 48, set the phases. Reserve the individual inlets, both returned marks, the next 48 intakes and eight later prices for comparison. Both service traversal orders must agree.

## Recovering the rhythms without giving the reader their periods

On a copy, pause everyone else. Have P make 360 payments, adding a fresh unit only when necessary. Let $B_j$ count these additions after intake $j$. P spends three units and receives one from H per intake, so the number of branch payments is

$$D_j=2+B_{j-1}-B_j.$$

This uses the actual shortfalls on the copies. No opening balance or inlet history enters the subtraction.

The 24 differences give a cyclic word with least period 24. Assume two nonnegative binary words each repeating with a **proper divisor** of 24. The least common multiple of their periods must be 24. One period must supply the factor eight and the other the factor three. Hence the first divides eight and the second divides twelve. Take the minima of D at each fixed residue modulo eight and separately modulo twelve. Each minimum is an upper bound for its component. The two bounds sum to the observed D everywhere, forcing equality. The second word has fundamental period three. This identifies the two rhythms up to their names. The longer branch predicts which inlet has period eight.

| From intake 25 | S word | T word | Control T word |
|---|---|---|---|
| Width 5 | 00100101 | 100 | 001 |
| Width 7 | 00100101 | 010 | 100 |

The initial hand change advances T by one position and leaves S unchanged. All four releases have prices 71, 102 and 164 at intakes 24, 48 and 96. Repeating the recovered words predicts **384/384** reserved inlet bits and **32/32** later prices at intakes 49, 53, 59, 67, 71, 72, 89 and 96. The 62 extra grants over the last 48 intakes equal 96 minus the predicted 34 deposits. These are exact overlapping comparisons.

**Control on identification.** Without the shorter periods, swap the inlet assignments on one S-only and one T-only arrival. The replay constructs two period-24 alternatives that keep each branch total and every price while changing the inlet prediction. The actual door records distinguish them.

## What the other observer can check

Register P with T or S on separate copies. On a payment back to P, the incoming mark gives the sender's latest receipt count. At that numbered receipt the sender's book gives the P credit it had learned. On every such return through intake 96 this equals P's credit at the preceding complete intake. P's three issues carry that credit. Either neighbour receives it and pays back before P issues again on a responding turn.

Register X with H on another copy. A mark from H carried by P through S reaches X. When X pays S, S can reach P in that intake since S now has both P's input and X's return, and its last issue was to X. P then pays H on its next turn. The [same mark comparison](../COUNTS.md) predicts three intervening P contacts at H. From H’s P receipt 25 through 96, H gets nine new X reports on each release. At width five the first is X credit 9 on receipt 25. At width seven it is X credit 11 on receipt 31. Each next report advances X by three and H by eight. All 36 round trips give the predicted three contacts. The copies have identical underlying payment books. The durations in physical units remain open.

## What the work test excludes

Count the same 48 intakes once for both branches. The ratio of completed cycles T to S is $16/6=8/3$. The corresponding jobs saved per cycle have ratio $1/3$. Changing the common elapsed duration cannot remove the factor of eight between these ratios. This excludes identifying the work delivered to P per cycle with an energy proportional to frequency by one fixed conversion on this apparatus. A finite supply keeps both branches active. Which reading, if any, measures the energy of a freely propagating excitation remains open.

Run `python3 -IBS check.py` here. It replays the local payment books, all purchased jobs, the three registrations and the forecasts. With the [native dependencies](../README.md#replay), run `python3 -IBu acquire.py` to reproduce the archive and check both traversal orders.
