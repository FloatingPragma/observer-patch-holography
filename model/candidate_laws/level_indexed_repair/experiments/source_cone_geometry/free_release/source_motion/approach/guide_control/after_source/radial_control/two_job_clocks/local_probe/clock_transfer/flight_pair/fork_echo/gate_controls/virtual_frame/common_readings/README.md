# Two clock readings identify a separately priced source on the Level 202 fork

At a marked return from Y to O, let **f** be the number of F pilots already received by Y when Y pays O. Let **k** be the number of K pilots already received by O when O receives that very payment. The pair identifies the least grant that bought a payment at a third station, C, on a separate copy at the arrival of O’s query. Across these preparations the price is **1 + f − k grants**. A common clock rate, synchronization and an assigned speed are unnecessary. [Source bids and payment protocol](../../matched/README.md) · [Independent joint reader](read.py)

**Calibration and held comparison (2a, 2b).** Use the two K21 ring preparations with 222 funding and the long flight to learn which count difference names which price. One grant identifies the occupied preparation and two the vacant one. The same lookup predicts **62 of 62** remaining prices across the K21 and K39 openings, two guides, two funding patterns and four flight histories. These are held comparisons within an existing archive. C’s bid is made on its own disposable continuation. The ruler branches separately from the end of Y’s first marked issuing visit. The reader matches the original query and return to the standardized bid acquisition by their four actual station/entry pairs. It matches the ruler to the first marked issue, its peer’s signed receipt and the end of that issuing visit. [Marked signals](../../README.md) · [Bid acquisition](../../matched/acquire.py) · [Five-station acquisition](../acquire.py)

| Known K21 ring setting | C's price | Y’s first marked exit and F count | Squared F–O work range, dose 96 | F count at Y's issue to O | K count at O's receipt |
|---|---:|---|---:|---:|---:|
| 233 funding | 2 | F, 25 | 71/72 | 25 | 24 |
| 233 funding | 1 | F, 25 | 71/72 | 25 | 25 |

All four flight histories reproduce both rows. The first exit, its local date and this independent range are identical. Adding O’s receipt separates the two source bids. Over all 64 shots, substituting Y’s first marked issue for its issue **to O** gives six wrong prices. On the K39 ring, Y can pay F before returning a payment to O.

The comparison also holds on **all 234 ordinary Y→O payments** in the 32 underlying books. These include payments selected for the marked experiment and cannot be counted as independent repetitions. On each book a single such paired ticket identifies its enrolled price class. Direct bids establish that price at the gated query cuts. A new bid would be needed to price C at another event. Reversing the direction gives **12 wrong readings in 3,808** ordinary O→Y payments. The difference of the two recorded counts depends on which ticket they date.

### How much source information reached these instruments?

Choose either source price with probability one half, independently choose one of the eight guide/funding/gate settings uniformly and tell the reader that setting. Each setting has four flight variants. The first-exit label separates the source prices at three settings (K21 ring 222 and both K39 ring settings). At the other five it is identical. Thus the first exit supplies exactly **3/8 bit** of mutual information about the price conditional on the setting. The matched pair of pilot counts recovers **1 bit**. On the two rows in the table the first-exit/date/range triple supplies zero bits and adding the recipient count recovers the bit. These are Shannon information values for the stated sampling experiment. Assigning an entropy to a physical region, an area response or a particle population would require a physical ensemble and a link from its alternatives to the same observations.

### How much straight geometry do two independent ranges fix?

The [contact chart](../positions.py) uses three unit lattice directions for the Y–F, Y–O and Y–P contacts. All 28 signed contacts differ by one such basis vector, and all 26 observed station coordinates have sum 0 or 1. Give each contact squared length $a=2/3$ in this chart. Suppose first that independent straight rulers gave **both** F–O and F–P length 1. This fixes the F·O and F·P inner products to $b=1/6$. Let $z$ be O·P, with vectors taken from Y. The Gram determinant factors as

$$
(a-z)\,[a(a+z)-2b^2].
$$

Any $-7/12<z<2/3$ gives a positive definite chart. At $z=-7/12$ the null direction is $(-1,2,2)$. A nonzero integer multiple has coordinate sum of magnitude at least 3, so no two of the 26 stations coincide even in this plane. The other endpoint merges O and P. Hence within these realizations the **full interval** of possible O–P lengths is $(0,\sqrt{5/2}]$. The symmetric chart has tetrahedral volume 1/12. The plane has volume zero, with the very same two straight calibrations.

**Use the actual purchases as exact straight calibrations.** On each of the 128 five-station dose tables, fix F–O and F–P to their measured work lengths. One injective chart also matches the third purchased squared length O–P, below 11/10 in all tables. In another injective chart all 26 stations lie in a plane and O–P squared exceeds 12/5 on each table. To construct it, put O and P on opposite sides of the F axis with the same measured projections onto it. The reader verifies exact squared inequalities and checks every pair of stations for coincidence. Both charts keep every contact length and admit the same [signed causal datings](../README.md); these datings preserve the observed order. The buyers still get the same tickets. This is a separate pair of charts for each measured table. Accepting a **third** independent straight O–P measurement near the work reading would exclude these planar alternatives. Using all ten purchases as straight distances in one flat 3D chart already fails the five-station test. [Exact constructions](geometry.py) · [Five-station rank test](../ruler.py)

**Particle and gravity interpretation.** One source-sensitive signal is identifiable on a dated ticket against a separately purchased reference. Its receipt does not measure a free propagation speed, energy–momentum dispersion, electromagnetic polarization or charged-particle inertia. The clocks that read the source bit fit both spatial accounts. The [prompt-service control](../../matched/README.md) also changes a large echo delay at the same priced source. A comparison that could advance both questions is an independently calibrated straight O–P range during the same freely propagating excitation, with the source bid and reflector service held fixed. That comparison could distinguish the charts before converting the signal’s elapsed time into speed or a gravitational delay.

Run `python3 -IBS read.py` here. It reads the archived purchases and signed books and verifies the two charts with exact arithmetic.
