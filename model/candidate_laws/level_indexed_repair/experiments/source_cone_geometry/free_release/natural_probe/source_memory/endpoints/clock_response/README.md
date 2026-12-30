# How many ticks will an observer record?

On the complete Level 2 screen, two observers can tell which of two distant homes supplied a train of work by counting incoming payments. Home 276 counted **0.44349–0.44428 times** as many ticks as home 266 for buyer 268. For buyer 26 the range was **0.53265–0.53634**. The same two observers, paid doors and 768-grant budget were used in both cases. The clock ratio distinguished the buyer on each of four different deposit preparations. The intervals quoted here enclose the observed ratios rounded outwards. [Question](PLAN.md) · [Forecast before the long trains](HELD.md) · [Train books](train.json.gz)

| Screen and clocks | Continuing budget | Buyer | Limiting count ratio from the door survey | Guaranteed interval at this budget |
|---|---:|---:|---:|---:|
| Level 1, 139 / 85 | 6,144 | 66 | 0.848294 | 0.84097–0.85558 |
| Level 1, 139 / 85 | 6,144 | 6 | 0.832816 | 0.82676–0.83883 |
| Level 2, 276 / 266 | 768 | 268 | 0.443691 | 0.42065–0.46760 |
| Level 2, 276 / 266 | 768 | 26 | 0.534297 | 0.48830–0.58431 |

Each pulse supplied 384 grants locally. The homes kept their journals and ready doors through the next pulse. The budget at which the bands separate was selected using the independently surveyed door network. Sixteen trains on the vacancy, the directly filled catcher and two donor-formed sources passed. Each of the two clocks sees its own local payments between the initial and final clearance. A use as a proper clock would require a physical timing comparison independent of which buyer supplies this work.

### An exact count with the two clock faces covered

For each working home x, let U(x) be the mean U of its three measured payees, plus one if x is the clock home y. Give the collector value zero. Each working home has a path to collection. The maximum principle gives uniqueness. The [certificate](columns.json.gz) satisfies every equation exactly. For a payment from x to v the corrected increment is U(v) minus the mean at x. Each full turn of three doors contributes zero. The initial and final ready door determine the sum R of the remaining increments, even when the intervening books are hidden.

If buyer p supplies n grants and a single initially empty home D gains F units, the number of incoming receipts at y is

    n [U(p) − 1(p=y)] − F [U(D) − 1(D=y)] + R.

Summing U(v)−U(x) over actual payments leaves the endpoint stock change minus the admitted work. Counting one at each issue by y converts that sum to R. Local balance then converts issues to receipts. The integer-valued F comes from two independent bids at the catcher. At a home with one or two unused directions, the absolute remainder is bounded by the largest absolute corrected increment on any of its three doors. Two increments sum to the negative of the third. Summing these maxima gives an explicit error B independent of the number of grants or the starting directions. The coefficient of n therefore gives the limiting count per grant when the same finite balance admits larger purchases. [Finite identities](Research.lean)

At the 384-grant test the before and after purchases and bids recovered **224 pairs of hidden issue and receipt counts**, across seven clocks, eight preparations, two buyers and two levels. The inverse test withheld both payer and budget. With the surveys and vacancy bids, the catcher's single measured receipt count selected the correct payer and 17 or 41 grants in all eight new trials, searching all 158 or 638 working payers and positive integer budgets. The near comparison home also sufficed on these trials. A different single clock on Level 1 left six alternatives at 17 grants and three at 41. Local clock counts alone distinguish the two enrolled long-train buyers under the separate budget calibration above. [Inverse test](INVERSE.md) · [Sealed records](sealed.json.gz)

### What the weighing and the ruler share

Call the solution for clock b at buyer a U_b(a). The working door graph is reciprocal, with three physical doors at each home. Its grounded matrix has diagonal 3 and off-diagonal minus the number of shared doors. It is symmetric positive definite: its quadratic form sums squared differences across internal doors and squared values at working doors to the collector. Zero energy therefore requires every value to vanish. The exact solution is three times the corresponding column of its inverse. Consequently U_b(a)=U_a(b). The limiting squared work length from the four self and cross purchases is [U_a(a)+U_b(b)−2U_b(a)]/3. At 24, 192 and 384 grants the largest absolute errors in the 21 measured squared lengths across all preparations were 0.07961, 0.01062, 0.00535 on Level 1 and 0.09939, 0.01260, 0.00660 on Level 2 (rounded up). This calibration uses only the measured doors and grant unit.

The difference vectors between seven independent addresses in this inverse-matrix inner product have rank six. The rational reader checks every positive pivot of their six-dimensional Gram matrix. An exact flat Euclidean three-dimensional interpretation of all these work lengths is excluded. A curved-distance description has a different test. [Live probe and sixth-station test](../held_motion/live_ruler/README.md)

For a further check, exchange the order of the bounded source formation and the probe purchase. Both legal stabilizations with the same total grants make the same number of issues on every port. For if one stabilization first tried to exceed the other's final issue count at a home, all the other payers have used prefixes of their comparison stacks. The home has received at most the comparison intake, paid just as much and can have at most one unit, so it cannot issue again. Earlier grants can always be introduced at the start for this count argument. Applying it both ways gives equality. Thus the change in a detector's integrated counts caused by the source equals the deferred formation’s count minus the original formation’s count. The signed books check all six differences per enrolled home over 336 purchases. This equality concerns counts. The entries may arrive in different orders.

The [maintained-source test](retained/README.md) keeps the contrast through repeated flights and measures a sustained response. [Calibrating the columns](calibrate.py) needs python-flint. In the simulator environment run `python3 -IB acquire.py`, repeat with `--held`, then run `train.py` and `sealed.py`. Run `python3 -IBS read.py` for the independent exact comparisons and `lake env lean /absolute/path/to/Research.lean` from RER's Lean project.

On the [ordinary Level 202 patch](local_202/README.md), 20 nearby registers recover the local payer and amount using before and after directions and signed boundary traffic, with all exterior stations still operating. An outside release and silence each give zero introduced inside, while their boundary records differ.

On complete Level 1 and 2 screens, two observers recover the order of purchases even when every final door total is the same. A third observer receives both answers. Changing how often the answers agree changes their joint entropy at exactly fixed surveyed work area and volume. [Shared entropy and measured geometry](order_entropy/README.md)
