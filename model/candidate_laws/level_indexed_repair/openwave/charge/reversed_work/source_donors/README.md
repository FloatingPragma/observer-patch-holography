# Reverse a paid source while keeping the buyer fixed · OW-01, OW-02, OW-20

**Reversing one actual payment between two donors changes which observer can spend the optical capture’s one-grant saving.** With L offered a payment before W, the donors save zero grants in the positive direction and one in the negative direction. Their neighbour K can spend the difference. Giving W the first opportunity makes the donors save one in both directions. The same scalar routing rule predicts all four prices, including the result of reversing the order. [Measured books](books.json.gz) · [Reader](read.py) · [Collider replay](replay.json)

### What the observers do

**1 · Substrate.** Use the original 1940 optical launch on a bounded Level 202 chart. The two launch senses make 5,167 or 5,169 paid contacts before the unit rests at X (32676889). D (32676894) issues its last payment to X in both. Compare each flight with its own blank. Every working holding and ready door at the start of the experiment agrees between the matched arms except for the one unit at X. The source apparatus is prepared *after* this cut. On both arms X faces L. [Optical history and earlier X calibration](../../../../experiments/particle_identification/photon/charged_target/converted_pair/rest_probe/README.md)

**2a · Observer measurements.** Bring L (32676876) and W (32670739) to reciprocal ready doors through the same three setup grants and two paid issues in every trial. For sign **+**, give L one grant and let it pay W. For **−**, give W one grant and let it pay L. Both donor books give the direction. Independently give R (32676866) the same two jobs, paying X and then P (32676871). Between them give X one unfunded attempt to pay L. The occupied X succeeds and the blank refuses. R needs one grant for each of its jobs in every case.

Offer the two donors one unfunded opportunity each in the stated order. Next buy six jobs, one on each of L’s three doors followed by one on each of W’s. Then buy three jobs, one on each door of K (32676879), the next neighbour after W on L’s round. Each job starts with a free offer. Only a refusal triggers a one-grant bid. All nine jobs have both a payer and a recipient. Donor and K prices below are external grants.

| Unfunded offers | Source transfer | Donors, blank → catch | K, blank → catch | Total external grants after optical cut, blank → catch |
| --- | --- | ---: | ---: | ---: |
| L then W | + (L → W) | 4 → 4 | 3 → 2 | 13 → 12 |
| L then W | − (W → L) | 5 → 4 | 3 → 3 | 14 → 13 |
| W then L | + (L → W) | 5 → 4 | 2 → 2 | 13 → 12 |
| W then L | − (W → L) | 4 → 3 | 3 → 3 | 13 → 12 |

The total includes three setup grants, one source grant and two buyer grants on every arm, as well as the nine priced jobs. It excludes the earlier optical preparation. The **saving** is each sign’s own blank price minus its caught price. The odd part of the donors’ saving, (positive saving − negative saving)/2, goes from **−½ grant** to **zero** when the offer order reverses. The total saving is **one grant** at both signs in both orders. All jobs are completed here. We did not require every remote door to regain its initial orientation.

### Predict the withheld donor order

Each starting donor refuses its directional issue at zero bid and pays on a bid of one, establishing a holding of one before the sign grant. The signed transfer thus leaves its issuer with one and its payee with two. The independent X calibration gives one extra receipt at L on the caught arm. A single negative-source blank with L first fixes K’s opening holding at zero. In that calibration K receives nothing in the two unfunded opportunities, one grant during the donor basket, and then needs exactly three external grants to pay its three jobs.

The ordinary two-unit issue threshold now predicts the two unfunded responses without fitting the reversed ordering. For instance, after a positive transfer, W has two. If W goes first it pays L, enabling L to pay K on *both* arms. If L goes first, only the catch lets it pay K. The donor basket always transfers one grant in each direction between L and W and one to K. If the holdings just before the basket are $l,w,k$, its external price is $7-l-w$, and K’s subsequent price is $3-k$, throughout the observed range. L needs $4-l$ grants for three issues and W needs $3-w$ after L pays it. The reader derives the table before comparing it with the priced baskets, using the zero/one donor bids, the single calibration blank and the separate X response. Both optical senses and both physical collars agree.

**2b · Shared facts and controls.** L and W pair each donor direction using their signed books. On an actual delivery L records the direction ticket before the X receipt. R records R→X before R→P. These are local orders with a supplied schedule of permitted attempts. A held X keeps the original optical receipt but is given no reply opportunity. Its budgets agree with the blank. A direct grant placed at an otherwise blank X gives the same downstream prices as the optical catch while lacking D’s original delivery. Thus a signed native source and a sign-dependent *donor* reading can coexist with a scalar explanation. An electrical identification still requires an independently calibrated voltage and a product-dependent work response distinguishable from the measured routing.

Run `python3 read.py` here to reconstruct the optical prefix from the earlier flight archive and check the issue/receipt words, local ordinals, refusal-before-grant bids, controls and forecasts on all 32 trials. Run `python3 acquire.py` with NumPy and the repository’s native build tools to repeat all 64 preparations across both collars. [Native acquisition](acquire.py)
