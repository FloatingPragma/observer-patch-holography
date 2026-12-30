# Can a work detector give a half-unit reading on two whole captures?

**Yes. W measured one unit on either capture alone. On the pair, its fluctuation estimate gave one half when the buyer already held a unit.** Starting the buyer empty restored a one-unit estimate. Opening both gates together reveals the cause directly in W’s payment book. This supplies a control for a proposed fractional-charge measurement. The quantity measured here is spendable work. [Rest standard](../README.md) · [Frozen comparisons](PLAN.md) · [Observer books](books.json.gz)

## What W records (1, 2a)

Two vacancies six contacts apart on a bounded Level 202 patch catch separate ordinary flights. A receives from 32676889 and B from 32674315. After capture, two local switches each direct one grant either to the usual probe emitter or to an initially vacant neighbour. At an open switch the catcher receives the probe payment. At a closed switch the bystander retains the grant. Both grants are paid at every setting. The single-capture and blank runs use the same switches. Each pair of settings starts from the same capture for that source preparation.

For each bid of zero, one or two new grants at buyer M, W (32674310) looks for an M payment in its own receipts before the closing receipt from K. The price is the smallest successful bid. Subtract it from the blank price at the same gate setting and buyer occupancy. W needs only the bid schedule, the blank and its own payer sequence. Both intake orders and both collars gave the same prices. There were 864 completed native bids, including blanks and controls. [Acquisition](acquire.py) · [Independent payment reader](read.py)

| Two catches, held before switching | Both closed | Only A | Only B | Both open |
|---|---:|---:|---:|---:|
| W’s saving, M initially empty | 0 | 1 | 1 | 2 |
| W’s saving, M initially occupied | 0 | 1 | 1 | 1 |

Each single separately saves one at its own open switch on either buyer. Only the two-open reading reveals saturation. Subtracting the two single readings from the joint reading gives zero on the empty buyer and −1 on the occupied buyer.

## A held comparison at a second transmission fraction

Give each of the four gate pairs equal weight. Each switch opens with frequency $p=1/2$, independently of the other. For two separately switchable, additive amounts $x,y$, the mean delivered is $p(x+y)$ and its variance is $p(1-p)(x^2+y^2)$. Their ratio $q_* = \mathrm{Var}(Q)/[(1-p)\,\mathrm{mean}(Q)]$ gives $(x^2+y^2)/(x+y)$. A whole packet gives one in its own unit. Two independently switched halves of that packet would give one half. This is an exact average over enrolled settings. No source probabilities or physical event rate enter. Partition noise in electrical transport motivates the comparison. [Blanter and Büttiker](https://arxiv.org/abs/cond-mat/9910158)

The held menu gives each arm its own **second** closed setting, which pays a different vacant neighbour. Using all nine physical settings once sets $p=1/3$. An additive pair again gives $q_*=1$. An occupied buyer records any nonempty selection as one, so its predicted estimate is $1-p$. W measured **1/2** on the four-setting menu and **2/3** on the nine-setting menu. Both singly loaded calibrations gave one on both menus.

Even an additive detector can be misread when the switches are correlated. On the empty buyer, restricting the four native settings to both-open or both-closed gives $q_*=2$. Admitting exactly one arm gives zero. Both menus preserve the two marginal opening frequencies. The source, buyer and isolated work preparations are identical.

## Which charge premise does this address?

The doubly open and crossed settings test additivity and independent selection using a common observer. On this detector the apparent half failed the held transmission test. Two putative daughters that always take the same gate can still imitate one unit on every enrolled setting. Establishing electric charge requires an independent coupling of each isolated product to the same signed electric standard. The existing OPH matter-code theorem then excludes sharp halves on its covered domain. [Electric turn and product coverage](../../../../../openwave/charge/coverage/TURN.md) · [Independent phase standards](../../../charge/ordinary_source/phase_subdivision/chamber/README.md)

Run `python3 -IBS read.py` for the archived prices and exact ratios. In the reference NumPy environment, `python3 -IB acquire.py` repeats the ordinary law on both collars and compares the archive after decompression.
