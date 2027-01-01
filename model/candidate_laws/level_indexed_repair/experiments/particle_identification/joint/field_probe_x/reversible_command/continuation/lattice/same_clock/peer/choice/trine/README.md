# A relative sign at fixed counts

**2a and 2b · A calibrated second measurement.** Two exterior observers each read one payment. Count a positive result when the two signs agree. A switch inside the source changes which of two relays pays first. The original comparison Z gives the **same pair of signs on every matched trial**. The second comparison L changes from eight positive results in eight trials to two.

| What the observers compare | Before exchanging the instructions | With the exchange |
|---|---:|---:|
| Z, first member on each side | 2/8 | 2/8 |
| L, first on A and second on B | 8/8 | 2/8 |
| R, second on A and first on B | 2/8 | 8/8 |
| D, second on both | 4/8 | 4/8 |

These are separate choices on copies of the same preparation. The table uses the positive L preparation. A single run exposes only the chosen comparison. Each individual reader sees four of each sign in every column. The distinction appears when the readers compare records.

In a [second delivery experiment](share/README.md), one observer makes this comparison on two local receipts. [Changing just one gate](CALIBRATION.md) tests how much the readers can learn about order agreement and which clock assumptions enter the interpretation.

The [three-pair experiment](quarter/README.md) distinguishes an intermediate phase from an equal mixture of these two endpoints on the observer’s third receipt.

## Why call this a sign?

In a common positive matrix description that identifies indistinguishable mixtures, the [full table forces two noncommuting directions](PROOF.md). In the basis picked out by Z the two preparations have amplitudes

$$
(1/2,\sqrt{3}/2) \qquad\text{and}\qquad (1/2,-\sqrt{3}/2).
$$

That relative sign accounts for all four readings. The two directions and the sign exchange follow from the table under the stated representation assumptions. No amplitude or Born sampler enters the repair. A classical account is also explicit. It keeps different hidden distributions even where exterior observers cannot distinguish the mixtures.

The operation chooses between two completions of a common preparation. The relays already carry both instructions. This result supplies no reversible transformation on an already delivered system, arbitrary complex phase, autonomous oscillation or proper time. The [earlier first-receipt test](../../phase/README.md) allowed a third order to reveal the common assignment. The new placement limits what any exterior test can retrieve.

## The physical experiment

The complete Level 4 sphere and each bounded Level 202 collar use a **fixed opening** for every setting. There are two private groups, A and B. In each group the 13 stations in [the source layout](device.py) participate in preparation. They include the two neighbours U and V that will be questioned. The other observers may pool their entire records from the end of preparation and direct future payments based on those records. The preparer's orders, tickets and private books are excluded. Allowing the sources themselves to report their histories changes the question.

| Placement | A's readers for first / second | B's readers for first / second |
|---|---|---|
| Complete Level 4 | 5 / 516 | 15 / 48 |
| Level 202, width 5 | 32676865 / 32670722 | 32670733 / 32670820 |
| Level 202, width 6 | 32676865 / 32670722 | 32670821 / 32670732 |

Each entry is an address. The two 202 placements differ. The timing rule is common. Each selected observer uses its first receipt. Agreement here means comparing the two books. No travel time between the readers is assumed.

1. **Write the instructions.** U starts with labels 3, V with 5, in bit-mask notation. Each writer starts with 3 or 5 and receives 7. Paying before that receipt transmits the original mask. Paying afterwards transmits 7. Six such two-payment orders load the two U stations and four relays. No payment has left either group.
2. **Choose the order.** In each group one relay pays gate G. G pays V. Both relays then receive 7, and the remaining relay pays G. Reversing the choice in both groups exchanges the split instructions. G receives twice and pays once, on its first credit, in either order. The registered preparation holds and releases payments and retires fixed stocks. The [native acquisition](acquire.py) checks 22 directed payments in preparation, identical final stocks, hands and local counts, no pages or clock marks and mask 7 on every helper. Private history differs.
3. **Choose a comparison.** Add two units to one member of each [facing pair](../README.md), then allow ordinary service until quiet. The chosen member first pays its partner and then the exterior reader. That reader sees the original mask as positive or 7 as negative. The other member has already acquired 7 before it can pay. Its earlier distinction cannot be recovered by further exterior service.

## Where the weights enter

The controller uses **eight equally counted instructions** for each sign and source setting. Three independent bits specify the common orientation, whether to split a pair and a side choice. A split gives the two members opposite signs. The Z preparation splits one chosen pair and optionally both. The L preparation tries splitting A. If A stays together B must split, otherwise the side bit decides B's split. One comparison is fixed in each case. The [source code](device.py) specifies the order at every writer.

These choices are supplied. They ensure a fair D comparison and symmetry of the two other unfixed questions. The [proof](PROOF.md) derives the remaining frequencies. In a control on the same records, retaining only one side choice keeps every individual sign and D fair while violating the predicted table. The experiment does not show that settlement selects these preparations or weights.

## Replay

Run `python3 -IBS read.py` here. The [checker](read.py) reproduces every issue and receipt in [768 trials](orders.json.gz), checks the swap on each ticket, tests all sixteen adaptive choices of two signs and compares the three equal mixtures. With the reference dependencies, `python3 -IB acquire.py` regenerates all books. The 768 trials comprise three placements, two preparation settings, two signs, eight tickets, two relay orders and four measurement choices. They are a finite census with no statistical error assigned.
