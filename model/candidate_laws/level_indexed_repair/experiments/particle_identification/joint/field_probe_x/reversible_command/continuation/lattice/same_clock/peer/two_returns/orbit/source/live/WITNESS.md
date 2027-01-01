# A clock comparison finds the moved payment

**2a and 2b · Two new pairs of bounded Level 202 settlements.** Only F and U change the order of their local payments. Every other observer has exactly the same ordinary payment record through settlement. Yet a receiver W can tell which command ran. The answer is in the latest count from V delivered to W, on a particular receipt in W's own book.

| F | Payee U | Clock V | Receiver W | W's receipt | Last V count, earlier command | Last V count, later command |
|---:|---:|---:|---:|---:|---:|---:|
| 663005 | 662994 | 663006 | 662829 | 75 | 122 → **124** | 122 → **122** |
| 1727667 | 1727676 | 1728332 | 1727653 | 140 | 140 → **142** | 140 → **140** |

Each arrow starts one receipt earlier at W. If V's delivered count rises by two, predict that F's first code 7 stays at 7 on the next comparison. If it stays unchanged, predict 6. All four match. We chose the registration and receipt after checking causal paths on the ordinary books. This is a resolved comparison on those histories. A second pair of observers Y and H cannot distinguish either command even with their registered marks.

## What moved

Use the [source opening](../README.md) with 321 units at P, H, D and one at each other branch station. Start with one extra at F on the first placement, zero on the second, no Y extra and no early intervention. Reserve a single unit for F on both commands. Give it after F finishes group $g$ or one group later. Use $g=65,67$ respectively. Finish settlement in both traversal orders. The number of sends and receipts on every door is unchanged.

The first code 7 on [F's reading](README.md) has index $j=g$ and becomes available when group $t=g+2$ closes. Both commands have identical U records through $j$ and V records through $t$ in the paired bit streams, all the way from group one. But in groups $g+1,g+2$ U sees **10** or **01**, while V sees **11**. This time even the whole earlier aligned history cannot substitute for the pending payment.

All 164 and 163 other active stations respectively keep identical ordered door words. A reading of V reaches W through intermediate payments. Follow the matching issue and receipt on each directed door, retaining the greatest V receipt number known so far. The projection reproduces every registered mark in both experiments. At the first and next code readings at F, the latest W receipts in their causal pasts are 73 and 76 on the first placement, 139 and 144 on the second. Thus the distinguishing W reading is already in the causal past of F's next test. This last statement uses matched paths. W and F did not exchange a separate registered clock signal here.

This distinction matters when deciding which histories agree. The ordinary word of every outside observer and all Y,H clock comparisons agree. A permitted V,W registration resolves a difference in the causal order available to observers outside F,U. A comparison must specify the readers and the clocks they can actually exchange.

## A single delayed question about the three preparations

Take the eight dates for each of Z, L and R on one [completed book](README.md#choose-now-compare-later). Keep the original sign $c_i(v)$ or its negative for the complementary preparation. Test just **one** binary agreement per date. Report neither the retained sign nor any extra label.

* If the test sign depends only on the path of five codes from $j$ to $j+4$, the pooled positive and complementary preparations always tie. For each path, the signed counts of the three positive preparations sum to zero. The four moving codes each undergo a deterministic rotation and 7 stays fixed.
* Let F instead compare its retained sign to whether it paid U at **$j+4$**, using $+1$ for paid. That group is still ahead when F accepts the date. Z, L, R give **6, 1, 4** agreements out of eight. The positive pool gives **11/24** and the complements **13/24**. The moving contributions still cancel between the two pools. At code 7 the delayed U omissions have one excess positive sign. A code 7 can describe agreement by payment or by omission.

The [count](pooled.py) holds on each of the earlier 256 completed releases and all four new releases. This uses one reported bit, with access inside F to an individual payment. A reader restricted to the codes cannot implement this question. The sign choice and selection rule are supplied.

**Implication for a quantum calibration.** For a public experiment allowing only one such signed answer at a time, mixing a preparation equally with its complement makes every answer fair. If that equality gives one common density and the earlier sharp comparisons hold exactly, the [two-trine argument](../../../../choice/trine/quarter/PROOF.md#the-two-trines) gives $Z+L+R=0$ on its support. Hence the two pools have the same density. Any common effect must give the same frequency on both. The measured difference forces an error of at least **1/24** on one pool. This excludes that specific description with the extra question. A larger record available to F can distinguish preparations, and imposing the same density there would require a separate argument.

## Reproduce

Run `python3 -IBS witness.py` for the [independent path replay](witness.py) of [the ordinary books and Y,H marks](shift.json.gz) and [the V,W registration](relay.json.gz). Run `python3 -IBS pooled.py` for the eight-date comparison on the earlier releases. To regenerate and check both archives with NumPy and a C compiler, run `python3 -IB acquire.py` and `python3 -IB register.py`. The [second registration](register.py) checks every door word against the [first run](acquire.py).
