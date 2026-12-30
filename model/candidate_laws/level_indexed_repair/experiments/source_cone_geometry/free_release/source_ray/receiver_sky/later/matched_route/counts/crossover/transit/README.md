# How long could the signal itself have travelled?

E hears 21 echoes from C. Suppose E assigns one unit of duration to each interval between its own motor receipts. If every outward trip takes the same time *u* and every return takes the same time *v*, the two complete notebooks allow **exactly** the positive pairs with `u + v < 2`. Thus a common travel time in both directions can be anywhere strictly between zero and one of E’s periods. C’s clock may drift arbitrarily. Adding the assumption that C’s period equals E’s gives the same bounds. These are limits on what the registered measurements determine.

**The shortest closed comparison.** An occupied C can reply to the first payment. A vacant C must wait for the second. On every shot E issues the payment that suffices in its bin *b*, C receives it, C issues the reply, and E receives the reply in its bin `b + 1`. Bin *k* means strictly after receipt of E’s *k*-th clock payment and strictly before its next one. Both flights and the intervening wait lie between marks *b* and `b + 2`. This proves the upper bound using E’s observations alone. With uneven E ticks the same argument bounds the sum of the two travel times by the duration E assigns to *those two particular intervals*.

### Why each pair inside the triangle really fits

1. In the [verified equal-period reconstruction](../README.md), both observers’ motor marks have integer dates. Each bin contains at most one science ticket. Both endpoints of the ticket lie strictly inside the bin, issue before receipt. For any chosen `0 < d < 1`, move its endpoints to the bin’s midpoint minus and plus `d/2`. A strictly increasing piecewise linear change of dates within the bin fixes its ends and carries the two old dates to the two new ones. Applying that change to **every** event in the bin preserves every clock mark and signed order. This also works with a different *d* for every science ticket. One can, for example, assign almost a period in either direction on the occupied shots and almost zero on the vacant shots, or reverse that choice.
2. For positive *u* and *v* with `u + v < 2`, first choose `d = (u + v)/2` for all flights. Removing the science tickets disconnects the E and C groups of observers. The reader checks this with every other issued and received payment, including clock motors and retired products. Translate every event in C’s group by `(u − v)/2`. Each outward flight now takes *u*, each return takes *v*, and each local wait keeps its duration. The remaining cross-group orders are exactly the science tickets, and their durations are positive. This selects a relative clock origin for an admissible reconstruction. Neither observer consults a third clock.

### What can be said about an individual payment?

Now allow *every* flight and every C interval its own duration. The signed orders still bound a particular payment if there is a later E mark that its receipt must precede. Each row below gives the sharp upper limit in E periods. The lower limit is zero throughout. Finite endpoints are excluded.

| Payment being timed | Upper limit |
|---|---:|
| Any C reply, or the E payment that first enables that reply | 2 |
| First request to a vacant C, before the later coupon | 8 |
| Later coupon to an occupied C, when the next shot also finds C occupied | 11 |
| Same coupon, when the next shot finds C vacant | 17 |
| Final such coupon on a run that ends with C occupied | Unbounded |

For the last case C still records the receipt on its own clock. There is no subsequent chain of payments back to an E mark that bounds its date on E’s clock. A simulator stop after both counters reach 313 would add a common time only if investigators imposed such a convention.

**Sharpness check.** Let *L* be the last E mark forced before issue and *U* the first E mark forced after receipt. Issue can lie just above *L* and receipt just below *U*. Those assignments respect their comparisons with every anchored E mark and with each other. An assignment of dates to selected events extends to the whole finite order whenever it respects all induced strict comparisons. The remaining events can be inserted in order within the intervening gaps. If *U* is absent one can place the receipt arbitrarily late. The common small positive flight in the first construction proves the zero lower limit. Convex combinations of two compatible date assignments preserve every strict order and every E date, giving all intermediate durations. The separate single-payment limits need not be jointly attainable.

The [reader](read.py) checks both collar widths, the [two switch orders and idle-site control](../books.json.gz), the [handled idle-site control](../reparked.json.gz) and the [periodic and silent preparations](../../transfer/books.json.gz). It constructs complete finite date extensions near both asymmetric extremes, with opposite source-dependent choices, and within 1/2048 of every finite single-payment supremum. It also tests a million-period receipt and rejection at a limiting E mark. The silent preparations supply zero science tickets. Run `python -IBS read.py` in this directory.
