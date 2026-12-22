# Which signals can set the speed limit?

**1 · Five existing settlements.** Use the five ordinary neutral
Shuttle L3 [deliveries](../journeys/README.md) separately at the
seal of 0, independently at 1279. Same origin interval
$\pi/(6\log3)$ per active write. This is a retrospective
follow-up to the [isolated last contact](../transit/ELECTRIC.md).
That contact cannot change other transfers on its write.
Test the opposite ordering. No change of law or simulation.

On each active label $t$ starting at 2, select all contacts
that are first for both homes and have odd total. Treat the
lower home's winning sign $s$ as a fresh fair choice. Propagate
the sets of source ancestors through the actual contact order,
taking unions. A target edge must have exactly one source
ancestor, counting the source itself. Without using any selected
sign, compute the lower-home gain difference $\delta$ for the
two options at its ancestor, with all other offer orders fixed.
Keep nonzero differences. Require the recorded gain to agree
with the selected column. Include all starts through consent.

**2a · Raw responses.** Use only measured outcomes on the
actual delivery. Test the source edge, all other retained
edges and separately targets whose nearest corner is at least
1, 2 or 3 corner hops from **every** source corner on that
write. The latter groups are nested. At each target use
the following observations.

* The actual signed lower-home gain $f$.
* The difference $D=Y_{t+1}-Y_t$ of measured opening means.
* The same difference after subtracting the actual gain.
* The current opening $Y_t$ alone.

For each group and response take $X_s$ as the sum of
$\delta$ times that response over the targets of each source.
Test joint invariance to the selected signs conditional on
earlier records, other offers and independent meter errors.
For responses requiring the next opening require invariance
among alternatives with another write. For each sign of
$\lambda=2^{-j}$, $j=0,\ldots,10$, use a product over
writes of $\exp(\lambda\sum sX_s-\lambda^2\sum X_s^2/2)$.
For responses requiring the next opening mix 1/16 cash
into each nonempty factor and use only that cash for a
terminal nonempty start. An empty group contributes one.
Mix the final products equally. Use log threshold $\log(100/0.01)$
for five surveys, five groups and four responses. Record
normalized sums $\sum s X_s/\sum\delta^2$ as descriptions.
Do not interpret overlapping comparisons as independent.

**2b · Test one common propagation rule.** Holding all later
gains fixed, the [field propagation bound](../beacon/Support.lean)
forbids a change to a different edge's next opening. Ask if
this bound can cover the observed response with transfers
free to depend on earlier contacts. Report separately the
change that remains after subtracting the transfer. Distinguish
fixed inputs, the full coupled system and the time convention
aligning different reporting homes. Treat no graph distance
as a physical range without an independent argument.
