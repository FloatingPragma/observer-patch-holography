# Can late reports discover their own contacts and relative origins?

[Earlier tests with identified reports](LINK.md) · [Hinge Pairs](README.md) · [Control](../hinge_corners/README.md)

**2a and 2b · OPH-09 to OPH-11.** On each contact try to predict the other end's later reports without seeing settlement or the launch, knowing who the other end is, or assuming that the two histories start together. Keep the final law open. The question concerns the order and matching of deliveries. Independent proper time would require further comparisons.

On levels 0, 1 and 2 use openings 14130278, 14130279 and 14130280 and roots 0, 12 and 7. Use reverse tree priority at Level 1. Repeat with Hinge Corners. Withhold the first eight deliveries plus a separate shift of zero to two at each home. Give each reader 22 successive groups of three lane totals, in the same integer units and without gaps. Shuffle homes and the three lanes separately at each home. Supply no contacts, geometry, launch counts, gain, signs, opening, alignment or rates. Use the same shuffling and offsets on each control.

Call the local input on a lane $x_t$ and the sum of all three $u_t$. For each lane on every other home and every relative lag $l$ from $-3$ to $5$, put $z_t$ equal to the candidate report at its own position $t+l$. Test

$$
z_{t+2}=-a x_{t+2}+2ah u_{t+2}+(1-6h)a^2 z_t+(1-6h)a^3 x_t+2a^3h u_t.
$$

Here $a$ is an unknown signed gain and $h$ an unknown positive response. Fit the five coefficients freely, then require their algebraic relations. Use $t=3,\ldots,14$ in zero-based positions. Reject an inconsistent system by exact arithmetic. Rank loss leaves an alternative unresolved unless another test excludes it. Require a unique mate, sign and lag in each direction and agreement on the gain and the response at each home. Check that the inferred lags on a side sum to two and that subtracting one yields consistent differences of local origins on the whole graph. Check the reconstructed graph, rates and relative starts against the withheld preparation only after inference.

Use only the fitted relationships and the last common interval to roll forward without further inputs from any home. Check eight successive totals per lane beyond every training window. Try forcing the origins to agree and try the constant response $1/5$ at fixed inferred gain. Keep misses, ties and any correction to this plan visible.

## Failed reading of the coefficients

Both first Level 0 attempts found zero matches on all 60 lanes. The first true match on Hinge Pairs (controller lane 52, reported lane 0) survives the filter. Its exact residual is zero. In column order the recovered coefficients are $-315,-126,6251175,-12502350,-19845$. The implementation compared the coefficient of $x_t$ with the expected coefficient of $z_t$. Check each column against the equation in the order actually fitted. Keep the same inputs as replays and add a fresh Level 3 opening 14130281, root 5 with reverse priority, under the same plan on both laws.
