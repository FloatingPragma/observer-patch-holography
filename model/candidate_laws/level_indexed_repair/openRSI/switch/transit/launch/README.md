# Does the same launch spacing fit both reply orders?

**2b · Level 2 and bounded Level 202.** W pays two neighbours. Both reply directly. Change the receiving priority and W sees the replies in reverse order. If the two return durations transfer and the receipt dates are strict, **W’s launch spacing must change**. Matching only the total work misses this comparison.

[Records][books] · [Source replay][source] · [Timing checks](read.py) · [Single-grant comparison](../ECHO.md)

## Keep the contacts fixed

Use the primed five-reader panels U,B,W,D with E at one end. Give one buyer 144 units in a batch. Repeat with 143. Index each local book from one after priming. Match issues to receipts by directed ordinal. No common clock origin is used.

On U,B,W,D,E = 5,0,3,10,23 fund W. W entries 7 and 8 pay D and B. Both neighbours record the matching receipt and reply at their entries 5 and 6. W entries 10 and 11 hear B then D under ordinary priority, D then B under reversed priority. Both doses give these entries.

For a direct return through X let $T_X$ be the sum of both flights and X's handling delay from hearing W to paying W back. Assume comparable dates. Write $g$ for the time between W's issues to D and B. Then the arrival date from D minus that from B is $T_D-T_B-g$. If the two $T$ values transfer, strict arrival order gives
$$
 g_{\rm ordinary}<T_D-T_B<g_{\rm reversed}.
$$
This also tests a proposed fixed gap between consecutive issues on these doors.

**Census.** Require isolated replies at each neighbour, with no immediately preceding receipt or immediately following issue. On the launcher's book keep pairs of issues with no intervening receipt and consecutive returning receipts. Match the same issue entries and door sequence across priorities. Check that the same neighbour entries answer and the same two return slots swap.

| Launcher | Adjacent issues | One intervening issue |
|---|---:|---:|
| U | 12 | 13 |
| B | 29 | 6 |
| W | 38 | 16 |
| D | 24 | 9 |

Each dose gives 147 swaps across all twelve placements. The doses are dependent checks.

## Which prices can transfer?

**Change the exterior too.** Keep the same U,B,W,D, move E to 14 at U and reverse priority from the first trial. With W funded, W entries 1 and 3 pay B then D. Entries 4 and 5 hear D then B. Each neighbour answers at entries 1 and 2. Now $T_B>T_D$ for strict dates. This contradicts the original $T_D>T_B$ even with free launch spacings. W has 15 isolated nested replies in the original and three in the changed preparation per dose. Neither change alone is identified as the cause.

**Strict controls.** Assign one positive handling price to each worker for every receipt immediately followed by an issue. Leave all other local intervals free above a floor. Keep flights symmetric. The [reader](read.py) checks priming and all eight batch purchases on each of 24 rows, 103,728 entries altogether.

* At fixed priority a common flight 15 and floor 6 fit all layouts including both attachments, using the worker prices in `HANDLING`. Move each issue across 0–3 one unit earlier in both directions. Every receipt date survives. The flight becomes 16 and the immediate handling price decreases by one just on that outlet. This tests prices allowed to depend on the outlet. Any smaller positive shift also works.
* At fixed contacts on the named panel, prices common across priorities fit both orders if launch gaps are free. In U,B,W,D,E order, use handling $(10,2,2,6,10)$ and flight 5 at E = 23, or $(2,12,6,2,16)$ and flight 3 at E = 14. The remaining floor is 2.

**Ties.** With weak local order both opposite inclusions force $T_D=T_B$ and ties at both launches and both arrivals in each example. A unit flight and unit immediate handling fit every batch when like entries may tie. The ordinal comparisons still stand. All these dates are feasibility witnesses. None measures a physical duration.

## A prediction using only intake closes

A consecutive run of receipts is an [intake](../../INTAKES.md). Its last entry closes it. In these purchases the first service after a close issues up to three units. Associate up to the first three consecutive issues with that close. Assume an additive directed delay $d_{XY}$ between X's sending close and Y's receiving close for each such payment. The sum $R_{XY}=d_{XY}+d_{YX}$ includes handling. At one U,B,W,D placement keep these prices fixed on common contacts across buyers, priorities and E attachments.

On 5,0,3,10,23 the two paths in each line of the table reach one and the same intake close. Numbers are local entry indices. Each arrow is a matched payment from the first service.

| Buyer | First path | Second path |
|---|---|---|
| W | W11 → B7 → U3 → B10 → W19 | W11 → D7 → E3 → D10 → W19 |
| D | D26 → W15 → B5 → W18 | D26 → E15 → D30 → W18 |

The first line gives $R_{BW}+R_{UB}=R_{WD}+R_{DE}$. The second gives $R_{BW}=R_{DE}$. Thus $R_{UB}=R_{WD}$. Move E to 14, fund W and follow both paths from W34. The equality predicts that the two last payments below land in the same intake at B, since distinct closes are strictly ordered.

* W34 → B21 → U9 → B24
* W34 → D19 → W38 → B24

Both doses and priorities give B24. This is a retrospective transfer check. The comparison leaves $R_{BW}$ free relative to $R_{UB}$. Across the five-reader panels, in role coordinates, directed prices 20,000 throughout fit. Adding or subtracting one on B–W and the E bond together also fits, with strict individual dates. The reader propagates the signed change along the observed close comparisons and verifies all orders. These controls keep the roles fixed when moving E.

**Can every individual flight be fixed as well?** At 7,0,33,96,4 with reversed priority, B's first service after B7 when B buys pays U at B8 and W at B10. Both arrivals close intakes, U5 and W5. When W buys, B30 instead leads to W at B31 and U at B32, closing W52 and U13. The two offsets from the sending close to the issues would be $d_{BX}-f_{BX}$ for fixed flight $f_{BX}$. The orders require opposite strict inequalities between the same offsets. Four placement and priority choices have such reversals per dose. This excludes the joint assignment on that domain. It leaves delay transfer at intake resolution possible.

Run `python3 -IBS read.py`. The checks use integer inequalities on the recorded order, with separate origins per trial. No dates from the service scheduler enter the test.

[books]: ../../../../experiments/tidal_shape/reply_area/extension/books.json.gz
[source]: ../../../../experiments/tidal_shape/reply_area/extension/README.md
