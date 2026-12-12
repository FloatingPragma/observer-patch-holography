# Choose the outside address before opening the charges

**Any fixed address gives the same sign at five contact rings.** The [nine-cut comparison](../README.md) gives a higher floor for N on both layouts. With five rings of surrounding charge readings the floor for N is lower for every one of the eight fixed choices. Thus changing the aperture alone can reverse this assigned order. The reversal *from offering more addresses at the same aperture* requires a choice depending on the charge record.

[Calculation](check.py) · [Receipt](fixed.json) · [Independent checks](test_fixed.py)

## What the bounds compare

Keep the [parent preparation and survey](../README.md) and compute its five-ring price A for each of the 81 records and each allowed address. The neutral price is independent of address. Compare it with the lowest mean P price at one fixed address, then with the mean of the lowest P price for each record. Any independent random choice averages the fixed prices and cannot beat their minimum.

| Addresses | Fixed I | Per record I | Fixed II | Per record II |
|---|---:|---:|---:|---:|
| Original three | −0.042513 | −0.007289 | −0.043351 | −0.001936 |
| Add one shared vacancy | −0.027521 | +0.008408 | −0.043351 | +0.008683 |
| All eight neighbours | −0.027521 | +0.034782 | −0.043351 | +0.047464 |

Entries are differences of computed lower bounds, N minus P, rounded to six decimals. Neither the difference nor its sign bounds the difference of actual whole prices. The first three addresses are original, opposite and near. The fourth is 47957859, owner 1553016906, a supplied vacancy touching 47957860 on both layouts. Each of the four preserves the ten-site tree. The eight-site control also includes a return touching two sites on II.

Even one shared decision rule across both layouts gives the change. Match the three weak positions and exceptional triple. For each tuple choose the first address minimizing the sum of the two P bounds. The three addresses win 44, 37 and 0 of the 81 tuples. With four they win 16, 34, 0 and 31. The weighted gaps change from −0.007376 and −0.002341 to +0.006882 and +0.006520. These are exploratory calculations using all outcomes. Conditioning a real booking on a disclosed tuple could destroy the exchange signal.

## What the clock reads instead

Reuse the [one-record transfer clock](../../../transfer_clock/README.md) on separate commissioned copies. Move the neutral upper to the fourth vacancy by a returned transposition. The replay checks all nine labels and zero net electric change. It calibrates each used link, then compares the weak transfer before and after one local field record. The signed N minus P opening work is six times the measured phase for each final word. The fourth address yields **−5/9 on I and −35/54 on II** with visibility at least 0.533360. The tests independently recover all four banks from the measured charge products and tree distances.

Even taking the least P opening work separately on every record among the four leaves N minus P **−22/81 and −37/162**. The shared four-address rule above gives −26/81 and −68/243. These are averages of calibrated conditional readings on matched copies. No adaptive controller was run. The opening includes the companion and circulating field. No physical rest order or clock readings from the archived births are inferred.

## Replay

Use the [parent environment](../README.md#replay), release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Intervals are in 10⁻⁸ units. The receipt lists phases multiplied by 108 in lexicographic tuple order and zero-based return indices.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.common_reference.floor.fixed
python3 -B -m "$m.check"
python3 -B -m unittest "$m.test_fixed"
~~~
