# A bit already delivered to 27 saves two entries

**2a and 2b · Bounded Level 202, seed 1477, q97.** Let 27 check whether the latest mark from 12 advanced since its preceding receipt. With this one extra bit the five readers can price their receipt intervals using **nine** recent signed entries each. [Eleven were necessary](HISTORY.md) using signed contacts alone. Eight still fail even with this bit. The thresholds concern two specified kinds of local record.

## What the bit distinguishes

Keep the same eight releases after 18’s receipt 57, contacts, marks and priorities. For the two intervals at 27 the [registered counts from 12](listener.json.gz) read

| Release | 27’s receipts | Latest mark from 12 |
|---|---|---|
| Original B | 205, 206 | 254, 255 |
| Moved A | 207, 208, 209 | 258, 258, 258 |

At 27, ask the extra question only when the last nine entries are +12, −46, +46, −12, +12, −44, +44, −46, +46. A plus means hearing and a minus means paying. At the end of the first interval the answer is yes. At the end of the second it is no. The other readers never need this bit. Comparing the two carried marks requires retaining the previous mark. This saves two entries of signed history, with no claim about total storage.

The [integer table](advance.json) splits just this one context. Across the eight preparations its 575 prices admit all 78,080 ordered events and all 356 comparisons in the [two-sender test](PRICES.md). It uses the same contacts as the earlier table. The [replay](advance.py) verifies both the delivered marks and the strict ordering. The table was fitted jointly. Its numerical prices are examples.

## Why eight still fail

Use just moved A with ordinary priority. Observer 25’s receipts 173 to 182 strictly enclose 5’s receipts 243 to 252. Their next three receipts reverse the containment. The actual delivery chains give

$$
25[173] \prec 5[243] \prec 5[252] \prec 25[182]
\prec 25[185] \prec 5[255].
$$

At each observer subtract three times the duration of the last three intervals from the duration of the first nine. At 25 this difference exceeds the difference at 5. Count the nine-entry histories ending at the respective receipts.

* At 25 every term cancels. Each history occurs three times as often in the first stretch as in the second.
* At 5 only the interval ending at receipt 244 minus the one ending at 253 remains. Their last eight entries are identical. The ninth from last is **paying 0** at 244 and **hearing 0** at 253.

Thus every such nine-entry clock assigns a **longer** interval to 253 than to 244. Eight entries give equality, contradicting the chains. The exclusion uses no launch or flight repeatability. The extra information at 27 cannot affect this comparison at 5 and 25.

## What to measure next

Compare the two intervals at 5 using a second repeatable local process. This is a prediction about one observer within one release. A resolved equality or reversal would rule out these nine-entry clocks in comparable units. An unchanged carried mark at 27 says that 27 learned no later count. Observer 12 may have advanced meanwhile. The marks supply neither elapsed time nor evidence of a gravitational shift.

Run **python3 -IBS advance.py**. The [same proof reader](history.py) orders the table by observer, signed contact history and the extra bit, with the five local offsets per trial recorded separately.
