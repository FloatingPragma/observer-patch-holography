# One observer can make the comparison

**2a and 2b · At the second local receipt**, observer 1028 on Level 4 or 32674306 on either Level 202 window can give the [trine result](../README.md) from two bytes in their own book. The observer needs neither the setting nor a report from the laboratory. All 768 results match the earlier two-reader comparison. For the positive L preparation, exchanging the source instructions leaves each matched Z book unchanged and takes positive L readings from **8/8 to 2/8** on each mount.

For example, on Level 202, ticket `000` gives observer 32674306 the hexadecimal receipts `1b 2c` on L and `1b 3c` after the exchange. Drop the three low door bits to get masks (3, 5) and (3, 7). Read 7 as minus, 3 or 5 as plus. The product changes from plus to minus. In both runs the observer's next payment is `3a`. Its merged labels lose the distinction.

The [two-population check](RATE.md) uses these same two receipts to test whether the entropy slope can set the switch rate with a common clock.

## How the answers arrive

These are new runs. The original Level 4 source positions work. On the earlier Level 202 mounts the second group's y outlet has only private neighbours or drains. For this relay design both windows therefore place the second group around 33360920 and 33360909. The first group and the [source program](../device.py) stay fixed. We repeat every preparation and all four alternatives on separate copies.

Before preparation we install two branches joining at the observer. Every relay, including each x and y outlet, starts blank with one unit and its hand aimed downstream. Exactly one outlet per group receives a payment. By induction its mask reaches the observer unchanged. Every relay on the active path receives once, pays once and retains one unit. The two paths share no station before the observer. The observer starts empty, records both incoming masks and then pays their union to a vacant neighbour. The source never gets a return. Service runs freely after the two grants at each chosen sender. The fixed wiring and the private preparation are supplied.

Across all 256 runs per mount, even given the setting, each possible first receipt is followed by 16 positive and 16 negative products. The best lookup using just the setting and final payment gets 160/256 right. Both incoming entries together give 256/256. These are counts on the specified census. The experiment establishes local access to the comparison, with the same [representation assumptions](../PROOF.md) for its phase interpretation. It supplies no common elapsed time.

## Replay

From here, run `python3 -IBS read.py` to audit [the records](shared.json.gz). [The reader](read.py) uses `observe(word: bytes)` on the observer's two incoming bytes. The separate audit rebuilds every private and exterior payment from the local door charts, checks arrival order and compares the products with [the earlier books](../orders.json.gz). Service order only checks the replay.

With the [native dependencies](../README.md), run `python3 -IB acquire.py` to reproduce the archive byte for byte after decompression. [Acquisition](acquire.py) exposes `layout`, `prepare` and `release` for further measurements.
