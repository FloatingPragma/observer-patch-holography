# When could a tidal reading first differ?

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** On the 312 and 728 purchases, any deterministic reader using only the signed payment past through receipt 93 gives the same local result at each endpoint. If the [square-root clock comparison](SWEEP.md#four-local-readings-distinguish-two-clocks-on-opening-1486) holds, the largest relative error among its four positive tidal ratios is **at least 2/13**, about 15%. The records also show when the observers can first tell the purchases apart.

Use [the first lap](FRONTS.md), command zero, route and shift zero, thresholds 113 and 118. Give X units to 3 and $1040-X$ to 10 together after clearance. Compare each priority separately. Number receipts at 19 and 40 and signed entries elsewhere from one after clearance. A mark names the latest opposite receipt since clearance, or zero if none.

## What reaches the endpoints?

The [common past test](../PAST_93.md) removes each unmatched receipt and the remainder of its book until the common prefixes contain all their predecessors. The first differing past can be identified by comparing the books afterwards. The first local difference includes only the endpoint's own entries and carried marks. Its signed entries alone agree up to the end of the shorter book.

| X compared | First differing past at each end | First differing local mark at 19 | At 40 | First differing entry at 3 |
|---|---:|---:|---:|---:|
| 312 and 728 | 94 | 96 | 96 | 899 |
| 312 and 520 | 94 | 96 | 97 | 899 |
| 520 and 728 | 95 | 98 | 96 | 909 |
| 416 and 624 | 125 | 127 | 126 | 1,201 |

On this five-purchase menu, a receipt at 3's entry 899 identifies 312. Otherwise an issue at entry 909 identifies 728. Follow the first strictly later issues via 8 to 19 and via 10 and 23 to 40. The first distinction can reach both at 94 and the second, when needed, at 95. This is an opportunity to send a bit. The payments carry no such report. For 416 versus 624, entry 1,201 at 3 can reach 19 at 125 but reaches 40 only at 126 on 416. At 10 the first differing entry, 1,200 or 1,201 under reverse priority, can reach 40 at 125 on both.

**A check on the same settlement.** The two signs forecast the pair of actual marks at receipt 96 in the table below. Equivalently, $40[96]\prec19[96]$ selects 312 and $19[95]\prec40[96]$ selects 728. At 520 neither relation holds. This rule was found retrospectively.

| X | Marks read at 19 and 40 at 96 | Cut at 3 | Latest receipts of 19 and 40 there | Following arrivals at 19 and 40 |
|---|---|---:|---|---|
| 312 | 97, 92 | 960 | 98, 103 | 99, 106 |
| 416, 520 or 624 | 94, 92 | 950 | 98, 97 | 99, 99 |
| 728 | 94, 95 | 971 | 101, 97 | 102, 99 |

At 3 stop immediately before its first issue with both receipts 96 in its past. The last two columns reconstruct the [mark rule](../../../service.c) and follow the same paths as above. These are the earliest endpoint receipts with that cut in their past. Each receives the opposite component unchanged. For example on 312, 19 reads 103 at 99 and 40 reads 98 at 106. The signed books establish the paths and the archive supplies the endpoint marks. Copies can take other routes. This does not show that the marks read at 96 were copied back to 3.

## Why the error bound follows

Use the [stationary band test](SWEEP.md) with the same radius ratio in both exposures, allowing different masses and cosmological terms. Write $d=\Delta/(3h^2)>0$ for the local release and radial survey comparison. Let $n_X,m_X$ count all receipts at 19 and 40. Under the square-root clock rule with fixed station gains over matched intervals,

$$
 C=\frac{d_{19,X}d_{40,Y}}{d_{40,X}d_{19,Y}}
   =\frac{m_X n_Y}{n_X m_Y}.
$$

At identical local pasts, with the same reader and initial preparation at each station, the four reported values give $\widehat C=1$. If each is within relative error $e<1$ of its target, then $C\le[(1+e)/(1-e)]^2$.

* At 312 versus 728, counts reverse from (132,180) to (180,132). Thus $C=225/121$ requires $e\ge2/13$ through receipt 93.
* At 416 versus 624, counts reverse from (144,168) to (168,144). Thus $C=49/36$ requires $e\ge1/13$ through receipt 124.

The same bounds apply through receipt 95 and 125 respectively for readers restricted to local entries and marks. An independently recorded length survey, release, grant or clock phase could distinguish the preparations earlier. The actual tidal measurements remain open. Run the [replay](first_tide.py) with `python3 -IBS first_tide.py`.
