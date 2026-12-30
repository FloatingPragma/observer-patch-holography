# Switch the source, keep the optical contact

The same two stations can compare their clocks and separate a slower reply from slower propagation. E (…788038) sent a tagged request to C (…788037). C's next ordinary payment went straight back to E. Silently placing one unit at C **after both observers had started their clocks** changed the time of that reply. C's own book recorded the changed turnaround. Two further echoes bound the relative clock periods to within 0.7% on each source preparation using only the order of the exchanged tickets. [Prospective protocol](PLAN.md)

### What the observers recorded

E and C each received two marks on their own independently funded clock before the source switch. Across the three late-switch copies their complete local prefixes were identical (E `0303`, C `0505`). Put one resting unit at C, give that same unit to an idle site …788046, or give neither site anything. The switch made no journal entry. On disposable copies C's next-payment price went from two grants to one only when the unit went to C. A fourth preparation gave C the unit before either clock started. All comparisons use the same two physical directions, a signed E→C request and an independently identified C→E reply.

| Second E→C funding ticket | C preparation | Mark preceding E's first issue and C's first receipt | Mark preceding C's reply and E's receipt | E's round-trip interval in local periods |
|---|---|---:|---:|---|
| E mark 9 | Occupied, early or late | 3 | 4 | (0, 2) |
| E mark 9 | Vacant or sham deposit | 3 | 10 | (6, 8) |
| E mark 12 | Occupied, early or late | 3 | 4 | (0, 2) |
| E mark 12 | Vacant or sham deposit | 3 | 13 | (9, 11) |

The two paid clock motors …788033 and …788060 each sent their observer one signed credit per complete three-door turn. The detector retired these payments before either station could spend them. After its third mark E paid for a turn and designated its ticket to C as the request. An independently scheduled second turn supplied another E→C ticket. An occupied C could pay E after the first request. A vacant C needed both units. The label identifies transmission of E's request and C's acknowledgement. The later funding ticket can supply the spendable unit that carries the reply.

On an initially vacant C the first funding unit stayed at C until the second arrived. The detector removed one unit only after C had received both tickets and issued its one reply. An equal-budget reset on every active arm advanced the remaining two doors. Independently priced probes recovered C's original stock threshold and next payee after each measurement; the tag remained in the books. B stayed silent and its bid cost two throughout. Late and early deposits gave identical complete science and clock books. Leaving C vacant and paying the same grant to the sham also gave identical books. Withholding both requests produced clock marks and no echo. In the earlier exterior flights which avoid C, switching only its present occupancy gave identical complete pulse and clock records. [Short acquisitions](books.json.gz) · [Exterior controls](../README.md)

**Where the time went.** The first outward ticket was issued in E's bin 3 and received in C's bin 3 in every trial. The returning ticket was issued and received in each station's bin 4, 10 or 13 as shown above. A common chart gives both clocks unit periods, the outward issue a quarter-period past its mark and the returning issue half a period past its mark. Taking exactly 1/8 period per transfer in both directions respects every signed local and bilateral order. The measured response is an occupancy-dependent wait at the source on a fixed route. A propagation delay beyond the target wait would require a comparison that rules out this account. [Bilateral and timing reader](read.py)

### Calibrating the two clocks

In the first longer test E sent the second funding ticket at mark 303. The two outward transfers lay in bins 3 and 303 at both endpoints; the occupied reply still lay in bin 4, and the vacant or sham reply in bin 304. If the two outward transits took the same time, the separation of their issues equals the separation of their receipts. Because each separation lies between 299 and 301 periods of its own clock, the C-to-E period ratio lies between 299/301 and 301/299. [Long one-way comparison](long.json.gz)

The stronger test purchased two complete measurements on a single mounting. E issued requests in bins 3 and 303, then the second coupons in bins 9 and 309. The two occupied replies fell in bins 4 and 304 on both clocks; the two vacant replies fell in bins 10 and 310. C recovered its source price and next door after each completed measurement. The original resting occupancies lasted from the first reset until the late request. Each request reached C after E had issued it, and each reply reached E after C had issued it. Those comparisons alone constrain how many of one observer's periods can fit in an interval on the other's clock.

| Preparation | Exact open interval for (P_C/P_E) from all clock-mark orders | Decimal |
|---|---|---|
| Occupied C | (152/153, 151/150) | (0.99346, 1.00667) |
| Vacant C or sham | (149/150, 154/153) | (0.99333, 1.00654) |

For example, the first occupied C reply followed C mark 4 and preceded E mark 5. The late funding ticket followed E mark 309 and preceded C mark 310. Therefore 304 E periods fit strictly inside 306 C periods. In the other direction, E mark 3 preceded C mark 4 and C mark 304 preceded E mark 305, putting 300 C periods inside 302 E periods. The reader checks all such inequalities, allowing arbitrary positive optical travel and waiting times. The intervals are exact for affine post-switch clock graduations and the signed event order, with each clock's origin free. They require no simultaneous reading or external clock. [Two-echo archive](paired.json.gz) · [Exact bounds and compatible dates](clock_bounds.py)

Equal periods remain possible. The two short-run accounts with the occupied period at 127/128 or 129/128 of E's are excluded; changes as small as 1/4096 in either direction still fit the paired books on that arm. Allowing the vacant period to vary as well bounds the occupied-to-vacant ratio between 76/77 and 151/149 relative to the same emitter standard. The route and recorded clock comparison transfer across both collar widths, 14 and 18. A gravitational interpretation would require an independently predicted dependence on the source and its distance beyond this detector's measured waiting rule.

There is also a direct comparison that allows both clocks to drift arbitrarily. Between C’s two reply issues it counts exactly 300 motor receipts. The same exchanged tickets restrict E to 299, 300 or 301 receipts during that interval. [Counts between the same recorded events](counts/README.md)

Run `python -IBS read.py` and `python -IBS clock_bounds.py` here for the independent checks. On the NumPy simulator environment, `python -IB acquire.py`, `python -IB acquire.py --long` and `python -IB acquire.py --paired` reproduce the three archives.
