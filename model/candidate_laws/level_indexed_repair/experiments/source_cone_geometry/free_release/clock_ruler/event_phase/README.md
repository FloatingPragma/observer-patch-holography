# Can a signed journal tell an observer the phase between ticks?

**Two returns exclude any positive, fixed duration per kind of journal entry.** On the quiet vacant and directly funded preparations, observer X answered H before either source took part. At the first reply on the six- and eight-grant launches, X had exactly the same local record through its outgoing payment. H's record through hearing that reply differed by one intervening issue. Each pair of hexadecimal digits below is a complete signed journal byte.

| Observer and endpoint | Six grants | Eight grants, held |
|---|---|---|
| X, sending its reply | `03 00 03 01` | `03 00 03 01` |
| H, hearing the reply | `00 01 02 00 01 04 05` | `00 01 02 00 01` **`02`** `04 05` |

Suppose each observer dates an entry by accumulating costs for its recorded bytes. Let the costs depend on the observer, the door, the payload and whether a payment was sent or received. If those costs and origins stay fixed across these two launches, the difference between the return travel times is exactly H's cost for `02`. Equal return times would force that cost to zero. The calculation holds when stamping immediately before or immediately after each endpoint: the last bytes at corresponding endpoints agree. No assumption about the time that X waits before replying enters the subtraction. On the donor-formed preparation, the second T→H reply on six-then-six versus six-then-three caller grants independently forces zero cost for H's marked issue `3a` under the same equal-return premise. [Design and held X experiments](../second_baseline/PLAN.md) · [H–T pulse programmes](../PLAN.md)

Giving issues zero weight makes a receipt counter stay still between receipts. Consecutive issues then receive identical dates. The provisional chart dates receipts and requires strictly advancing dates for the intervening entries; it leaves room to place the issues inside each interval. A modular-flow phase for these events still requires an independent local calibration.

**What if the phase can depend on the whole recorded history?** We identified every occurrence of an identical local journal prefix at H, T or X across the three preparations and the two ranging instruments. Each identified prefix had to get one common date. We retained every bilateral payment and local precedence relation, fixed H's successive receipt dates to their numbers, and imposed the two provisional reciprocal transit times. T and X could take different amounts of time between successive receipts. One strictly increasing assignment exists on all **20 programmes and 35 source-silent volleys per collar**, including their formation records. For example, H's common first issue can be dated 0 and T's common first receipt 1/8. In the table the extra H issue fits before H's first receipt on the longer book; its last two receipts can still be dated 1 and 2 on either launch.

A further requirement would change the answer. Suppose T's receipts are evenly spaced within each preparation. On the donor-formed opening H's first receipt precedes T's second, and T's period in H units is less than one. Subtracting one T period places T's first receipt *after* H's extrapolated clock zero. On both controls T's second receipt precedes H's first, and T's period exceeds one. T's first receipt must then fall *before* that same H zero. T has the identical first byte `03` and no formation entry on all three openings. Assigning it a single H-relative date from that prefix requires relaxing the constant-period premise or supplying preparation-specific calibration information. H zero here denotes a choice on H's clock. [Signed order and sharp period bounds](../README.md)

### What happens when T or X pays for the pulse?

On the original H-funded trials, a passive phase table can distinguish an inserted issue by its preceding history. The table assigns one H-relative date to each complete named prefix. We froze all 102 H, T and X prefix dates of one such table. They extend to all four eligible reversed six-grant volleys without moving a single old date. Of the 31 distinct named prefixes on those reversed trials, only two had occurred in the original training. All 16 designated emission and reception occurrences needed new entries. Their successful completion tests consistency; the original lookup alone supplied no phase for those endpoints.

The held reversed eight-grant trials contained 49 distinct named prefixes, **33 already seen**. Sixteen of the 24 designated endpoint occurrences repeated an earlier prefix. One repeated *bystander* prefix gives the sharp test on both controls.

| Same quiet source, different payer | T's first local entry | Where H dates that entry |
|---|---|---|
| H pays for the original T echo | T receives `03` from H, then replies to H | Before H's first receipt, hence before 1 |
| X pays eight grants for an echo from H | H has already received `05 05`; it issues `00` to T. T receives `03` from H | After H's second receipt, hence after 2 |

T has no earlier formation entry on either control. Even refitting *every* table entry cannot date that one T prefix both before 1 and after 2 on the fixed H gauge. This exclusion requires only causal order and the transferred H receipt calibration. It holds even with variable T periods and without assuming a duration for light. H's registered gauge and the same-prefix requirement *do* admit a table for the original and reversed donor-formed trials together. If H itself can assign different intervals between its receipts using its full history, a table can fit all 45 source-silent volleys across the three preparations. That last control releases the H time standard and does not recover its physical units. [Registered reversal](../reverse/PLAN.md)

The [exact reader](read.py) constructs dates with a positive gap of at least 1/100,000 chart units on every recorded local and transfer order in each permitted fit. Rational constructions on either side of the stipulated H–X transit interpolate to its exact value. The reader tests both collars and uses the already recorded preparations. Run `python3 -ISB read.py` to reproduce it.
