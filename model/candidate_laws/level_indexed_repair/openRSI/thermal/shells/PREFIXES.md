# Can all eight observers reuse their dates?

**2a and 2b · OW-26 and OW-27 calibration · opening 1486.** Yes, on all
16 [DRIFT](DRIFT.md) histories. Give each observer the same date whenever
its own signed entries so far agree. Observer 19 needs one additional
distinction per receipt in this construction. Did the carried mark from
40 change since the previous receipt? The first bit is zero. Lookup uses
no grant, placement, intake priority, later entry or other observer's book.
We require the same origins and units for these comparisons across runs.

Use 48 units between successive receipts from 23 at both 10 and 40. Date
the kth such receipt at 10 by 48k and at 40 by 48k − 24. At 40 date the
next issue one unit later. At 10 place all other entries strictly between
48k and 48k + 24, counting k receipts from 23 so far.

## Construct the table

Merge equal local prefixes across the panel. Add each local ordering and
each matched issue before its receipt. Add the bounds above as dated
endpoints. The [replay](prefixes.py) finds an acyclic order on 19,769
prefixes and 230 endpoints. Visit predecessors first. At an undated entry
use the largest whole part of its predecessors' dates, or zero without
predecessors. Add the depth of that entry divided by 20,000. Depth counts
vertices on the longest path ending there, so the fraction is below one.
Check every strict comparison in integers, including those at fixed dates.

## Two ways to break it

Give 21 and 10 respectively (40, 120) or (160, 480). Both priorities show
the following paths. Brackets at 19 and 40 count receipts.

* Without the bit, identical signed prefixes would transfer both dates.
  The small grant gives 40[19] → 19[16]. The large grant gives
  19[16] → 40[19]. The marks at 19 first distinguish them at receipt 15.
* Even the full marks agree through 19[14]. In the small run, entry 118
  at 10 precedes that receipt. In the large run, entry 110 at 10 follows
  it. These entries come nine and four postings respectively after 10's
  fifteenth receipt from 23. Thus any common increasing subdivision by
  posting number alone fails here. The [two-observer rule](pulses.py)
  works with fewer transfer requirements.

The table uses the whole panel to choose dates. This proves compatibility
with local lookup on those histories. It gives no independent elapsed
time, signal delay or gravitational shift. Free changes of origin or unit
between runs would relax the two controls.

Run `python3 -IBS prefixes.py` on the [archived records](drift.json.gz).
