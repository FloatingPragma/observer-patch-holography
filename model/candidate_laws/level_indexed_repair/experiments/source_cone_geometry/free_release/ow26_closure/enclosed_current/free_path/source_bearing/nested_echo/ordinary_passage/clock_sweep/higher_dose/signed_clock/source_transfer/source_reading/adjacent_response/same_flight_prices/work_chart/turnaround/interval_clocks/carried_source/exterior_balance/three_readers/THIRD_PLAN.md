# A price and two different reports

**2a and 2b · Bounded Level 202, seed 1477, cut at25.** The
[0 and 25 table](TRANSFER_PLAN.md) got 19 of 30 new calls right
and recovered all 30 source prices. A smallest sufficient fixed
set of reports for those calls and the originals is 18, 25, 35.
Take the earlier price from 12 instead of the 25 report.

Test on **all new buyers at minimum contact distance three from
the set {7,52}**, one fresh admission each on each of the three
arms. Count a call when 31's first probe payment comes from 14
at credit 105. Call 31's readings from 18 and 35 $(u,v)$.

* If $(u,v)$ equals (56,39) or (59,41), predict 14 first at
  price two and 14 alone at price three.
* If $(u,v)$ equals (58,39) or (60,41), predict 46 first at
  price two and neither at price three.
* Otherwise predict neither, including on previously unseen
  values. Price is the earlier local measurement at 12.

Compare two further retrospective rules on each call of the
original 0 and 25 table. Each predicts neither when its flag
is set and otherwise keeps the original answer.

* One pooled bit from the buyer says its credit before purchase
  is below 38, the smaller of the two original readings.
* Mark the buyer. Pass the mark with the probe. Flag the
  first acquisition of the mark by any of 7, 18, 35, 52 via
  0, 9, 56, 79 respectively, before the call. A later visit
  through that door does not count. This is an extra detector.

Keep misses, calls too late, abstentions and new combinations.
Check the same pair on 14's second and 46's first receipts,
and the immediate transmission from 31 to 46. Compare the
original rule too. Check whether even the full reconstructed
report vector at 31's receipt leaves multiple outcomes.
