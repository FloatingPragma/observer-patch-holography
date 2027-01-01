# A second way to tell who paid

**2a and 2b · bounded Level 202, q97.** At tick 262 observer 7
reads 148 from 54. A payment from 75 or one from 81 could have
caused it. Can 7 tell which? The answer depends on the later
supply and on which observer’s reports it retains.

## Same registration

Keep the [earlier experiment](../README.md) unchanged. On the
single-contribution settings the records at 7 agree through
tick 264 within each source, launch and budget. On tick 265
another payment from 16 reaches 7.

| Extra payer on 54’s tick 148 | Report at 7 on tick 262 | On tick 265 | Settings |
|---|---:|---:|---:|
| 81 | 148 | 148 | 60 |
| 75 | 148 | 151 | 48 |

Observer 81 can reach 54 again in the next intake if it did
not pay 54 the first time. That extra receipt lets 54 pay
its third door to 33. The new report goes via 33 and 16.
Otherwise 7 retains 148. The report differs by a full turn
of the supplied three-sector hand. The [prediction](PAYER.md)
came from propagating the marks on 36 earlier histories at
k = 48. The other 72 settings at k = 25 and 26 test it.

## A hidden grant

Use the [control](CONTROL.md) at s = 0. Choose m = 2 and z = 0
for 75, or m = 0 and z = 1 for 81. After 54 records its 148th
receipt, pay 81 one more unit now or hold it back. Keep all
balances through 7’s tick 266.

When 81 paid first, one extra unit lets it reach 54 again
after paying 112 and 108. Now 54 hears 81 at 151. The **entire
journal at 7 through 266** matches the 75-first case with no
later grant on all twelve panels. Observer 54 can still tell
the first payer directly. At 7 a later 151 alone no longer
identifies the earlier cause.

## Choose the peer before the trial

On separate [registered copies](OTHER.md), change which clock
mark 7 reads. The table gives the marks on the same receipt at
265. Each of the four choices occurs in every panel.

| First payer | Extra unit at 81 | Register 54 | Register 104 | Register 176 |
|---|---|---:|---:|---:|
| 75 | Held | 151 | 88 | 42 |
| 75 | Paid | 151 | 88 | 42 |
| 81 | Held | 148 | 85 | 40 |
| 81 | Paid | 151 | 85 | 40 |

Both replacements distinguish the first payer on all 48
settings without being told the later decision. Only 176
still separates them using just the sector. For the larger
reading the [matching calculation](witness.py) traces the route

    176 → 137 → 104 → 75 → 54 → 33 → 16 → 7.

Here is why a different registration can help. A payment carries
the largest peer credit that has reached the sender. For a
given receipt at 7, include its local prefix, the issues that
paid those receipts and the corresponding earlier prefixes.
Iterate to closure. The most recent receipt of each possible
peer in this set determines its delivered mark, with earlier
opening marks retained where necessary.

Compare the two imitating histories. From 255 through 261 all
these counts agree. At 262 through 264 only 81 differs. It
shares 7’s lane and cannot be its other reader on this instrument.
At 265 and 266 the differences, 75-first less 81-first with a
later grant, are +1 at 75, +3 at 104, +4 at 137, +2 at 176 and
+1 at 223. Of these only 104 and 176 are on the opposite lane.
The sets of contributing stations agree. Both native checks
preserve the ordinary operations through tick 266. Each observer
still reads only one peer. The distinction gives no independent
phase advance between adjacent receipts.

## Replay

Use `python3 -IBS payer.py` for the [first comparison](seven.json.gz)
and `python3 -IBS witness.py` for [the matched histories](paths.json.gz)
and [the two alternatives](other.json.gz). The latter uses the
OpenRSI contact reader. Run [seven.py](seven.py) and
[control.py](control.py) with `python3 -IB` in the native environment.
The same physical homes are enrolled by a permutation of complete
home labels in the laboratory. The service rule is unchanged.
