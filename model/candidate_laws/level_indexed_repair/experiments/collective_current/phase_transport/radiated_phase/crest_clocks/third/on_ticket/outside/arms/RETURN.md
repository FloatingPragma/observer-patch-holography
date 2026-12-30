# Which observer will keep counting?

**Two clocks between them cover all 200 short gaps in eight new windows.** Neither sees two uninterrupted returns on any of the other 84 intervals. Changing one starting door breaks the forecast sixteen times. These readings belong to level-indexed repair v0.1 on bounded Level 202 windows. The final law remains open.

[Plan](BEATS.md) · [Native runs](beat_runs.py) · [Forecast](beat_forecast.py) · [Receiver](beat_read.py)

## 2a · A clock made of ordinary payments

On the [passive lines](link/README.md) a prepared race predicts what a separate powered clock would read. Here the opening supplies ordinary striped traffic. No pilot, marked payment or later grant enters the run. The two signals that start and stop a count are matched ordinary payments. Both must reach the same reader along the same route through immediate replies. The observer determines this after comparing books.

Count one beat at an observer when one of its payments after an intake comes straight back through a neighbour's immediate response in the next intake. Another neighbour may witness the next beat. All enrolled sites start with a resident and at most three extras. Every new intake adds at most three after the previous extras have gone. Thus a receipt forces payment at the next opportunity. In the book a maximal run of receipts is a single intake. Match each payment by direction and ordinal.

A witnessed beat consumes two immediate passages. The same outward route at both ends adds the same number of passages. Subtract the route counts. If the opposite branches link the two announcements by four signed passages, an uninterrupted clock spanning them must count two beats. This counting identity says nothing about **whether the clock will run**, or which observer will read it. Those are the predictions tested here.

## 2b · Can the opposite branches predict the reader?

F (62737) writes the same ten entries `4501324501` every time. Its branches at 62742 and 62832 predict a name or predict that neither clock will read. The separate branch at 63112 supplies the two clocks. The [forecast](beat_forecast.py) fixes the choices before scoring that branch. The books were acquired together. The holdout is by reader.

| Starting doors | Intervals | No prediction | Correct name | Correct neither | Wrong name with other clock running | Predicted clock but neither ran |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Stripes | 284 | 35 | 200 | 49 | 0 | 0 |
| One hand turned | 96 | 1 | 70 | 9 | 9 | 7 |

On stripes, 63119 covered 88 intervals and 63206 covered 184. Both covered 72. Always predicting a live clock misses 49 of the 249 predictions and all 35 refusals. Requiring the same neighbour to witness every beat leaves **zero** complete readings on either preparation. On the changed openings both clocks ran on 44 intervals. The misses include mark 66 at radius 70 with the hand at 63119 turned. The two sides both count four signed passages but neither local clock qualifies.

On stripes all 200 short intervals have forward paths on both opposite branches. Only 13 of the 49 other connected intervals do. The rest need comparisons traversed backwards. A backwards comparison carries no signal to the past. The 63112 group independently links 207 of the 249 predictions by signed paths and agrees on every one. It links seven more when the opposite branches abstain. Its own intake count at 63112 gives three on each of the 49 longer intervals, masking the difference between eight, ten and twelve signed passages. On turned openings the 63112 group links 90 of 95 predictions, all matching. One eight-passage interval gives only two intake changes at 63112.

These cases share traffic and many prefixes. They supply no sampling error estimate. The count survives a change of witness when each return is prompt. A physical duration would also need a calibration of those different returns. The test supplies no such rate.

From this directory run `python -IBS beat_forecast.py` and `python -IBS beat_read.py`. With native dependencies run `python -IB beat_runs.py` to reproduce the [archive](beats.json.xz) in both enumeration orders. SHA-256 `a02cfe47727a259dde1f817001206e0acabecf8bb4d4262ddf58487f5139302a`.
