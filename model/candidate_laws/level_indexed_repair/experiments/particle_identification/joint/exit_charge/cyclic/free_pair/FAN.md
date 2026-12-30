# Can separate receivers recover a whole setting without pilots?

**Yes, with five matched preparations.** Two disjoint panels each identify all 320 recurrent settings of a six-worker source. Every worker returns to its starting door. At a fixed grant pattern all stations have exactly the same payment counts by direction for all 320 settings. Each receiver uses just two entries in its own book. The best four fixed preparations in the tested menu separate 317 settings.

This is a prepared experiment on level-indexed repair v0.1. The final law remains open. The apparatus supplies the guides, the repeated copies and the cyclic mounting. It sends information about a source. Identifying a particle that keeps its properties under an independent intervention remains open.

[Driving the source in place](CUTS.md) changes two remote readings when one earlier payment moves. The two complete drives give identical final releases.

[Plan](FAN_PLAN.md) · [Layout](fan.py) · [Native service](fan_acquire.py) · [All records](fan.json.gz) · [Independent replay](fan_read.py) · [Sign comparison](SIGN.md) · [Colour test on the paper's code](COLOUR.md)

## 2a · What reaches each panel

Start with the complete Level 3 sphere. The six source workers in order are 1373, 1362, 1367, 1364, 1371 and 1374. Each setting specifies which way each worker is ready to pay, in predecessor, successor, exterior order. Use the [320 openings](../README.md) in which following last-used doors from any worker eventually leads outside.

The receivers compare their reports after the same release. A second receipt before the first issue gives one. An issue after the first receipt gives zero. Neither receiver gets the payer, the drive, a clock mark or a time from the service.

| Panel | First arm | Second arm | Third arm |
| --- | --- | --- | --- |
| One | 2152, 1744, 1120 | 492, 4 | 2184 |
| Two | 2466, 1714, 1154 | 408, 122 | 1848 |

For example, with one extra at each worker, 001002 gives **001010** to both panels. The opposite setting 002001 gives **010000**. Among all 320 openings, 39 give the first answer and 12 give the second. One release separates the two enrolled alternatives. It leaves many other possible sources.

## 1 · How the guide works

Each source worker starts with one resident. Let $q_i$ be one at every worker, except that one chosen worker may have $q_i=2$. Give worker $i$ the additional amount

$$3q_i-q_{i-1}-q_{i+1}.$$

The ordinary release gives six extras. Choosing one worker gives it four, its neighbours zero and the remaining three one each. The replay verifies $3q_i$ issues at every worker and restoration of all six doors. The first payment through each exterior contact enters the guide. A second payment takes a spare exit into a blank pocket. All masks are clear. Ordinary service settles without any further intervention.

Each arm takes the exits of two adjacent workers in order, beginning at 0, 2 or 4. In the first arm their two paths to the first receiving ring cost nine and five payments. On both other arms they cost eleven each. Inside the ring the first route takes two payments and the second three. Hence if the two first exterior issues have service indices $t,u$, the first separation at the detector is $|t-u+3|$ on arm one and $|t-u-1|$ on the others. The [pair rule](README.md) applies from there. Equal lengths of nine repeat the comparison on the second panel. Between detector pairs the two lengths are nine and seven, giving $x\mapsto |x-2|$. Each bit detects zero. These indices predict the records. The observers need no conversion of service order to elapsed time.

The guide contains 262 working registers outside the source and before the catches. Each issues once except that two workers in each of twelve receiving rings issue a second time. This costs 286 payments. The source pays 18 more. An extra turn costs three at the chosen worker and one at its exterior relay. The totals are 304 and 308.

## 2b · Testing the entire catalogue

At Level 3 run all seven grant patterns on every opening. A setting of the apparatus also allows a cyclic shift of the six opening digits before release, giving 42 choices on matched copies. The measured catalogue includes each shifted opening. The ordinary setting gives only 21 distinct reports. Even all six ordinary shifts together distinguish just 299 classes.

| Fixed choices | Best number distinguished |
| ---: | ---: |
| 1 | 24 |
| 2 | 202 |
| 3 | 300 |
| 4 | 317 |
| 5 | 320 |

The [reader](fan_read.py) enumerates lists through length four. Repeating a choice adds nothing. The smallest grant-pattern index used can have shift zero on its first appearance, since subtracting that shift throughout just permutes the recurrent rows. This bound applies to fixed lists and the binary reports. Adaptive choices and richer books may do better.

Use ordinary releases at shifts 0 and 1. Then shift by 2 and give worker 5 the extra turn. Finally give worker 4 the extra turn on shifts 3 and 5. This identifies the opening. The ordinary reading at shift 4 is held out from the decoder and predicted correctly throughout.

At Levels 4, 5 and 202, the first three choices run together at disjoint sources. The remaining two and the held comparison run together on a second sphere. On each level a separate experiment prepares all 320 triples from the five and eight and eight settings in the [earlier frame experiment](../turns/THREE.md). Within that menu one simultaneous ordinary release identifies the triple on each panel. Its 912 payments contain no pilots. It takes the source settings as inputs. The earlier drives that reached those settings used feedback.

| Level | Worker 1 at each source | Settled releases with both priorities |
| --- | --- | ---: |
| 3 | 1362 | 4,480 |
| 4 | 1136, 9046, 2986 | 1,920 |
| 5 | 23378, 28166, 40810 | 1,920 |
| 202 | 3786652, 3959212, 3604798 | 1,920 |

All 10,240 releases match the scalar replay. These are deterministic checks at the listed addresses. Priority reversal is an apparatus control. The panels share the source and guide, so agreement gives no independent error rate for a noisy experiment.

## Reproduction

Run `python -IBS fan_read.py` here. Run `python -IB fan_acquire.py` with NumPy and a C11 compiler for native acquisition. Archive SHA-256 is `32ea31585fcd01fbcdd5538e288ab5e14f433878b419ae92e6cd26eeda8d3fa8`. Each block stores one column per register in ascending address order. A constant column stores its common book once. Other columns store all 320 books in [trial order](fan.py). The scalar replay reconstructs every station, including the empty books.

Levels 3 through 5 are complete spheres. At Level 202 the physical neighbours and collector checks use one and two contact collars as in the [paired release](README.md). Every payment stays inside the mounted registers and the exterior has no surplus. Both widths agree on every byte and count as one preparation. The chart and registered addresses in the layout specify both panels on each sphere.
