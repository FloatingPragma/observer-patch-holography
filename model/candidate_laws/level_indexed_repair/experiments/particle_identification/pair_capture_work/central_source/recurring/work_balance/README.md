# Two corrective flights explain every difference in paid traffic · OW-31

At observer 148 the first free probe produced **three receipts in the bypass setting and six after the source was turned**. After 512 successive launches, 148 had received **920 in both settings**. The first excess of three arrivals per probe must already fail by the eighth launch. At each tested dose, one additional flight on each of two independent copies accounted exactly for the cumulative difference at every door of every working home. Following the corrections, a new probe from 148 took the same complete route on both copies. [Native archive](books.json.gz) · [Independent reader](read.py) · [Replay](replay.json)

### Preparation and clocks (1, 2a, 2b)

Continue the [late source switch](../README.md) on the complete Level 2 sphere, opening 1478. Observer 83 began vacant and caught the second preparatory probe from 153. All 638 working homes, including 389 and 83, consequently had one resident at the science cut. Observer 389 paid 390 in the turned arm. In the bypass arm, 390 received one direct grant. The resulting 25-contact path to a collector was the same and passed nowhere through 389. The next doors on the two arms agreed except at 389, where the turned arm had advanced past its door to 390. This preparation is witnessed by the earlier bilateral tickets and the first-door survey.

Give 153 one grant. Allow the ordinary repair to clear in full before admitting another. At each dose copy both banks. On the bypass copy admit one corrective grant at 389. On the turned copy admit one at 390. Let both fly freely. Finally launch a new grant at 148 on both corrected copies. The main series continues uncorrected on the original banks. An observer reads cumulative incoming and outgoing words since the common science cut. The counts do not measure elapsed time.

| Total launches | All science payments, bypass / turned | 148’s science receipts, bypass / turned | Corrective flight lengths, bypass / turned | 148’s corrective receipts, bypass / turned | Collector deposits relocated between individual doors |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 277 / 656 | 3 / 6 | 388 / 8 | 3 / 0 | 1 |
| 8 | 6,248 / 6,246 | 19 / 19 | 15 / 16 | 0 / 0 | 0 |
| 32 | 24,789 / 24,785 | 63 / 63 | 7 / 10 | 0 / 0 | 0 |
| 128 | 92,807 / 92,826 | 229 / 230 | 28 / 8 | 1 / 0 | 1 |
| 512 | 372,919 / 372,917 | 920 / 920 | 41 / 42 | 0 / 0 | 0 |

### What the local tickets establish

For any chosen paid event bin, let `S` be its cumulative science count and `C` its count on the subsequent corrective flight. Let `e` be the count for the single setup payment 389→390 in that bin, including the corresponding receipt when checking incoming words. The measured relation is

```
S_turned − S_bypass = C_bypass − C_turned − e.
```

For instance, after the first science flight the excess of 379 payments is 388 − 8 − 1. The extra three receipts at 148 are 3 − 0, since the setup payment did not visit 148. At 512 releases the difference for the whole sphere is 41 − 42 − 1 = −2. The reader checks the equation separately for all 3,828 local issue or receipt bins at every cut. It pairs each working issue with its actual receiving door and counts each terminal collection at the corresponding payer door. For the five cuts, the subsequent held probes from 148 traversed 500, 1,611, 411, 790 and 129 contacts respectively, with identical itineraries within each comparison.

There is a finite reason to try these particular corrections. If applied *before* any science grants, the bypass correction can first pay 389→390, after which it has the same holdings and ready doors as the turned opening with one grant added at 390. On this fixed cyclic routing, complete clearance commutes with additional grants. Each correction can therefore be moved to the end of the science series without changing the total per-door issue counts of its arm. The experiment measures both late corrections and tests this equality directly.

A separate [excursion bound on the surveyed chart](LIMIT.md) limits either corrective flight to 21 receipts at 148. Their difference therefore has magnitude at most 21, for any number of launches. If the first excess of three receipts persisted for eight launches, the cumulative difference would be 24. The observed difference at eight is zero. The one changed source door can generate many repeated payments at distant homes. Each science grant reaches an absorber and every working home retains its original stock after clearance here. The excess in traffic identifies a routing response. It supplies neither a bound excitation nor a spectroscopic level. The equalities use the fixed working graph, complete clearances, all-resident science opening, and ordinary cyclic doors.

Run `python3 -IBS read.py` to reconstruct the opening, trace each admitted science grant from the independently surveyed doors, compare all local histograms, and read the corrective and held flights. Run `python3 -B acquire.py` with the reference dependencies to repeat the native experiment. The archive stores the six local word counts per home between consecutive cuts, the dated science admissions, and the complete native books for every corrective and held flight. [Acquisition](acquire.py)
