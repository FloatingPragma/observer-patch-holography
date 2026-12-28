# Two local reports from one 16-unit release

Observers **3 and 8** can forecast the six outlet counts for each of two later four-unit exposures. Station 0 admits sixteen units in one batch. Observer 3 recognizes its report within 49 paid entries and observer 8 within 33. Both recognize their own stopping event without a clock comparison, an end signal or an appointment between individual releases. Their paired reports predict both exposures on all **1,944 enrolled preparations**. [Native records for seed 1879](reporters-1879.json.gz) · [Seed 1901](reporters-1901.json.gz) · [Counts and controls](reporters-readings.json)

On the displayed 1879 preparation, grant three units to 0 and clear, then admit the bulk sixteen at 0. Observer 3's read starts after its credit 102, entry 207, and finishes at credit 127, entry 256. Observer 8 starts after credit 94, entry 191, and finishes at credit 111, entry 224. Both receive another book entry later in the exposure. From the two reports, forecast one collection each at **33, 34, 35, 36** for a subsequent dose (2,1,1) at (0,1,8), and at **32, 33, 35, 36** for (1,2,1). Both outcomes occurred on independent continuations from the cleared diagnostic bank. These are the same counts forecast by the earlier procedure with sixteen successive single releases. [Earlier experiment](../three_source/README.md)

## How each observer recognizes its report

Supply the start of the diagnostic to each enrolled reporter. A subsequent paid entry contributes one of six symbols: a debit through one of three doors, or a receipt from one of three priority slots. Build the codebook from the enrolled diagnostic words. On each branch of its prefix tree take the shortest enrolled word, and truncate that word if it meets the station's cap. The resulting local codes are prefix-free. On a fresh exposure the observer reads entries until a word in its codebook is reached. Every accepted word ends on a positive local event. A longer continuation with this prefix produces the same local report.

Pool just the two reported words. Each compatible preparation has a calibrated post-diagnostic profile of next doors. From those profiles the earlier single-release measurements forecast both four-unit counts, which we checked against distinct native four-unit continuations. The reader gets no opening seed, preparation index, timestamps, future words or terminal count. Reporting stations may finish at different times. Their local start cuts, the codebooks, the roster, and comparing the two reports are supplied apparatus. This experiment reconstructs the answer available to observers who pool the reports. It does not demonstrate message delivery between the two homes during those same four-unit histories.

## Minimum number of reporting stations

For a true preparation i and rival j, if i's entire available stream at every chosen station is a prefix of j's, no positive message on i can eliminate j. This one-sided test handles unequal stream lengths. We checked every ordered preparation pair at each of 38 stations and all 703 two-station rosters. No single station forecasts both doses throughout the pooled census. In the best case, station 0 still has 170 ordered aliases with genuinely different forecasts.

We chose the first lexicographic pair identifying all successor profiles on seed 1879 before inspecting the second opening. This gave 0 and 7, one of 14 successful pairs there. It failed on the new 1901 cohort. Preparations (133,5) and (13,0) give 0 the same 70 entries. At 7 the former's 26 entries are the first 26 of the latter's 28. On the shorter trial the extra two entries never arrive, so 7 cannot use them to decide. The actual outlets are 32,35,36,37 in the first preparation and 32,34,36,37 in the second, for either dose.

A second search used both enrolled openings. These **three** rosters exhaust the pairs sufficient for the two forecasts on the pooled menu.

| Reporting stations | Per-station entry caps | Joint reports | Reading identified |
| --- | --- | ---: | --- |
| 3 and 8 | 49, 33 | 1,944 | All post-diagnostic profiles and both forecasts |
| 0 and 17 | 59, 25 | 1,944 | All post-diagnostic profiles and both forecasts |
| 0 and 9 | 62, 21 | 1,943 | Both forecasts; two profiles give the same reports and the same outcomes |

The entry-cap sums are minimal for these particular capped prefix codes and stated targets. Using a fixed number that every trial actually reaches is weaker. For 0 and 17 those fixed lengths are 56 and 20 and two forecast groups remain ambiguous. The pooled placements and dictionaries were calibrated on these two menus. The first pair's failed transfer to 1901 shows why a new opening needs a fresh check. No universal mapping from a local signal to a particle property follows from this census.

Run `python3 -I -S -B reporters.py` for the record-only check and `python3 -B reporters_acquire.py 1879` and `python3 -B reporters_acquire.py 1901` for the full native acquisitions. [Signed-word acquisition](reporters_acquire.py) · [Exhaustive placement check and positive-event decoder](reporters.py)
