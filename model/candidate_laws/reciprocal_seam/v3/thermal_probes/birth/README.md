# Switch a charge-balanced pair at its birth

At each of 39 actual, mutually enrolled strict repairs, we prepared the two newly formed weak stocks in opposite charge orientations. The active receiver and the untouched original partner distinguished the orientations on **all 39** bookings. In 38 of these trials the pair endpoints still had primary contacts to perform. All 99 subsequent endpoint contacts gave the same sharp readings in both preparations. Of 26,352 independent remote bookings at enrolled distance two or greater, **zero** changed their recorded outcome. The sample includes 389 remote formed-stock weak-Z bookings. Counts enumerate source–receiver comparisons and can include the same physical station under different source interventions. [Receipts, exposure counts and original digests](results.json)

| Full sphere | Observers | Eligible births | Births with a later enrolled contact | Later endpoint contacts | Independent remote bookings | Max enrolled distance of these bookings |
|---|---:|---:|---:|---:|---:|---:|
| Level 1 | 80 | 1 | 1 | 1 | 13 | 9 |
| Level 2 | 320 | 3 | 3 | 8 | 162 | 23 |
| Level 3 | 1,280 | 8 | 8 | 24 | 1,776 | 46 |
| Level 4 | 5,120 | 27 | 26 | 66 | 24,401 | 92 |

## What was changed?

The simulated intervention occurs inside the original strict formation callback, immediately after the two sharps become single and the partners are registered. A joint preparation supplies either (neutral upper, charged lower) or (charged lower, neutral upper) in the formed weak code. Both have total $Q/e=-1$. For a native singlet in the basis (upper–lower, lower–upper), rotations by $+\pi/4$ and $-\pi/4$ prepare the two product states, up to an overall phase. The extension is the identity in the upper–upper and lower–lower sectors. We checked unitarity, the two output vectors and commutation with the full two-stock charge operator. The joint instrument is supplied for this experiment. Its primary flag witnesses exactly one matched formation and preserves the selected labels through all subsequent primary comparisons. Its work cost and a native authorization to implement it have not been measured. The early work calibration in the separate [work-probe experiment](../work/README.md) is unchanged. [Formation hook](balanced_birth.hpp) · [Exact two-stock check and native replay](birth.py)

The original active stock travels over its booked sibling gateway to a third observer. The held stock stays with its original partner. We park the registered active port stroke and align both weak analyzers along the registered Z direction in every arm. The code reads the active half with the signed chart and reads the original partner in its own frame. The raw and corrected native detector pointer fields and reciprocal copies are written by the production acquire pass. Both corrected detector copies agree with their respective source or held readings. A repeated neutral-active preparation gives byte-identical material records. A separate native-singlet control on the aligned axes gives opposite corrected bits. Every original preparation, with the hook disabled and the native settings untouched, matches its full archived material and sealed journals.

For example, on Level 2 observer 17 formed the pair with 28 at their dependency rank 2. Afterwards 17 served two further enrolled contacts, with 2 and 19, and 28 served one with 31. Receiver 19 and held observer 28 recorded $(0,-1)$ under the first preparation and $(-1,0)$ under the second. Right through the closure of each receiver’s full tagged journal, no independent material record at greater enrolled distance changed. Local dependency ranks order overlapping contacts. They carry no common elapsed-time, proper-distance or plasma-frequency calibration. [Individual birth records](results.json)

## What the null result tests

Every trial used a strict birth that actually acquired an original partner stock and delivered the active half to a distinct third observer on the archived preparation. We tested all such bookings in each archive. These include parked, prescribed paired-Z analyzers on routes whose archived terminal analyzers originally differed. Independent remote bookings retain their original trial and analyzer. The entire 48-byte material record changed only at the selected source, held partner and booked active receiver. All shared primary comparisons, subsequent primary decisions, local native clock hands and enrollments agreed. The scheduled v3 journal was replayed for the untreated and both switched orientations at each level through the seal of every observer. For additional selected sources at each level all inputs to that deterministic scheduler were exactly the same. The enrolled routes and the tagged initial readings therefore reproduce the same completed histories for those trials as well. [Journal input definition](../../engine.py) · [Native primary and acquired detector records](../../../coupled/coupled_run.cpp#L132)

In the registered primary operation, an enrolled comparison consumes complementary *sharp loads*. Changing the balanced weak-code orientation after pair formation cannot change those sharp loads, enrollment bits or ballots. Induction through the remaining comparisons keeps their records equal. The subsequent booking and chart depend on the same retained material and enrollments. Only the marked two-stock detector instrument reads the orientation and delivers its comparison copies to its own two readout endpoints. Consequently the result identifies a finite mechanism for the observed lack of remote response on this interface. It does not resolve collective responses under other admissible field probes or charge-transport couplings. A measurement of screening needs an independently booked remote field or force probe that is demonstrably sensitive to this source. The [sharp-load control](../material/README.md) changes a different, directly serviced observable.

## Reproduce

From the RER root with the published experimental readers and the original complete Level 1–4 archives, run the command below. The native table can be regenerated from the published model by omitting the optional table path. Python 3.11+, NumPy, SciPy and a C++17 compiler are required.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.v3.thermal_probes.birth.birth --tables PATH_TO_TABLES_BIN --verify
~~~
