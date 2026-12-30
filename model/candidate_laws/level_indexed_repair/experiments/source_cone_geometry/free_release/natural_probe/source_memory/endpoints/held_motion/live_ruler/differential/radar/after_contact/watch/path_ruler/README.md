# How far did the free tracer travel between two returns to observer 258?

Observer 258 received a payment from 293 on credit **2049**, then received from 293 again on credit **2052**. Between the two events, the tracer made twelve paid transfers and returned to its starting station. Pricing every hop on a separate copy immediately before that hop gives **9.7637592 work lengths** at dose 48 and **9.7637930** at dose 96. Dividing by the three ticks actually recorded by 258 gives **3.2545864** and **3.2545977 work lengths per 258 receipt interval**. The two purchase sizes provide separate calibrations. Their difference measures the observed dose dependence.

These are measurements of one free trajectory on the complete Level 2 sphere (2a, 2b). The earlier incidence reached observer 276 on credit 970. Its paid reply reached 283 on credit 1462. Only after that flight cleared did the lab release one fresh surplus at 258. No further grants entered this tracer's flight. Residents and a passing surplus are interchangeable at a payment. The signed sequence follows transferable work; identifying a particular electron, or assigning that work an independently measured rest mass, requires a separate comparison. [Source response and controls](../../README.md) · [Independent dating of the two events](../README.md)

## Putting the ruler on the moving preparation

Reopen the same direct source preparation. At each transfer from the second through the fourteenth, stop on the new receipt and check the whole prefix against the original free journal. Continue the science copy without intervention. On separate copies buy 48 or 96 work units at either end of the *next* traversed contact. Also let a copy finish with no purchase. A buyer and its neighbours check both sides of every counted issue. For buyers A and B, form the two self responses minus the two cross responses, after subtracting the no-purchase counts. Division by three times the dose gives the squared work distance. Its positive square root is the calibrated length. [Acquisition](acquire.py) · [Signed purchases at all thirteen cuts](rulers.json.gz)

Both terminal events are at 258, so their measured endpoint separation is zero. The travelled path, including every retraced leg, is

```text
258 → 281 → 258 → 263 → 256 → 263 → 258 → 293 → 294 → 293 → 316 → 293 → 258.
```

| Dose | Squared work distances on the twelve legs | Total length | Length per 258 tick |
| ---: | --- | ---: | ---: |
| 48 | Eight × 2/3, four × 47/72 | 9.7637592 | 3.2545864 |
| 96 | Two × 21/32, six × 2/3, two × 47/72, two × 191/288 | 9.7637930 | 3.2545977 |

Each leg uses its own purchased distance on the departure cut. The eight-buyer survey at the first return also predicts all eleven subsequent leg prices at both doses, and its complete distance table agrees with a fresh survey at the fourth return. Treating the first contact length as universal misses four of twelve traversals at dose 48 and ten of twelve at dose 96. The source distance matters to the calibration as well. At dose 96 the squared distance from 276 to 258 is **185/144 before the tracer is launched** and **41/32 at either identified return**. The source-to-258 purchase at dose 48 likewise moves from 23/18 to 91/72. The experiment therefore uses the returns' own ruler.

Observer 293 supplies a second timing check. Its credits 2224, 2225 and 2226 lie strictly between the two 258 events. The later reporting experiment adds the causal upper bracket at 2227. With its ticks interpolated at equal spacing, the elapsed time lies strictly between two and four 293 intervals. The corresponding mean at dose 96 is between 2.44094 and 4.88190 work lengths per 293 interval (rounded outward). The independent watcher 59 measures its *report* arrivals on its own paid pilot; converting their separation to a science duration requires its one-way reporting delay. [Watcher timing controls](../README.md)

This result supplies calibrated operational motion past a previously observed source response. The first and fourth returns have the same source distance; positive path length alone determines neither an added radial acceleration nor an inverse-square strength. The diameter of a straight 3D path, the particle's identity, its energy and an entropy–curvature coefficient need measurements or a theorem connecting them to these records.

Run `python3 -IBS read.py` for the cold receipt check, dose and first-leg controls, and rational bounds on the sum of square roots. Run `python -IB acquire.py` in the reference simulation environment to reproduce the archive. [Reader](read.py)
