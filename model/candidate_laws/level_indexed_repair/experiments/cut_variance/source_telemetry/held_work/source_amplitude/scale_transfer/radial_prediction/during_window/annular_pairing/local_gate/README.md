# Four units at the observer who can tell the difference

During the four-choice preparation on bounded opening 1504, observers 26 and 30 record incoming payments. Later, 26 uses its receipt count and 30 uses the contact slots of its first and fourth receipts to decide how many of their reserved science units to pay early. Each acts on its own journal from its own marked window. There is no message carrying a parity choice between the core and the annulus. The lab supplies these gates and the equal exposure to sixteen initial core placements. [Gate registration and held control](PLAN.md)

The total remains twelve science units. The core homes receive one each, and the eight annular units are allocated as 2, 4, 2 and 0 at homes 26, 30, 62 and 64. Comparing early with late payments in a common ticket unit, let C be the inner net count divided by two after subtracting the late net from the early net. A is the corresponding difference independently measured at the four annular donors. The outer observers measure C+A by matching actual crossings. The paid terminal loads confirm the twelve discharges. Four additional probes each make a separately funded payment during the source window.

| Opening 1504 | Inner variance | Annular variance | Covariance | Outer variance | Inward landings from 43, out of 16 |
|---|---:|---:|---:|---:|---:|
| Local gate | 1 | 5/2 | 0 | 7/2 | 10 |
| Reverse core home 4’s timing | 1 | 5/2 | +1 | 11/2 | 15 |
| Observer 30 ignores receipt order | 1 | 1 | −½ | 1 | 15 |

Reversing the core donor leaves the annular reading unchanged at **each individual placement**. The core still takes the same values with the same frequencies. The resulting difference comes from the covariance. In the local-gate arm, A takes −1 eight times, +4 twice and 0 six times. When A is +4, the two measured C values are 1 and 0, whereas the unconditional C has mean zero. This directly exhibits dependence with zero covariance. On opening 1500 the same three instruments record constant A=1 and outer variance 1. The laboratory gate’s performance depends on which preparation records its donors can resolve. [Native journals](books.json.gz) · [Independent signed-source and probe readings](readings.json)

**Why four units?** Across all placements at 1504 the annular homes’ prior paid words form three distinguishable groups. Their multiplicities are 8, 2 and 6. The inner signed counts summed within those groups are 4, 1 and −5. Call the total early annular payments in the three groups x, y and z. Covariance zero requires 4x+y−5z=0, hence y−z=4(z−x). All of these payments are integer counts. Only observer 30 sees different words in the y and z groups. With fewer than four units available there, |y−z|<4, forcing x=y=z. Four units at 30 attain a nonconstant solution on the measured books. This bound applies to deterministic, pre-cohort gates using the four donors’ recorded prefixes with fixed funding by home. At 1500 the full earlier books distinguish just two groups with inner sums +4 and −4. Under the same hypotheses even increasing the budget cannot make a varying zero-covariance annulus there. [Lean bound](../Annular.lean)

Replay `acquire.py` with the simulator interpreter and `-IB`. Run `python3 -ISB read_gate.py` for the independent check. Physical source mass and proper radial calibration remain open.
