# Can two stationary modular clocks have different constant rates?

Read the original bilateral journals at 62737 and 62742. Seek a single incoming credit interval at 62742 strictly contained in one incoming credit interval at 62737. Then seek two consecutive intervals at 62737 strictly contained in two at 62742. If both nestings occur, even two *independently chosen* constant time-per-credit calibrations fail. This test uses just order. The cost or duration of a transfer, repetition of dates, the phase of either clock, and any receipt at 1950 are free. Verify on actual finite exposures and the occupied-source control.

### Three shared payments decide the test

Let F be 62737 and R be 62742. Count entries from one, and measure each local interval by the increase in incoming credits. On the ordinary opening these three transfers have matching entries:

| F entry | Direction | R entry |
|---:|:---:|---:|
| 4 | F → R | 2 |
| 5 | F ← R | 4 |
| 10 | F → R | 8 |

F entries 2–5 enclose R entries 2–3. Each interval spans one credit. If the constant duration of one F credit is f and the independently chosen R duration is r, strict local order gives **f > r**. Now R entries 3–8 enclose F entries 5–8. Each spans two credits, giving **2r > 2f**. A choice of origins, delays or different clock units cannot satisfy both. Strictness already follows from distinct entries on the same local books even if an issue and its remote receipt share a date.

The reader found 8,560 instances across 17 exposures including controls. Each of the 640-opening occupied, vacant and sham trials has 643. Their identical books count as three controlled exposures of one response. [Finite reader](finite.py) · [Weighed-source trials](feedback/source/README.md)

The native clocks remain well defined. Each incoming credit advances the stated modular hand by one increment. The excluded calibration assigns every such increment the same elapsed time at its own station in one shared dating. The two-way pilot still measures the mean duration of whole circuits. The result leaves both phase-dependent conversions and descriptions with varying relative clock rates available.
