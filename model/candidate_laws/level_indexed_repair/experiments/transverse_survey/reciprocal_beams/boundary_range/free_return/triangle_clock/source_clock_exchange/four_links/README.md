# Four measured links bound the size of the entropy-carrying face

Observer 47 receives the held triangle tour back one credit after it begins. How large must any of the links be, if the triangle is the face whose area carries the measured entropy change? On bounded Level 202, seed 1503 and source setting 11, the ordinary payment books identify the following four contacts in grant 13. The tickets give payer, door and ordinal. The last two columns give receipt counts on the named observer’s own clock. [Four bilateral records](receipts.json)

| From → to | Ticket | Payer at issue | Payee at receipt |
|---|---|---:|---:|
| 47 → 26 | (47, 2, 623) | 1853 | 1912 |
| 26 → 13 | (26, 2, 639) | 1912 | 1932 |
| 47 → 30 | (47, 1, 623) | 1852 | 1834 |
| 30 → 51 | (30, 2, 613) | 1835 | 1751 |

The third ticket is from the short 47–30–47 excursion immediately before the triangle tour. The fourth is from the tour. They share station 30 at different times. An interpretation as one face needs the stations to stay at the same positions across both excursions.

## A ruler test without a clock conversion

Let each of those four proper separations be at most h in the same stationary reconstruction, and let the 47–13–51 face be Euclidean. The triangle inequality bounds its sides out of 47 by d₄₇,₂₆ + d₂₆,₁₃ and d₄₇,₃₀ + d₃₀,₅₁. The area is at most half the product of the two sides, whatever the included angle. Hence A₁₁ ≤ 2h². Seven paired cancellations in the [six-reading comparison](../../ranging/source_pair/units/README.md) give ηA₁₁ ≥ 4 ln 3 under the common entropy-carrying face and fixed-proper-volume first laws. At Einstein normalization η = 1/(4ℓₚ²), **at least one of these four named separations must reach √(8 ln 3) ℓₚ ≈ 2.96461 ℓₚ**. Independently ranging all four below this floor would falsify that joint assignment. Four upper bounds of different sizes can instead be tested by requiring the product of the two sums above to reach 32 ln(3) ℓₚ². [Finite area implication](FourLinks.lean)

The supplied Level 202 screen and mean tile area 1.631 ℓₚ² give a concrete competing ruler. Assign each owner the normalized centre of its physical screen triangle and use straight chords on that embedding. At 47, 26, 13, 30 and 51 the loader gives physical triangle IDs 15, 12, 1, 14 and 9. The four chords in table order are 1.15357, 0.96208, 1.15357 and 1.15357 ℓₚ, rounded. The centre triangle has area between **1.51308158 and 1.51308159 ℓₚ²**, against the required minimum **17.57779661 ℓₚ²**. Even on setting 11 alone its lengths would need a common multiplier of at least 3.40840. Any multiplier fixed across settings 10 and 11 still makes their two centre areas equal, whereas the entropy premise requires their difference to be 16 ln(3) ℓₚ². The normalized midpoint construction is the screen’s supplied analysis chart. A virtual bulk reconstruction can assign different ranges at the same screen addresses. [Certified coordinate bounds](screen_ruler.py)

## Which time can an inter-grant wait change?

The native carried marks enclose this face tour between 0’s consecutive receipts **1922** in grant 6 and **1923** in grant 14. Each grant ends with its only mobile unit reaching collection. The laboratory then admits the next unit. There are eight such boundaries after grants 6 through 13. The books contain the named receipts, the time order and the measured credits at other stations that enclose the same gap. [Source-clock acquisition](../acquire.py) · [Matched final payments at the eight cuts](receipts.json)

Consider any stationary interpretation in which the fully settled grants occur successively and no independent proper-duration bound across one such cut has been imposed. In its comparison of the observer dates, delay all events after the cut by the same positive amount w in the stationary frame, in units of 0’s time. An earlier event still precedes every later event it could cause. Every matched transfer stays within its own grant and keeps its duration, as does the entire tour at 47. Every local credit and peer mark is identical. The inferred duration at 0 between 1922 and 1923 increases by w. The fit therefore has **no finite upper bound on this source interval from within-grant durations and these orders alone**, even when the physical ruler and the entire duration of grant 13 are fixed independently. This freedom concerns the assignment of unrecorded durations in the reconstruction. The laboratory’s order of admitting grants specifies no elapsed proper time.

A separately calibrated upper bound on a local interval at another observer that covers the same cut can restrict w, given its rate correspondence to 0’s reconstruction. A receipt counter or modular phase indexed solely by the same receipts preserves this ambiguity until its physical rate over that interval is established. A continuously calibrated source triggering the next grant with recorded latency could supply another test. The area comparison above does not require any of these timing premises.

Run `python3 -ISB read.py` for the bilateral tickets and settled boundaries. With the repository Python environment, `python3 -IB screen_ruler.py` checks the frozen addresses and encloses the 202 midpoint subdivisions using Arb ball arithmetic. Run `lake env lean <path-to-FourLinks.lean>` from the repository Lean environment for the finite implications.
