# How much volume can four observers infer from their echoes?

**2b · Bounded Level 202, opening 1501.** Each caller labels one outgoing payment. The other three observers reply, and the caller records where each answer first arrives. The following counts run from the common issue to each return on the caller’s own receipt clock. Both source placements give the same table. Within a row, equal counts are answers on the same incoming ticket. [Paid tickets and joint returns](records.json) · [Native replay](read_four.py)

| Caller | Return from 312 | From 444 | From 564 | From 724 |
|---|---:|---:|---:|---:|
| 312 | — | 2 | 2 | 5 |
| 444 | 4 | — | 4 | 5 |
| 564 | 3 | 3 | — | 3 |
| 724 | 5 | 5 | 2 | — |

Assume stable, strictly increasing conversions from local credits to elapsed durations across the matched enquiries. Suppose the six inferred separations are reciprocal and proportional at each caller to its measured round-trip duration. These premises include an account of waiting, relay delays and the return path. At 564 the three incoming answers determine equal sides of length s. At 312 the answer from 444 arrives with the answer from 564, giving a fourth side of length s. At 724 the replies from 312 and 444 arrive together and later than the one from 564. These last two sides have length L > s.

## A planar and a spatial reconstruction

Write r = L/s. In a Euclidean reconstruction, use s as the unit and take three rays from 564 to 312, 444 and 724. Call their unit vectors u, v and w. Squaring the measured distances between endpoints gives

    u·v = ½,     u·w = v·w = 1 − r²/2.

The determinant of the three-by-three matrix of these dot products is ¾ − (1−r²/2)². Its square root is six times the tetrahedral volume in units of s³. Thus

    144 V²/s⁶ = 3 − (r²−2)².

For r > 1 this is realizable exactly when r ≤ √(2+√3). For a construction, take u and v at (√3/2, ±1/2, 0) and set w = (x, 0, √(1−x²)) with x = (2−r²)/√3. The planar solution occurs at r = √(2+√3), where x = −1. The choice r = 5/3 gives a positive volume. Each ratio can be read off the same records by giving each tick in the first block at its home duration 1/n, and each of the m further ticks to the long return duration (r−1)/m. At 564 only the first block appears. A control r = 2 also has strictly increasing clock readings. Its negative determinant excludes a Euclidean realization of those six distances. [Calculation](shape.py) · [Gram identity and volume bounds in Lean](Shape.lean)

## What an independent clock calibration could decide

A clock with constant duration per credit would require r = 5/2 at 312 and r = 5/4 at 444. This excludes the installed linear modular hand as the elapsed-time assignment for this reciprocal range model, even with an arbitrary unit for each observer. An independently justified nonlinear conversion can be tested against each recorded window.

Suppose the longest tick duration at a home is at most three times its shortest in that window. The blocks contain (n,m) = (2,3) ticks at 312 and 724, and (4,1) at 444. Their scaled mean durations are 1/n and (r−1)/m. The distortion bound confines r−1 to [m/(3n), 3m/n] at each home. Intersecting the intervals gives **3/2 ≤ r ≤ 7/4**. The block-constant clocks above attain both endpoints and every intermediate ratio. On this interval r²−2 is positive and increasing, giving the sharp bounds

    √479/192 ≤ V/s³ ≤ √47/48.

**One observer suffices for the lower bound.** At 444 let S be the independently timed interval from credit 2048 to 2052 and D the further interval to 2053. Its measured ratio fixes r = 1+D/S. If D ≤ 3S/4, then 1 < r ≤ 7/4, so −1 < r²−2 ≤ 17/16. This alone gives V/s³ ≥ √479/192. The comparison involves three dates at 444 and tolerates arbitrary variation among its first four ticks. It does not require a distortion bound at 312 or 724. More generally, a measured upper limit D/S < √(2+√3)−1 suffices to exclude the planar solution. Sampling the installed linear hand gives D/S = 1/4, incompatible with the reciprocal ratio of 3/2 from 312 on that same hand. A calibration used with this inference also needs a common reciprocal distance reading across homes.

For the planar solution the smallest possible joint distortion is 4(√(2+√3)−1), about 3.73. Observer 444 sets that threshold through its four ticks to the first return and one further tick to the last return. A factor-three bound would therefore force positive tetrahedral volume under this geometric interpretation. It is a supplied calibration for this test. A physical test would read an independently calibrated local phase or duration across these same intervals, then check reciprocity and the range interpretation. The two source placements give identical reconstructed volumes for any one choice of these rulers. Relating that tetrahedron to the fixed-volume region of the gravity theorem is an additional physical premise.

Run `python3 -I -S -B shape.py` here to verify the bounds on the stored readings.
