# Can a different calibration of each clock restore fixed ranges?

**2b · Observer comparison.** On each of the two discovery histories in the [four-observer experiment](README.md), take a separate strictly increasing clock for each home. It can assign any dates to its own entries, or any dates to its successive credits. In the credit version, issues at the same credit have the same date. The proofs use only local differences. [Integer checks](clock_bounds.py) · [Measured intervals](readings.json)

## Subtract the time the peer took to answer

For call number n from h to k, write A for issue, B for reception, C for the issue of the answer and D for its reception. Compare

    Q(h,k,n) = [T_h(D) − T_h(A)] − [T_k(C) − T_k(B)].

Each observer may choose a new unit and any nonlinear clock conversion once for its whole book. The subtraction tests the hypothesis that these conversions make the durations commensurate. Allow a different constant Q for each directed pair. In particular we need neither equal outward and return times nor a Euclidean embedding.

Take the first listed Q minus the second in each row and sum. If the constants work, the answer must be zero.

| Caller | Peer | Add call | Subtract call |
|---:|---:|---:|---:|
| 312 | 444 | 16 | 18 |
| 312 | 724 | 12 | 10 |
| 444 | 312 | 16 | 15 |
| 444 | 724 | 9 | 10 |
| 724 | 312 | 10 | 11 |
| 724 | 444 | 10 | 9 |

Expanding the twelve expressions and cancelling equal dates leaves exactly the **sum** of these local durations. Read one column at a time.

| Clock | Intervals by entry | Intervals by credit |
|---:|---|---|
| 312 | 4193–4198 | 2090–2092 |
| 444 | 4208–4215, 4218–4220, 4224–4229 | 2097–2101, 2102–2103, 2105–2107 |
| 724 | 3992–3993, 3998–4001 | 1991–1993 |

Every surviving interval is positive. Thus even after removing each peer's measured wait, some directed pair has different Q on different calls. Intermediate waits, the route and changes in the source or clocks could affect the readings. The result concerns this stationary model of the entire journey.

## How much variation must an uncorrected range model allow?

Consider instead a caller using the whole duration from A to D. First take just observer 724. If each arm has its own positive lower duration and a common upper-to-lower factor K, two rows suffice.

| Caller | Enclosing trip | Its credits | Successive disjoint trips inside |
|---:|---|---|---|
| 724 | to 312, no. 4 | 1953–1961 | to 564, nos. 6–9, at 1953–54, 1955–56, 1957–58, 1960–61 |
| 724 | to 564, no. 20 | 1997–2001 | to 312, nos. 13–14, at 1997–98, 1999–2001 |
| 312 | to 564, no. 7 | 2075–2081 | to 444, nos. 12–13, at 2075–76 and 2077–78, then to 724, no. 7, at 2079–81 |

Let x and y be the lower durations to 312 and 564 at 724. The gaps between the inner trips force Kx > 4y and Ky > 2x, hence **K > √8**. This uses a single caller without any shape assumption.

Now test the [two lengths of the first survey](../SHAPE.md) as nominal lengths. Let r be the long-to-short ratio, between 1 and 2. At each caller choose units freely so short trips should take between 1 and K, long trips between r and Kr. The long pairs join 724 to 312 and 444. Keep this assignment as a hypothesis even when allowing spread in the original readings.

The first row forces Kr > 4. The third gives K > 2 + r. The same strict gaps occur in journal order. On the full 188 trips the sharp infimum is

    K(r) = max(4/r, 2 + r).

To see sharpness, first allow dates to stay equal. At r = 1 and r = 2, the reader constructs dates with all short durations in [1, 2 + r] and all long ones in [r, 4]. It checks each inequality by substitution. For a lower bound L on the duration from i to j, impose T(j) ≥ T(i) + L. For an upper bound U impose T(i) ≥ T(j) − U. Insert zero lower bounds along each home’s ordered dates. Repeatedly raise deficient dates from zero, then check every inequality. Interpolating the two resulting lists linearly in r preserves all the bounds. For any K above the infimum, add a sufficiently small positive multiple of the local index to each date. There are finitely many constraints, each upper bound has positive slack, and the lower bounds remain valid. Interpolate between sampled dates to extend each clock.

The minimum infimum occurs at r = √5 − 1 and equals 1 + √5. In symmetric relative terms K = (1 + e)/(1 − e), so the required tolerance exceeds 52.78%. This is a deterministic requirement on the proposed ruler. It uses no distribution of errors. Sharpness concerns free local clocks only. Additional calibration conditions can only raise the minimum spread.
