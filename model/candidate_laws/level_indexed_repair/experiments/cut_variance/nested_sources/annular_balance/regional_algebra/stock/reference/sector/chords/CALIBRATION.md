# Can three observers use one another's echo clocks?

With the grant at 4, observer 19 receives its paced reply from 29 after 39 local credits. With roles reversed, 29 receives its reply after 25. Both mirrors record a two-credit wait. A rate difference could explain that pair alone. Observer 25 supplies a third comparison. Even allowing every measured interval to shift by one credit, the three clock conversions cannot agree around this triangle.

Write Tᵢ for i's launch-to-return interval and wⱼ for j's handling during that trial. Exchange roles to obtain Tⱼ and wᵢ. With stationary rates qᵢ, qⱼ in local credits per common comparison unit and a common sum h of the travel legs, Tᵢ = qᵢ h + (qᵢ/qⱼ) wⱼ. The reverse trial gives the same h. Solving gives qᵢ/qⱼ = (Tᵢ+wᵢ)/(Tⱼ+wⱼ) and qᵢ h = (TᵢTⱼ−wᵢwⱼ)/(Tⱼ+wⱼ). This requires no shared clock origin.

The ratios around a triangle must multiply to one and the corrected trips must be nonnegative. For 19 → 25 → 29 → 19 on grant 4, allowing ±1 on every T and w and keeping waits nonnegative gives upper bounds 18/23, 27/18 and 29/39. Their product is 261/299. No positive rates can repair this discrepancy. The test requires the private tick payer's calibration to transfer between two routes at the same home. Relay service can also affect a return. [Finite clock proof](Clock.lean)

| Programmes in one fit | Exact intervals compatible | With ±1 credit per interval |
|---|---:|---:|
| Primary pace | 0/9 | 5/9 |
| Faster relays | 0/9 | 9/9 |
| Primary and mirror hold | 0/9 | 4/9 |
| Primary, mirror hold and faster relays | 0/9 | 0/9 |

Each row counts the nine source and depth combinations. Allow separate rates on each triangle and a free duration per edge. In a joint fit rates and durations must transfer across the listed modes. The last test needs over 5.39 credits of allowance on every triangle. On the fast drive a single choice of rates and edge times across all three preparations is compatible at one credit at each depth. One credit is a sensitivity test. A success establishes compatibility with the travel sums. First light, proper clock rates and physical angles need independent evidence.

Set uᵢ=1/qᵢ. Each trial allows h from Tᵢ⁻uᵢ−wⱼ⁺uⱼ to Tᵢ⁺uᵢ−wⱼ⁻uⱼ. At each pair those intervals must have a common nonnegative member. Compare every lower endpoint, including zero, with every upper endpoint. Each nontrivial inequality either fails outright or bounds a ratio of positive clock units. A simultaneous solution exists exactly when no cycle of upper bounds has product below one. The rational solver constructs and rechecks a witness when feasible. Allowances vary independently across readings.

Run `python3 -ISB clock_read.py` for the individual-edge and triangle tests. The [calculation](clock_results.json) gives error brackets within 1/1024 credit. [Plan](CALIBRATION_PLAN.md) · [Marked clock comparison](ORDER.md)
