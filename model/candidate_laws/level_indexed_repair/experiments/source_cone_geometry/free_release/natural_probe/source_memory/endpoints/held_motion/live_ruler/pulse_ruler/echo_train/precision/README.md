# Two observers compare 1,025 echoes

A sends a marked request only after hearing B’s previous answer. B can answer after receiving that request. In addition to the echo, **each observer counts payments from a different, continuously funded neighbour**. Each reads its local pilot at the closing payment of the incoming sweep. The notebooks verify the full order of that sweep and both signatures on every outward and return transfer.

At Level 2 the observers were 276 and 283 on the blank and direct preparations. At Level 202 they were F and Y at O’s K21 reception on the ring and bypass, with both source holdings. The 257-return series ran both ways, with a prompt mirror and with a mirror held for one extra paid turn. Its 12 separate withdrawal controls lost their fourth acknowledgement and stopped at three completed exchanges. Both observers’ clocks continued. The prompt and withdrawal use identical funding. The delayed preparation reserves extra work for its longer train. The 1,025-return series uses the forward prompt route on all six preparations.

| Acknowledgements per train | Completed trains | Independently counted B pilot periods from detection 2 to the last | Allowed mean B period in A units |
|---:|---:|---|---|
| 257 | 24 | 255 prompt, 510 with a hold | Strictly between 254/255 and 256/255 (±0.3922%) |
| 1,025 | 6 | 1,023 prompt | Strictly between 1022/1023 and 1024/1023 (±0.09776%) |

**Operational radar rate.** A dates B’s jth detection at the midpoint between acknowledgements j−1 and j on A’s clock. B dates that same detection with its own pilot. The ratio of the two measured spans is **exactly one**, both over the full comparison and from one detection to the next. This is a record-clock calibration under a stated radar dating convention.

**Mean elapsed period without midpoint dating.** Write Aⱼ for A’s acknowledgement sweep and Bⱼ for B’s corresponding detection sweep. The signed requests, answers and local order give Aⱼ₋₁ < Bⱼ < Aⱼ for every j from 2 through N. Consequently the duration from B₂ to Bₙ lies strictly between Aₙ₋₁ − A₂ and Aₙ − A₁, with N the last acknowledgement. If A assigns one unit to its own pilot period and a return spans r such periods, these limits are r(N−3) and r(N−1). B independently counted r(N−2) of its own pilot periods across those detections. Dividing gives the bounds in the table. The argument permits variable B periods, asymmetric outward and return journeys, and waits. It uses no synchronization between stations.

The precision applies to the mean interval of the funded pilot at B relative to A’s on the tested preparation. It supplies neither seconds per pilot period nor the gravitational rate of an unfunded modular clock.

Run `python3 -IBS read.py` to verify all four archives. For a native replay use RER’s simulation Python and run `python -IB acquire.py LEVEL N` for levels 2 and 202, with N equal to 257 or 1025. The reader checks both pilot doors, the full marked paths, the wait and withdrawal controls and the clock bounds. [Registered comparisons](PLAN.md)

The two openings also permit a source-information comparison with the clocks running. On the Level 202 ring, two local door readings identify the choice of holding. On the bypass these two readings coincide. With equally weighted holdings, this gives one shared bit on the ring and zero on the bypass at the same radar rate. [Read both quantities from the recorded exchanges](source_information.py)
