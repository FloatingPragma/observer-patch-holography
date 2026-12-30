# A finer pilot separates two free return times

Observer 195 heard the second science return in bin **21** on the short 356-grant preparation and bin **18** on the short 358-grant preparation, counting from bin zero at its first return. The shared reference arrived in bin **24** on both runs. At 240 the corresponding science bins were 10 and 9, and the reference bin was 12 in both. Each reading matched the [forecast filed before the acquisitions](https://github.com/FloatingPragma/observer-patch-holography/commit/cab006ff01793a8c2b048d0a42eec7a2e3d4e7bf). [Signed observer records](books.json.gz)

### What the observers read (2a, 2b)

Keep the source, five installed door settings and shared starting payment of the [published free release](../README.md). Each pilot turn buys three ordinary payments, one to each neighbour. Observer 195 bought a turn after every two service opportunities, 240 after every four. The service programme first purchased 37 and 19 calibration marks, respectively. A science or reference arrival sharing an opportunity with a clock purchase entered the buyer’s book first. Observer 195 sent paid notices of each science and reference return to 240. Its first science receipt from 240 set bin zero. Each later arrival was bracketed in both notebooks. The opportunities prescribe funding and service; the dates in the table come from actual matched payments.

| Original source grants, short setting | 195’s bins for science / reference | 240’s bins for science / reference | Bounds from 195’s bins with uniform marks |
| ---: | --- | --- | --- |
| 356 | 21 / 24 | 10 / 12 | 20/24 < ratio < 22/24 |
| 358 | 18 / 24 | 9 / 12 | 17/24 < ratio < 19/24 |

A ratio compares the interval from the **first** science return to the second with the interval from that same first return to the reference arrival. With uniform periods within each trial the first ratio exceeds the second by **more than 1/24**. The rate can differ between trials. The [older clock](../joint_bounds/README.md) gave intervals that touched, even with both observers’ books. The [clock-drift bound](DRIFT.md) states how much variation in successive local periods the positive margin can tolerate. The pilot purchases alone establish the recorded counts; applying a duration bound requires a physical bound on those periods.

Each finer-clock trial contained 79 pilot purchases and three two-turn reports at 195, plus 40 pilot purchases and the one-grant reference escrow at 240. The reader checked 472 actual bilateral payments on 356 and 466 on 358. Removing only the paid clock turns and reports recovered **every** original science and reference book, including the order of the arrivals. The earlier three/four schedule reproduced its whole original archive on these two preparations, and reversing the native service enumeration gave identical new books. This is a source-off return timed with funded instruments. A frequency calibrated to the independently measured rest energy remains open.

Run `python3 -IBS read.py` for the comparison and `python3 -IBS drift.py` for the variable-period bound. With the native dependencies, `python3 -IB acquire.py` repeats both clock programmes. Archive SHA-256: `4efa267df4646a9a743fa09a35ed26b97d2c9dfafcd08c73af9d65c065fb2fd3`.
