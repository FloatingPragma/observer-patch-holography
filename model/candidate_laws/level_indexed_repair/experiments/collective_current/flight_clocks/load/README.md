# What can station 7 pay while the excitation is there?

Observer 7 can hold the freely moving excess, receive no intervening credit, and go from **one available transfer to zero**. Starting from the same settled Level 0 opening in three calibration trials, we gave 7 zero, one or two units. Independent payees recorded zero, one or two new tickets. For the flight measurement we stopped copies of the free experiment at successive entries in 7’s journal. In each copy we requested service at 7 alone until it could make no further payment. On another copy we added one calibration unit before making the same requests. All successful tickets have matching issue ordinals, payloads and payee receipts. The last request in each copy left all four local books unchanged. [Protocol](PLAN.md) · [Native measurements](readings.json)

| Cut on 7’s own book | What 7 has just recorded | Local credit | Payees that received new tickets | Count with one calibration unit added |
| --- | --- | ---: | --- | ---: |
| 232 | Incoming excess from 8 | 115 | 2 | 2 |
| 233 | Ordinary payment to 2 | 115 | None | 1 |
| 234 | Ordinary intake from 20 | 116 | 8 | 2 |
| 235 | Excess forwarded to 8 | 116 | None | 1 |

Here the background granted two units at 0 and one at 1. Station 8 added its unit at its own version 241. At 7’s entry 233, one calibration unit makes ticket (7, 0, 40) payable immediately. Without that addition, 7 must wait for 20. At entry 234, 8 receives that same ticket at its credit 120 when 7 alone is permitted to work. The unprobed flight returned it at that same credit. The serial release and both timings on the other background each gave one available transfer upon the matched arrival at 234, then zero after the matched departure at 235. [Independent clock report](../REPORTER.md)

The instrument measures how many actual transfers the station can perform before its next incoming payment. Its service requests and fixed preload are supplied apparatus. The comparison proves that instantaneous local spending capacity can vanish during the lifetime of this excitation, even when its later departure is certain. The physical energy released upon capture or the energy associated with its phase requires a separate calibration. A separate experiment measures a payment enabled by capture at another receiver. [Capture and phase comparison](../../../particle_identification/energy/flight/README.md)

From this directory, run `python3 -B measure.py`. It reacquires the four flights, three direct calibration readings and twenty disposable load probes with the native payment rule and verifies each against the archived result. [Measurement program](measure.py)
