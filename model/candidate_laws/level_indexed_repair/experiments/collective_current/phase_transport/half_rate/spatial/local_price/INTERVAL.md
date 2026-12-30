# What happens to the work price between clock marks?

On the held staggered preparation, observer **64128** recorded three original clock intakes. The first twelve-job bill was 10 grants, the second 11, the third 10. The ordinary ledger and the [verified job-price rule](README.md) also give the intervening prices. The intermediate payer is a distinct neighbour on local side 2. A complete group of the reader's own payouts separates its intakes.

| Complete local group, in order | Clock intake | Payout | Second payer | Payout | Clock intake | Payout | Second payer | Payout | Clock intake |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Twelve-job price in grants | 10 | 12 | 10 | 12 | 11 | 12 | 11 | 12 | 10 |
| Signed displacement $21-2P$ | +1 | −3 | +1 | −3 | −1 | −3 | −1 | −3 | +1 |

After each complete payout the reader has one resident. Its next twelve jobs require twelve fresh grants. Each reported intake is followed by a local issue, and each reported payout by a receipt, closing the group. This reconstruction uses no ordering among the payments within one intake. The three primary prices are directly purchased on disposable copies. The intermediate prices follow from the same paid stock balance on that preparation. The staggered arm and the uniform arm reproduce the pattern at each of the three readers on both Level 202 collars, with the two intervals exchanged where the original phase is reversed. [Independent interval reader](interval.py)

**A sign test without subdividing time.** Between the first two clock marks above, a continuous interpolation of this particular work displacement must cross zero at least three times. Each crossing lies between the two adjacent groups whose measured signs differ. No positive lower bound on the spacing follows from the ordering alone. The zero is fixed by the calibrated midpoint of **10.5 grants**. Errors strictly below half a grant at each cut preserve all three sign changes. A pure zero-centred fundamental with angular frequency $\pi/T$ cannot give this sequence if the primary interval lasts $T$.

**The two intervals together rule out both pure aliases for the full work price.** Each primary interval has two strictly separated interior dips. The displacement −3 at each payout lies below the readings on both sides. Any smooth single real sinusoid fitting the nine readings, even with an unknown constant offset, must have two distinct interior minima per interval, four in all. Its first and fourth minima are at least three complete periods apart. If the time from the first to the third primary mark is $2T$, then
$$
3\,(2\pi/|\omega|)< 2T,\qquad |\omega|T>3\pi .
$$
Here $T$ can be the mean duration of the two intervals on this observer's clock. The two primary intervals can have different durations. The proof only uses the order of the intervening marks. Errors strictly below one signed unit (half a grant) preserve the strict dips. The comparison excludes $\pi/T$ and $3\pi/T$ as pure frequencies of this *full* linearly read work variable. A mixture can still contain components at either frequency. The [two-clock ambiguity](../../subclock/README.md) holds for the indicated samples of the companion phase bit. That bit, a phase contrast with the traffic background removed, and the instantaneous price of twelve jobs are different measurements.

Run `python3 -IBS interval.py` alongside `python3 -IBS read.py`.
