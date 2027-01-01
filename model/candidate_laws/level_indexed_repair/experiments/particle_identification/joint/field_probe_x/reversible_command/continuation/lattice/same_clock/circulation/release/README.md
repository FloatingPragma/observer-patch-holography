# One release, two currents and a direction test

**2a and 2b · Level 2 and two bounded Level 202 paths.** A, B and C can predict 39 later readings of their two currents after a single deposit. The two Level 202 placements have **identical autocorrelations at every lag** on the repeating part. Yet after a square of 13 one gives 0 and the other 4. Keeping the order of the readings distinguishes them.

No nonconstant yes/no question about one complete trip admits a stationary reversible Markov explanation on this clock, even with hidden variables. The squared current itself needs at least ten frequencies in an undamped cosine description. All ten arise already from classical periodic payments.

## Measurement

Use [OpenRSI’s path, separation proof and books](../../../../../../../../../../openRSI/community/path/README.md) with 600 extra units at T and no later commands. A opens each trip with a receipt from P. A, B and C match the payments that follow it up to the first exit to P or a collector. The trip word records each payer and numbered door in order. It excludes other records such as forwarded pages or earlier credit numbers. A counts P entrances. No duration is assigned to them.

Write $AB$ for the number of A payments to B during a trip, and $AX$ for those to the collector. Measure

$$
u=2(AB-BA+BX-AX),\qquad v=2(BC-CB-BX)+CX,\qquad Q=u^2+v^2.
$$

As in the [driven comparison](../README.md), pool the drains for these differences and give C’s two collector doors half weight each. Full turns at any payer then contribute zero. No payment comes back from the collector.

## A test of every trip question

Use each of 21 consecutive entrances once as an origin on the repeating part. For a real reading let $C(k)$ be its centred covariance at lag $k$. For **every** nonconstant binary function of the complete trip word,

$$
C(1)+C(2)\le -C(0)/10,\qquad C(2)+C(4)\le -C(0)/10.
$$

This finite result includes all 108 orders of the doors. The [exact enumeration](check.py) follows the established 21-trip cycle from a permitted triple of preceding issues. Each cycle contains seven distinct trip words. Taking complements preserves covariance, leaving 63 questions per arrangement. Marking one word occurring once per cycle attains both bounds.

A stationary self-adjoint transfer $K$ for a fixed time-even reading $f$ requires $C(2j)=\|K^j(f-\bar f)\|^2$. The second bound rules this out. A nonnegative transfer also requires $C(1)\ge0$ and fails within two trips. These tests concern the same reading at successive entrances. They leave open a detector retaining several trips, a different clock or a reflection acting on additional directions. Reversal of every payment is not assumed.

## Forecast and checks

On each of twelve records use trips 7–47 to measure $C(0)$ through $C(20)$ for $Q$ from 21 starts without wrapping. The first three values multiplied by 441 are **21,062, −6,700, −5,692**. The matrix $M_{ij}=C(|i-j|)$ on 21 consecutive readings has rank 20 and the all-ones vector is null. Thus in any stationary continuation matching these exact moments the sum of 21 consecutive centred readings has zero variance. The next square equals 21 times the mean minus the previous 20 squares. A cosine contributes rank at most two to $M$, giving the ten-frequency lower bound. The discrete Fourier expansion on this odd period attains it.

Using only that recurrence, **468/468** later squares on trips 48–86 agree. So do all 19 lags reconstructed from that separate block per record. This is retrospective reuse of an archive with a known period. Repeated inlet orders and seeds are dependent checks. Fuel is finite.

**A conditional check invisible to all those lags.** The two bounded Level 202 words are reversals up to rotation. A square of 13 means a trip A–B–C–collector. A’s next door decides the following square. On the 21 later starts at trips 48–68, the two occurrences of 13 in each book lead to 0 at A=3 and 4 at A=76. In the first case A pays P, in the second A pays the collector. Neither reverse pair occurs. The Level 2 control at A=7 also gives 0.

Run `python3 -IBS check.py`. The replay verifies the archive digest and the payment books. The next comparison worth preserving for a detector with memory is the **ordered pair** around a marked trip. A fit to the autocorrelations alone carries no information about which outgoing answer to expect on these placements. No proper time, wave speed or excitation energy follows.
