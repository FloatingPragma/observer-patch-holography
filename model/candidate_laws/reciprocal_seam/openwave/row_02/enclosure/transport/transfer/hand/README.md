# Can the booked hand price a parked single?

**The receiver could detect a difference between two holders' rates. The
registered hand gives no such difference.** Both alternatives send exactly
the same charged lead. The extra load that changes holders is a neutral
upper. A uniform price per load remains invisible.

[Receipt](readings.json) · [Calculation](measure.py) · [Controls](test_hand.py)
· [Common exposure proof](../../../../coherent_reference/README.md)

## Which readings are in the archive?

Use [footprint 79044661257994](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044661257994),
release `20261203-electric-seams-v1`, run `level202-r7904`, block 1486,
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Add 1553752000 to every short address. A = 664 sends to B = 667.
H = 688 is the protected birth partner. The [terminal Z comparison](../../../../catalogue_balance/TERMINAL.md)
gives lower at A and upper at H on both returns, chart 30 and trial 75.
The separate spatial hand records 98 and 182 increments of π/6, with
four zero click bits. A missing exposure is coded 65535. In the separate
sharp preparation B starts vacant and C = 968 is a single of charge zero,
which selects the upper U on that copy only.

## A proposed comparison on fresh copies

Prepare U at C and vacancy V at B. Supply a balanced coherent control.
Leave these stocks alone in arm 0. In arm 1 exchange each successive pair
along 968–1016–996–999–998–665–667, then retrace the first five contacts
in reverse order. These eleven full exchanges transpose C and B and
restore every relay. The route avoids A and H. **It needs separate
staging.** The [exclusive booking](../../../../../../coupled/coupled_run.cpp#L175-L247)
already uses 996–999. Freeze A's settings and serialize these extra
exchanges on a fresh copy outside the reservation wave. The coherent
control and erasure of any route marks are supplied. The [c1 reader](../../../../../../SPEC.md#declared-construction)
alone does not implement this experiment.

Exchange A and B in both arms. While B holds the same source, A and C
hold (V,U) or (U,V). Apply the common chart, trial and optional chart
inverse at B. Return by exchanging A and B again, then undo the extra
staging in arm 1. Park field evolution during exchanges and port turns.
Keep the same delays in both arms. Any trial apparatus must return the
same records for the same complete output in either arm.

Each exchange writes the left holder's charge change to the oriented link.
On the staging path every net write vanishes because U and V have equal
charge. Only U among the five single labels passes this parked-field
check. The A–B writes, every intervening common free field step and
the final flux for each output agree between arms. The test propagates
nine steps on the three local hexagons with a nonzero common incident
field. In the quantum comparison the equal net translations on each
parked segment act identically on any common field input. The calculation
retains both birth locations, both coins and each returned charge sector.
All 157 trials in each of the two return settings give unit arm overlap.
For incoming lower, the probability of a flip on trial 75 is
(5 − √5)/8 raw and zero corrected. The common trial can change the
returned sign while supplying no relative phase.

## What would the receiver resolve?

The probabilities below are predictions. Read the control in the balanced
sum, first directly (X), then with −i on arm 1 (Y). Write
`z = (2X − 1) + i(2Y − 1)`. A lasting route mark gives X = Y = ½.
As a sensitivity check apply an **extra** trial 75 on A while parked,
acting as identity on V. Its two antipodal turns give exp(−iπ/6) on U.
The receiver gets (0.933013, 0.25). Pulse C instead and Y becomes 0.75.
Pulse both and the reading returns to (1, ½).

* **Programmed pulses.** Subtract the two gateway exchanges, twelve
  increments in total, from 98 and 182. The stock is fully parked for
  86 and 170 increments. Raw idle trial 0 gives 84 on another copy.
  Suppose an extra relative phase rate β per pulse increment couples U
  above V to this hand. Then `z_h = exp(iφ − ih(β_A − β_C))` with a fixed
  preparation phase φ. Recover the rate difference modulo π from
  `−arg(z_86/z_84)/2` and predict `z_170/z_86 = (z_86/z_84)^42`.
  Inserting 1/36 at A alone predicts a held phase of −7/3 radians.
  Inserting 1/36 at both gives the same readings as zero. The registered
  hand has no parked-stock coupling. A command-dependent reference phase
  could imitate one.
* **Stationary evolution.** Separately insert n = 0, 1 or 9 common
  [c3 waits](../README.md) after the outbound exchange, before the turns.
  For additive stationary prices M of U above V in the declared action
  units, `z_n/z_0 = exp(−in(M_A − M_C)/3)`. The one-wait phase identifies
  the difference modulo 6π and predicts the ninth power at nine waits.
  Inserting 1/12 at A alone gives phase −1/4 and Y = 0.376298 at nine
  waits with zero preparation phase. Equal prices cancel. The lower
  occupies B in both alternatives whenever it is selected. Its price
  cancels even if it differs from the upper's.

No conversion of hand increments into [elapsed record time](../../../../../../CLOCKS.md)
is assumed. The test leaves the absolute material work and OW-02 open.

## Replay from the RER root

The first command checks the mounted archive, Collider index and WebAssembly
columns. Omit the Collider path to use the saved archive readings.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.hand
python3 -B -W error -m "$m.measure" ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_hand"
```
