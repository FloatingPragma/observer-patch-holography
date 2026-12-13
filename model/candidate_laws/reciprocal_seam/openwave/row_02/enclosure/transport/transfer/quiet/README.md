# A charged arrival without added radiation

**The lower at 1553752664 can arrive at 1553752691 with zero net
change in field work.** Three positive charges change sites as well.
Moving two spectators before the comparison changes the work to
−1/9 for the same delivery. These are exact predictions for booked
exchanges on copies. No free motion or absolute rest energy follows.

[Receipts](readings.json) · [Replay](measure.py) · [Placement filter](locations.py)
· [Tests](test_quiet.py) · [Work identities](Quiet.lean)

## Prepare the measured source

Use [footprint 79044661257994](../../../../catalogue_balance/README.md),
release `20261203-electric-seams-v1`, Level 202 run `level202-r7904`,
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Add 1553752000 to short addresses. The replay verifies blocks 1485 and
1486 for the [61 faces and 39 neighbours](../../../../../row_26/catalogue_source/transfer/support/leak/NOTE.md).
Each saved owner row gives short address, array index, settled load and
sharp charge in thirds. The 224 owners include 90 positive singles,
67 neutrals and 67 negative sites. Keep the sharp signs and loads.
The electric reader cannot distinguish the three colour labels.

The archive puts a lower at 664, upper at 688 and colours at **645
and 700**. On fresh copies first exchange 645 with 653 and 700 with
694. Both receiving sites were upper. These two bookings prepare
setting 00. For setting 10 first exchange 645 with vacancy 690 **before**
the two common bookings. For 01 do the same with 700 and vacancy 689.
For 11 do both. Always compare against the matching prepared copy.
Each setting places uppers at 645 and 700.

Run these 16 full exchanges in order with field propagation parked.
The [registered sibling wave](../../../../../../SPEC.md#material-repair-and-booked-measurements)
does not execute this serial programme. Access to the original pair
after primary service and the exchange schedule are supplied.

    645–690  664–688  664–667  666–667
    664–667  664–688  689–691  689–700
    689–691  688–691  664–688  664–996
    690–691  645–690  688–691  664–688

The lower originally at 664 ends at 691, which changes from +1 to −3.
664 receives an upper. Positive positions 666, 691, 996 give way to
645, 688, 700. The other negative at 999 and all owners outside those
seven sites keep their stocks. The final tags and the reverse sequence
are checked separately from the electric reports.

## What the neighbours read

Compare the delivered and idle copies on matching continuing c3
records. The two ends of each link report opposite changes. In
increasing address order the nonzero increments are

| Reading | Contacts |
|---:|---|
| +2 | 688–691 |
| +1 | 645–690, 664–667, 664–688, 664–996, 689–691, 690–691 |
| −1 | 666–667, 689–700 |

The change at 664 towards 688 stays at +1. Move a single wait from
after the programme to just after the second exchange. The same lower
arrives but this contact gives +1/3. Skip the preparation instead and
it reads +3 then +19/9. The parked intervals matter.

Let D take outward sums and C list the signed face boundaries.
The measured vector g equals Dᵀp with p = +1 at 664, −1 at 666,
689 and 690, −2 at 691 and zero elsewhere. Every touching face
closes, so Cᵀg = 0. The [static retention proof](../../../../../row_26/catalogue_source/transfer/support/static/Static.lean)
keeps this difference exactly, with no magnetic difference. A common
moving background is allowed. The reverse programme removes the entire
difference even after further free steps if both copies keep their stocks.

Use the declared balanced electric reference with outward sums equal to
the sharp charges q. The archived changes alone do not provide that
absolute reference. The pairing Eᵀg = pᵀq uses just five charge reports.
The magnetic cross term vanishes. Since gᵀg = 12, the [quadratic and
additive field prices](../../../../../row_26/catalogue_source/transfer/support/static/NOTE.md)
both give (12 + 2pᵀq)/36. In particular the positive 12/36 of the
difference alone would give the wrong price.

| Preparation | pᵀq | Change in work | Phase after 27 waits |
|---|---:|---:|---:|
| 00 | −6 | 0 | 0 |
| 10 | −7 | −1/18 | ½ |
| 01 | −7 | −1/18 | ½ |
| 11 | −8 | −1/9 | 1 |

For a separate [order comparison](../../../../../row_26/catalogue_source/transfer/support/static/beat/NOTE.md)
supply a balanced coherent choice between the **whole** programme
before or after n waits. Under the c4 electric factor the early
amplitude relative to late is z = exp(−in ΔW/3). With no path mark,
read the balanced sum, then on other copies apply −i to early before
summing. The plus probabilities are (1 + Re z)/2 and (1 + Im z)/2.
At fixed gain the first three settings predict z₁₁ = z₁₀ z₀₁ / z₀₀.
At 27 waits this predicts 0.770151 and 0.920735 for the fourth bank.
A permanent order mark gives ½ and ½. These are calculated probabilities
with an additional apparatus. A setting-dependent extra phase could
change them. Any common additive price per stock cancels.

## Why the preparation matters

Restrict the stationary difference to the 284 registered links.
Move the lower away from 664, keep every other negative site fixed
and replace at most three positive positions. Neutral labels may
rearrange. The [static basis](../../../../../row_26/catalogue_source/transfer/support/leak/NOTE.md)
has 185 independent owner gradients. Thus any possible charge change
must be a combination of those 185 columns of DDᵀ. The replay finds
an invertible row minor modulo 1000003. For integer charge changes
a real solution therefore has rational coefficients with denominators
coprime to that prime. Two modular linear combinations annihilating
the columns must vanish on every solution.

For k lost colours choose k donors from 90. The lower can go to one
of 67 neutral sites, leaving 67 possible new colour sites including
664, or to one of the k donors, leaving 68. Summing k = 0 through 3
gives **395,342,748,502** charge patterns per preparation. Comparing
the modular sums for donors and recipients rejects all of them on
the unaltered sharp preparation. For 00 only the reported change
survives. The exchanges supply the real witness. This proves the
minimum number of changed colour positions in that class. No claim
is made about the fewest bookings, wider fields or approximate returns.

From the RER root omit the Collider option for the saved input.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.quiet
d=model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/transport/transfer/quiet
export PYTHONPATH="$PWD:$PWD/../large-defect-collider"
python3 -B -W error -m "$m.measure" --collider ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_quiet"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Quiet.lean")
```
