# Can an ordinary v4 contact supply a rest clock and a moving charge?

**A parked lower, a work meter and three moving receivers give the
same rest reading on a prepared array.** The charged release is the
[ordinary v4 contact](../../SPEC.md). A second cable and neutral
references supply its inverse phase. The [earlier construction](../opposed_tips/README.md)
changed the charged contact and gave a different price.

| Initial fields | Work above storage | Phase of addition | From moving arrivals |
| --- | ---: | ---: | ---: |
| 0, −3 | .040413 to .040756 | .040562198 to .040562201 | .040562190 to .040562211 |
| −1, −2 | .013702 to .013816 | .013766092 to .013766095 | .013766066 to .013766126 |

These are rounded model intervals. One unit of contact price is
six v4 work units. One visit advances the rest phase once and
requires several bookings. The [count and clock rules](MOTION.md)
give the coverage and timing assumptions.

**When A moves the same lower to B's differently biased contact,**
the change in endpoint work equals the change in electric work.
The [transfer test](TRANSFER.md) predicts B's tip readings in both
directions. The received lower carries at least .000421 phase units
above a fresh preparation at B in the two crossed comparisons.
A common cost on all seats including storage is invisible here.

**Inertia distinguishes this sequence from a continuous release.**
The neutral launch moves one receiver per visit. In those units
the inverse curvature of the moving line is tan m for rest angle m.
At zero bias that gives .04058446. The separate rest clock gives
.04056220. An electric impulse resolves the discrepancy directly.
The [sequence comparison](ORDER.md) reduces this timing error and
finds additional low modes. No finite word of the tested form gives
exact agreement over an interval of rest prices.

## Which records survive?

* **1 · Substrate.** The [two cables](CABLE.md) retain the original
  charge changes and both electric copies. The extra neutral flags
  restore the required phase on a double occupation. All 72 allowed
  incoming and outgoing word pairs return their routing links at
  each bias. A controlled fork supplies the occupied exchange sign.
* **2a · Observer measurements.** A and B book deliveries and count
  refusals. C compares a single addition and a single withdrawal
  with storage. D₀ through D₂ count terminal reports for the filled
  array and with one extra lower. A Fourier launch predicts 96
  local detector rates at four waits. All pass the count test.
  The calibrated five-input comparison retains all 904320
  [booked detector probabilities](../../GAUGE.md).
* **2b · Shared records.** The parties agree on each preparation,
  cable orientation, signed terminal field change, completed visit
  and final receiver. A momentum label is a phase increment between
  named receivers. The sequence orders the intervening operations.
  The three-receiver row supplies neither a metre nor a common
  laboratory time.

## Limits

The price is relative to an assigned parking reference and varies
with the field preparation. The spatial address, phase control,
reversible routing and filled array are supplied. The detector
comparison tests the positive sign's isolated delivery including
the held labels. It does not show that an uncommanded v4 tree
implements the array or that the array preserves every v4
prediction. The identity of a laboratory electron and its mass
remain open. No registered score or OpenWave result changes.

## Reproduce the comparison

Use the repository's model dependencies and run from its root.

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.native_pairs
python -m pytest --pyargs model.candidate_laws.reciprocal_seam_v4.research.native_pairs
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/native_pairs/Reading.lean
```

The [replay](__main__.py) emits the simulated counts, seeds,
controls and failed comparisons. The [Lean identities](Reading.lean)
cover the scalar steps. The operator and timing arguments appear
with their experiments.
