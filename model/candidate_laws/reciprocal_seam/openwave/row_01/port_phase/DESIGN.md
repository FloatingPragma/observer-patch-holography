# Does a whole turn in the port records fix the electric unit?

**Retrospective test.** Before writing this replay we saw phase sums
of seven and one turns in the earlier [return probabilities](../order_stabilizer/readings.json).
We also saw that changing the electric shares left the untilted
probabilities unchanged. This analysis checks those observations,
including the choice of triangles and the sign of the inferred phase.
It is a test of a proposed identification on known data.

[OW-01](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L101)
requires integer electric charge and an impossible equal split.
[Issue 783](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690)
permits any route to the reading. A phase index needs an independent
connection to the transferred charge before it can answer that test.

* Keep the [same three owners](../order_stabilizer/DESIGN.md) on
  `20261203-electric-seams-v1`, Level 202 radius 3,000. We checked the
  mounted run manifest against SHA-256
  `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
  The [release manifest](../../../runs/manifest.json) is
  `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.
  The [quiet witness cases](https://ldc.floatingpragma.ai/catalogue.html#witness)
  use a different cut and a sharp location test. They supply no phase
  or product label for this contact.
* Retain both partner reports, both coins, the original input and
  the preliminary port-2 turn. Infer the complex overlaps from all
  24 × 24 signed return probabilities on each panel. Use the direct
  weak matrices only to check the reconstruction. A failed sign,
  vanishing reference overlap or inconsistent closure rejects the inference.
* Compare the thirty actual cell edges with the thirty pairs having
  squared weak overlap above ½. Retain every triangle and orient each
  surface consistently. Reverse the orientations as a sign control.
  Erase interference by copying the route and require the decoder to
  reject the record.
* Hold the parent at −3 raw units. Change the two shares from 0 and 1
  to ¼ and ¾ or two halves, with opposite return shifts. Compare the
  signed material probabilities and the separately exposed link.
  Use the earlier one-radian setting. A material index common to
  different sharp transfers cannot uniquely determine either transfer.
  The calibrated electrical assignment is a declared part of this law.
