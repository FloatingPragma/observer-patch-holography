# What phase should be observed with the surface pulse?

Use the [reserved settings](PLAN.md), the [reader](read.py)
and the pulse alone on the registered faces. The seam
means over three writes, before any charged readout,
give these field phases in radians.

| Field writes | Addition | Withdrawal | Joint |
| ---: | ---: | ---: | ---: |
| 1 | −.125000 | −.166667 | −.291667 |
| 2 | −.162037 | −.203704 | −.347222 |
| 3 | −.090021 | −.087191 | −.128858 |

These are half the signed phase setting times the
linear combination of the two electric changes. Both
homes should recover the same field table within their
gain and mean resolution. Using the [earlier store
comparison](../WORK.md), the uncorrected phase estimates
are −.235996 and −.277663 on the training stops. Before
any combined trial, reserve the following centres within
.000030 radians on each side.

| Charge | Counts | Writes | Phase |
| --- | ---: | ---: | ---: |
| Addition | 23 | 3 | −.728249 |
| Withdrawal | 23 | 3 | −.725420 |
| Both | 11 | 2 | −.957702 |
| Both | 11 | 3 | −.739338 |

The new count inversion must also cover the held
records with its own propagated radii. Independent
field copies miss the last two joint phases by about
.01852 and .04835 radians. The comparison presumes
the declared charge and phase signs and the same
electric calibration through the handoff.
