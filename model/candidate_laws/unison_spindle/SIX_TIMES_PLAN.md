# Can the measured timing of a return forecast another return?

Follow-up to [the six-station plan](SIX_PLAN.md). We have seen the area and
one-write tests. The aggregate through write 64 favoured the full response
over removal. Removing L2-113093 erased the advantage. Neither timing
comparison separated a one-write shift at unknown gain. This follow-up
uses the same archives to check timing directly. It is exploratory.

**2a.** Use all three calibration and four check histories with 64 active
writes. For each ordered pair compare the same source's actual signed
meter after the partner's write 32 with the calibrated prediction that
removes the launch contribution there. Use the same unit axis and same
separation of meters as before. In each direction keep two moments of
the signed observations over the next 32 writes. Use their ratio to time
the centroid if it is resolved. Check each proposed time by testing its
linear contrast at any gain. Record the full theoretical time window
where a denominator is unresolved and the contrast cannot narrow it.

**2b.** Calibrate an affine relation between response centroid and
angular separation on the fourteen other links of the original runs.
Keep the same fourteen links to locate the stations in each check
history, using only their two-way return measurements. Try a plane and
three coordinates, allowing for a different response strength on every
link. Predict the held time in both directions. Check the fixed angular
surface and a common centroid fitted on the training data. A centroid
in a finite measurement window is an observable. Its identification
with travel time would require another calibration.
