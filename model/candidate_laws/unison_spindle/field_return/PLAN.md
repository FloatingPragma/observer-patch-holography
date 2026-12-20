# From the distant survey back to the sending contacts

The [reserved sample](PANEL.md) of Unison Spindle and Loom
is in generation. This plan precedes access to its readings.
Earlier Level 2 records informed the choices of sources,
predictors, windows, contrasts and detectors. The final law
has not been found.

## 1 · What is changed?

Take the 91 sending contacts S from the [three-step layout](../field_forecast/SIGNS_PLAN.md).
Call their 48 endpoints X. Use all 42 corners at minimum
distance two from X and all 22 at distance three as the two
receiving groups. Distance counts steps on the corner graph.
For each set of corners collect the complete circuits.
The closest contact of a complete circuit can lie one step
closer to X. Count that distance too.

Reverse at once all the S opening signs with even total at
the first appointment. Keep their magnitudes, relative signs
and all other comparisons fixed. Verify the transactions in
both legal orders. Use the sign at the first eligible contact
in address order as the concealed bit. Both orientations are
equally likely given the disclosed settings and the transfers.
Require at least one such contact. Report any exclusions.

## 2a · Which readings carry the bit?

Use the four real components of the loop traces. Separately,
project electric reports at contacts onto the complete
oriented circuits. If C lists the signed circuits as rows,
use the rows of L⁻¹ C where L Lᵀ = C Cᵀ is the Cholesky
factorization on that group. The resulting components have
unit spatial noise covariance before the detector variance.
Any difference of arbitrary scalar values at homes cancels.
Remove time means per component before taking inner products
to cancel each fixed detector offset.

Use all starts with at least twelve active reports. Use
indices 0 through 10. Only the opening survey and the first
transactions enter the forecast. At every later appointment
in either forecast, route the expected incoming loads through
the ordinary appointment order. Give each end half the sum
and predict the transfer to the lower end by subtracting
its expected incoming load. This is the conditional mean of
the gain at fixed placement in the continued repair process.
Do not pass the stopping decision to this predictor. Passing
the mean gains through the nonlinear field equations is a
choice of forecast. The observed data use every actual
transaction through settlement.

Compute two predicted series, one per orientation, with the
[calibrated field reader](../../unison_loom/reader.py).
Compare each actual series with their midpoint. Take the
inner product with the half difference pointing towards the
recorded orientation. A positive value is a correct vote.
Use one vote per settlement. Count ties as failures.
Score these four instruments separately at each separation.

* The loop readings.
* The electric closes.
* The following opening averages.
* The mean of the last two.

For each instrument also take the first index at which the
norm of the uncentred half difference attains its maximum.
Use that direction at index d−2, before a response can reach
a contact in the group. Subtract the midpoint at d−2.
Test the early controls two-sided, omitting exact ties only
there. Use fair binomial tails. The primary detection needs
the loop and combined electric votes and no corresponding
early rejection. Retain the two separate electric votes.
The following opening includes index 11. No openings after
index zero enter the forecasts.

## Does the partner affect later reports at X?

Here use the signed transfers, as in the
[single-transfer survey](https://github.com/muellerberndt/universes/blob/888ca764722ebf59cbc33bac4d163d953e33c646/SINGLE.md).
Use every eligible start with at least 25 active reports.
Keep the first 24, plus the next opening for the final
electric measurement. Every counterfactual below changes
only a prediction. It supplies no additional observed data.

For each receiving group take the conditional prediction g
of (2 Im A − 3 Im B)/5 from the two loop traces and g′ for
the reversed opening. For circuit sizes m the sensitive part
of the electric kick on the contacts is

    k_t = −2 Cᵀ diag(1/m) (g_t − g′_t)/2.

Use these kicks from the two original predictions at **all**
indices. Predict the sender's readings starting from the
actual orientation, subtracting k_t at each update. For
another prediction also restore k_{t−1}, using zero at the
start. Evolve the changed response to these prescribed
corrections by the full nonlinear update. Neither requires
choosing a reflection time by hand. Check zero divergence
of each correction. Before index 2d the loops at X cannot
change. Before 2d−1 the closes around X cannot change.

At each d compare the four loop components and separately
the projected electric mean of close and following opening.
Use the receiving circuits for the outward comparison and
the X circuits for the return. In each comparison let p be
the conditional prediction and n be the midpoint between
orientations for the outward test or the prediction with
the kick removed for the return.

1. With time means removed, project p off n, also removing
   the delayed prediction in the return test. Use separate
   coefficients for every start. Use the residual w to
   test a positive sum of w times the measurements y and a
   two-sided check of the sum of w times y−p. Under the
   corresponding null, divide each sum by the detector
   standard deviation times the pooled norm of w. Test
   against a standard normal. A rejection of the nominal
   check suspends the interpretation. An unresolved
   direction gives no result. This comparison permits an
   arbitrary linear combination of the supplied alternatives
   per start, in addition to the detector offsets.
2. Take adjacent differences to remove fixed offsets. For
   t from 1 through 23 let a_t be the increment of p−n.
   At each t take the sum of a_t times the increment of
   y−n across starts and components. Call it q_t. Test
   a positive sum of q. Invert the two-sided normal test
   of Σ(t−b)q_t with mean zero to get a confidence set for
   the centroid b, with no specified response gain.
   Retain unbounded sets. Use the original detector errors
   exactly once with the full coefficient from all the
   adjacent differences. Repeat through t=19 on the very
   same starts. Require disjoint ordered sets for a timing
   difference. Test each instrument separately.
3. For each conditional p use the squared error on the
   uncentred component readings divided by the instrument
   variance. Check both tails of the chi-square law with
   one degree per independent scalar. Use variance 3 for
   each loop component and 3/2 for each combined electric
   component. Condition on opening differences and the
   transaction history. The opening average is independent
   of its difference in the calibrated error law.

## What do the clocks at those stations say?

Select stations by the home triangles touching X, the outer
group or the inner group, in that priority order. Report
their addresses. Use the same starts and first 24 reports
as the return comparison. Use the [rate test](../field_forecast/CLOCK_PLAN.md)
on the active hands at each station set and law. Require
a measured previous reset and retain reset ages from one
through ten. Include every such sign. Keep a separate
constant multiplier per station set and law in [0,2].
Test rates against the learned reference with threshold
log 4000, as in that test. Use the sender multiplier to
express the return centroid also in equivalent counts of
its calibrated reference turn. The first active report
is the origin for the corresponding local reading.

## Allowance and scope

Allow 0.0005 per field test. The 16 vote tests and eight
conditional comparisons at seven tests each cost at most
0.036. The six hand covers at 0.00025 each bring the total
to 0.0375. Count each field once. Repeating a detector
reading in different comparisons adds no replication.

**2b · Consensus universe.** Homes 0 and 319 compare the
delivered histories and the same events at the named
stations. A centroid times a response within its observation
window. A dependence on the end of the window, the supplied
propagator or the detector would prevent assigning it to
an independent travel time. A measured return through a
calibrated interaction need not give a commanded reply,
a physical distance, an extra dimension or gravity.
