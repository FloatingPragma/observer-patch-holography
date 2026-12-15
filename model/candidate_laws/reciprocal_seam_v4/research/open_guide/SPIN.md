# Does the same charge exhibit the predicted exchange contrast?

## One fork and two copies of the short guide

The signed [chart comparison](../source_motion/crossing.py) prepares
a two-dimensional subspace from a filtered lower and a transverse
turn. Its three half-turn actions multiplied by i square to identity
and anticommute in pairs. All 120 signed lifts preserve this plane
to within 10⁻⁹. A full turn acts by −I. These operations are
supplied spatial comparisons. Their implementation as two physical
routes for one lower is an additional apparatus choice.

Use the two projections as two identical [guides](GUIDE.md) with
two A receivers each. Both B pairs start full. The two sources
feed a single relay and fork R. Each accepted source has its
own outlet with account ten. The common relay edge has account
37 for two successive transfers. Each rail uses accounts
(37,37,82,37) throughout, including blank trials. The [wire
check](wires.py) covers all 50 words and 98 moves per rail. It
keeps the same discharge rule for either number of offers.

R first loads the far input through the first home of either
rail. Three adjacent home exchanges move it to the last home
and restore B. R loads the near input at the first home. The
[replay](exchange.py) keeps the signs of occupied crossings,
including the crossing between rail blocks in the chosen order.
The backbone is a tree. For a fixed pair of admitted inputs
the final charge records determine the electric and reserve
copies without a separate label for which source used which
rail. Keeping such a label changes the result.

The near input is the equal superposition α of the two projections.
The far input is β, the image of α under one of the signed lifts.
The chart preparation succeeds with probability 1/30 and the
first projection with conditional probability 1/4. The paid lower
occurs in half the repairs. The angular trials condition on the
chosen apparatus and successful inputs. Both refused repairs
and the filter losses are included in the preparation records.
There is no physical event rate inferred from these counts.

## What do the B receivers compare?

After seven exposures, add the two B home occupations and the
two B tip occupations separately. Multiply the sums. Each trial
gives 0, 1, 2 or 4. From the mean on both inputs subtract each
single-input mean and add the blank. This removes all terms
involving only the occupied background or one added column.
The remaining two-particle term is the sum of squared two-port
minors, by expanding the occupied exterior product.

Let h₀,t₀ and h₁,t₁ be the amplitudes from the near and far homes
to the B home and tip. Reflection of the two A endpoints changes
the sign of both B amplitudes. Thus h₁ = −h₀ and t₁ = −t₀. For
rail indices r,s the minor is

    h₀ t₁ αᵣ βₛ − h₁ t₀ βᵣ αₛ.

Summing its squared magnitude gives

    (|h₀|² |t₁|² + |h₁|² |t₀|²) (1 − |α†β|²).

This is a test of a specified exchange operation. Count seven
was selected for contrast on aligned, single-rail trials. The
[angular forecast](spin_plan.py) uses measured single-source
increments on one rail for the first factor and the calibrated
chart action for the second. The replay propagates complete words
on both rails without using those probabilities.

Each bank uses 32 million simulated trials. Bound the 12
single-source rates at family risk .01 as in the
[occupation test](READINGS.md). Double the rate error for each
increment and use monotonicity of the positive products. For
the four independent product means the squared outcome ranges
sum to 64. Use radius √(32 log(480/.01)/n) plus 10⁻⁸ across the
240 contrasts, with an additional .01 family risk.

| Field | Predicted orthogonal contrast | Aligned observation | With a permanent route copy, exact | Unsigned aligned, exact |
| --- | ---: | ---: | ---: | ---: |
| 0 | .01656 to .01748 | .000232 ± .003284 | .008499 | .187935 |
| −1 | .01813 to .01900 | −.000195 ± .003284 | .009288 | .183885 |

All 240 intervals overlap their predictions. Copying the far route
makes the contrast independent of angle. Dropping the occupied signs
keeps the alphabet and addresses and changes both aligned readings.
The observed contrast is a difference of means. A negative estimate
near zero is admissible.

The product reading depends only on squared overlap, so opposite
lifts remain tied. On a single guide R also inserts the full turn
on the admitted arm of the [storage comparison](return_clock.py).
The supplied action restricts to −1 on the chosen projection
and swaps the two opposite outputs. The largest change exceeds
.24 at either field. These tests use an imposed frame, coherent
fork and exchange rule. They establish neither an endogenous
rotation of the frame nor the spin-statistics connection for an
isolated physical electron.
