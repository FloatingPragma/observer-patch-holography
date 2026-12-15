# Which local exchange actions predict the colour transfer?

**Only the first GH visit gives a nonzero action slope independent of the launch among linear combinations of the active prices through cut 12.** Four local comparisons that keep colour alongside the exchange sign predict the signed CD response even when the input polarizations have different spatial amplitudes. Erasing the colour makes opposite responses indistinguishable.

[Calculation](colour_action.py) · [Slopes](colour_action.json) · [Tests](test_colour_action.py) · [CD transfer](exchange_form.md) · [Two-arm settings](angular_meter.json) · [Source calibration](colour_modes.md)

## 2a · What the holders measure

Use the [same nine observers](rim_shift.md), Level 202 `level202-r3000`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. All readings are simulated follow-ups. At cut 1 supply the balanced two-arm colour launch on ABCDF with unit amplitudes a and b for polarizations 1 and 2. Here 0,1,2 name the three colours of equal charge. Prepare GH independently with [initial odd frequency](relay_entropy.md) p=1/6,1/3,1/2. Count continuing records including waits. DG8 means the DG comparison from 8 to 9. Use fresh copies ending immediately before the named contact. Keep all outcomes. Define a slope by three times the difference between the upper and lower settings. This is the exact derivative in p of each affine mean.

Let P=(I−Swap)/2. Read the odd rate and call its slope U. The [active action](../../SPEC.md#the-local-comparison) on this contact is πP/2. This follows also by differentiating the exposure of that factor in the full ordered release. Pulling the derivative back by the inverse release cancels all later operations and leaves the generator conjugated by earlier ones, in the convention i V†∂V. The internal electric phase, including waits, is common to all these equal-charge words. Its p slope vanishes. This identifies a generator response per supplied exposure without changing the exposure in the experiment.

At GH4 the odd probability is s=(p+1/3)/2 on every three-colour launch. Before DG, the reduced D input is independent of the invariant GH lottery, even if D is entangled with the other launch holders. Tracing out D after the turn gives half the original GH mixture, half the D input paired with a uniform H, and a commutator with the GH mixture. The commutator contributes zero to P because P commutes with the original mixture. The replacement term gives odd probability 1/3 for every D input, including unequal a and b.

The action slope is π/4. At p=1/3 the [binary entropy](relay_entropy.md) derivative is ln(2)/2, or 2 ln(2)/π times the action slope. Other prices vary with the launch. For the two normalized pilot launches given by the conjugate rows of W in the [transfer calculation](exchange_form.py), U at GI5 is 1/32 versus 1/8, and at GH9 it is 1/128 versus −1/16. Both launches keep the GH4 reading fixed at each p.

## A different marker changes the calibration

For the separate [tag 4 and 5 trials](../row_27/visit_clock.md) the matched **unmarked** s identifies p. To obtain the actual marked GH4 exchange price use the marker frequencies d at D3 and g at G4. The marked odd probability is

    (1−d)s + (d−g)p + g/2.

If the marker misses D it has not met G or H. For the part reaching D, the reflected part keeps the initial GH reading. The transmitted part at G has zero overlap with its GH swap, which moves the marker to H with the compensating electric change. The three cases do not interfere in this particular comparison because the marker locations outside GH differ. The transmission rate at DG depends on charge and field and is independent of p.

At p=1/3 the result is 1/3+g/6. On the central launch this gives .34419146 for tag 4 and .34410397 for tag 5, with slopes .50005881 and .50049573 per unit p. The two initial fluxes per tag agree. The [test](test_colour_action.py) checks the actual whole-exchange sign at GH4 including the marker hop. Neither marked value is the unmarked entropy reference.

## Four local colour comparisons

Put ±=(1±2)/√2 in ket notation. Score each holder +1, −1, 0 in the +,−,0 basis and sum the two endpoints to obtain J. It commutes with P. Call the slope of the joint mean PJ **V**. This weights the local exchange action by the observed colour after subtracting the common electric term. A product of separate mean values would discard the correlation.

Five pairs of matched local bases suffice. On both holders record the names 0,+,−. For each q=+,−, measure in two more common bases that mix 0 and q with relative phase 1 or i. Score the two superpositions ±1 and the unused name zero. Call the two observables X and Y. The odd projector on 0 and q has expectation

    [Pr(0,q) + Pr(q,0)]/2 − [mean(X⊗X) + mean(Y⊗Y)]/4.

Subtract the value at q=− from that at q=+. This is PJ, since the other odd direction has J=0. The exact test verifies the identity on arbitrary two-colour-register inputs. It needs no joint gate for detection.

The predicted derivative of the pooled signed means of C and D at 12 is

    (1455/418) V_GI5 + (1191/209) V_DG8 + (2676/209) V_GH9 − (180/209) V_GI10.

| Launch | Prediction | CD derivative | Using ordinary prices as for parallel arms |
|---|---:|---:|---:|
| Same signal on both polarizations | −.04981436 | −.04981436 | −.04981436 |
| Angular setting | +.03481425 | +.03481425 | −.04932233 |
| Reverse the second polarization | −.03481425 | −.03481425 | −.04932233 |

Here the first signal is the angular setting's a. The reversal b→−b preserves every ordinary action mean and flips the signed CD reading. It changes the preparation relative to fixed detectors. It gives no inference of reversed physical curvature. With each reconstructed PJ mean accurate within ε, the forecast error is below 138ε. Allow another 12ε for the two observed CD means at each endpoint. At ε=.0001 the two signs separate. No achieved precision is assumed.

## Why the coefficients work

Calculate the two local moments first on a single signal colour. On GH the initial density is [(1+p)I+(1−3p)Swap]/12. Propagate the launch columns by the actual contacts to each reading and project the pair onto odd. For U sum the squared amplitudes. For V score them by the number of colour 1 minus colour 2 on this pair. Differentiate the GH weights. This gives two Hermitian matrices M and N on the five launch amplitudes for each visit.

For a general balanced launch the predicted slopes are

    U = (a†M a+b†M b)/2,       V = Re(b†N a).

For the second identity rotate to the +,− basis. The GH mixture is invariant and the two signal amplitudes become (a+b)/2 and (a−b)/2. Global colour counts separate the branches for a diagonal colour question. Interchanging + and − reverses the sign. Subtracting the two quadratic forms gives the stated cross term. The [independent checks](test_colour_action.py) instead propagate both unrotated arms and evaluate both endpoints on the odd branch.

The exact calculation gives the following real linear spans.

* Through GI10, only GH4, GI5, DG8, GH9 and GI10 have nonzero M. They span precisely the five forms cI+W†DW for arbitrary 2×2 Hermitian D. GH4 alone gives I/2. CD11 adds an independent direction.
* Through GI10, the four N of the displayed prediction span exactly W†DW. CD11 again adds an independent direction.

These statements follow by direct compression using WW†=I and rational elimination of the real and imaginary entries. The CD slope matrix is −W†LOSS W. Its unique expansion in the N gives the four coefficients above. In the ordinary M the coefficients in contact order are

    1/224, 913/1176, 274/147, 626/147, −32/49, 0.

This last expansion applies to the signed transfer for a=b. Both expansions require opposite signs. Thus even for parallel launches no nonnegative sum of active exposure slopes reproduces the CD derivative up to a common nonzero factor for all launches. Terms with zero slope cannot change that result. The uniqueness is for fixed real linear combinations on these visits only.

**2b · Scope.** The first GH exchange is a local action calibration of the specified parity entropy. The later colour readings test transfer of that preparation. No proper duration, volume or stress normalization follows from assigning the contacts to a spatial region. The slope of a coloured action correlation differs from the action slope that a lapse variation would require.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.colour_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_colour_action"
~~~
