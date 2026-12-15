# Can first-return times supply an ordered four-coordinate comparison?

**Four successive return times give four independent readings. They do not give four equally spaced proper times in the proposed interval.** A fitted positive gain can mimic a constant logarithmic clock step through four readings. The fifth excludes every fixed positive linear gain, even with a free constant offset. These are statements about first-return frequencies on one instrument.

[Calculation](event_order.py) · [Receipt](event_order.json) · [Interval checks](test_event_order.py) · [Full histories](return_gain.md) · [Material frame](../row_26/action_frame.md)

## 2a · The clock labels alone

Use Level 202 group 4077605815, radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The six offsets in order are 1359201938, 1359201939, 1359201950, 1359203431, 1359201945 and 1359203430. These are simulated follow-ups with supplied launches and matched receipts. Test incoming fields 0 and −1 in separate panels. As in the [monitored return](return_gain.md), after each AB sweep every home records whether it carries a lower, preserving coherence inside that flag. Matchings are 02,45 then 01,24,35.

At the first return to the launch lower pattern 50, homes 0 and 2 compare the odd sign. Bin by continuing local write 2j from release, including waits, before sign readout. Count the joint answer per launch. A shared trigger or preset stops on fresh copies with records sorted afterwards suffice. Include misses. Keep monitoring all six flags but discard their intermediate values from the estimator. Omitting the measurements would change it.

For a history h ending here the [tree calculation](return_gain.md) gives a scalar times a unitary preserving the uniform slot and rotating its complement Q. On Q the odd effect Eₕ is the history probability times a rank-one projector. Its coordinates x=(tr E,tr σE) satisfy x₀=|**x**|>0, i.e. they are future null in the determinant form. The histories (50), (13,50), (26,42,50), (26,42,42,50) give four such vectors at **different** clock labels, with determinant 27/16 after dividing each by its own positive probability. They are mutually exclusive alternatives. No single flight reports all four.

Let Eⱼ sum the odd effects first returning at j, and Cⱼ=Σᵢ₌₁…ⱼ Eᵢ. Then Cⱼ−Cᵢ is positive for j>i, so every launch assigns it nonnegative probability. Conversely the Q pilots in all directions separate positive from indefinite differences. For K=(mI+r·σ)/2 the reading is (mx₀+r·**x**)/2. No normalization by return probability enters this order.

* Home 0 reconstructs x of each Eⱼ from odd rates a₀ on I/2 and aᵢ on (I+σᵢ)/2 on Q. Then x₀=2a₀ and xᵢ=2(aᵢ−a₀).
* On independent launches home 2 uses **even** rates on I/2 and (I−σᵢ)/2. On Q the even effect is x₀I−Eⱼ. The identical inverse works. Both stations need the six-flag match and the joint sign. This checks agreement of two preparations and detectors, without granting either station a local account of every flag.

Both recover the same first four rows. Their least singular values exceed .00117 in either field. Conversely four time-bin rates from an unknown launch recover K. The uniform slot is invisible to the odd test. The [receipt](event_order.json) checks the fifth rate and predicts the [independent conserved action](../row_26/member_duration.md) on unmonitored copies for seven preparations and the uniform control. Weights solving Σ wⱼEⱼ=P for that calibrated action have absolute sum below 22. At fixed weights rate uncertainty ε costs at most 22ε in the prediction, excluding calibration of P and the weights. The twins with the same ten conserved contact responses differ by more than .0128 in the **second** time bin in each field.

## 2b · Test the proposed elapsed intervals

Define ℓ(x)=√(x₀²−|**x**|²). These are lengths in the comparison coordinates. Two more continuing writes separate each adjacent choice of stop.

| Field | ℓ(E₁) | ℓ(E₂) | ℓ(E₃) | ℓ(E₄) | ℓ(C₄−C₁) |
|---|---:|---:|---:|---:|---:|
| 0 | 0 | .033120 | .034289 | .035714 | .110880 |
| −1 | 0 | .033165 | .034306 | .035726 | .110948 |

The first increment is exactly null. The next three are timelike, unequal and their sum of lengths falls short of the endpoint length by over .007. Endpoint length cannot simply be added as clock duration. Even ignoring the first step, **C₁ through C₄ cannot lie on one geodesic** of any [affine-gain metric](affine_patch.md) g=η/A² in these coordinates. For affine A, the geodesic equation makes acceleration a combination of the tangent and the constant η-gradient of A. Reparameterization only adds another tangent term. Displacements therefore lie in a plane, while E₂,E₃,E₄ are independent. This leaves accelerated curves open.

A separate hypothesis identifies equal write intervals with equal changes of log gain, as on a comoving line of a flat de Sitter slicing. Take Aⱼ=b+x₀(Cⱼ)+v·**x**(Cⱼ)>0 with |v|≤1. This allows every nonzero positive linear comparison after common rescaling, plus any fixed offset b. With b=0 and v=0 the first three log steps in field 0 are .3622, .2120, .1561. Fitting v separately in each panel gives a positive gain with ratio 1.5 for all three steps. Its fourth ratio is below 1.396.

There is no better fit exact at **all five** labels. A common ratio q>0 requires

    A₅−4A₄+6A₃−4A₂+A₁ = A₁(q−1)⁴ ≥ 0.

But the corresponding vector W=x(E₅−3E₄+3E₃−E₂) has W₀+|**W**| below −.001 in both fields. The offset cancels. This is a direct test without choosing a growth rate or time direction. The sign survives a common mixture of the field panels. Time-dependent reweighting, another clock and different measurement protocols remain open.

## Does a second pair see the same difference?

At known field use the [24 gain](pair_chart.md) at write five. On new launches put Cⱼ on Q and fill the remaining probability 1−tr Cⱼ with the uniform placement. This is a supplied conversion from effect to preparation. With T the 24 click effect compressed to Q, the predicted rate is tr(T Cⱼ)=k·x(Cⱼ), where k=x(T)/2. The four log steps are .3825, .2233, .1586, .1206 at field 0 and .3887, .2255, .1586, .1194 at −1. This directly tests the [proposed gain](../row_26/two_tails.md) on that choice of clock labels. No signal is routed from one experiment into the other.

Now hide the field, with equal priors and launch correlations allowed. Stack the nine rows [x(Eⱼ,₀),x(Eⱼ,₋)]/2 on the two field contributions. The least singular value is only 8.97×10⁻⁸. For the two offset vectors d_f in the [receipt](event_order.json), use **prior-weighted** launch coordinates (.25,0,0,0) ± d_f, placing the remaining .5−m_f on the uniform slot in each panel. The offsets were chosen in the kernel of the first seven rows and rounded. These are physical preparation choices with m_f−|r_f|>.0099. Each odd time-bin rate through write 18 changes by less than 10⁻⁷. So does each even rate because the total at every age depends only on the priors. This is a precision limitation.

On the same two launches, omitting all monitoring, pair 24 at write five gives .03038303 versus .02921672. The conserved action excesses are .17052261 versus .16889929 radians per matched record. Thus errors below .0005 per rate suffice for **this** 24 test where 10⁻⁶ per monitored bin cannot guarantee distinction. Full flag histories or other readouts could also distinguish these preparations.

## Why a signed material reconstruction is necessary

Every time bin satisfies xᵧ ≤ .1(x₀−x_z). The conserved action P violates this half-space by more than .0037. This excludes **any nonnegative scoring of age and sign alone** that would reproduce its excess on all launches. The uniform control gives zero excess and positive probability to every possible even age and finite timeout. Only odd rates can contribute. Retaining the intermediate histories can change that result.

For the all-age bound the immediate ray gives equality. At ages 2…9 the inequality has slack over .001. Pull the terminal odd projector back by one sweep, restricting to each of the 19 nonreturn masks. Repeat nine times, discarding all intermediate matches. At this depth each of the 19 effects on its two difference modes has x₀>.026 and |**x**|<.058 x₀. Each further step sums unitary conjugations with nonnegative scalar weights, preserving that bound, including on the launch mask. Thus all later increments obey the required half-space. The [test](test_event_order.py) uses complex interval matrix exponentials at 140-bit precision on the 60 words to verify the finite inequalities. The tail conclusion is structural and requires no indefinite hardware journal.

**Precision and scope.** Absolute error ε=10⁻⁶ per pilot time-bin probability gives at most 2ε error in x₀ and 4ε in each spatial component. The first four rows have operator error below 15ε. The fourth-difference ceiling moves by at most 8(2+4√3)ε < .000072. These are requirements including all sources of error, with no trial-count claim. The order is an order of nested alternatives in preparations of one experiment. Its four coordinates give neither four spacetime events on a single history nor an independently measured cosmic scale factor, curvature, clock calibration or horizon.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -W error -m "$m.event_order"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_event_order"
~~~
