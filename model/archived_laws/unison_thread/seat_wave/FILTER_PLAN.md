# Can earlier electric readings control the accumulating loop error?

All six [reserved histories](FORECAST_PLAN.md) gave higher raw
error for the full measured sum than for the zero forecast.
The longest two excluded every stable common frequency in the
five-component band. A prediction needs to stay useful when
the detector errors do not cancel.

**1 · 2a · 2b.** Keep Thread, the weighted five-component
instrument, the completion and receiver checks and the modular
clock. Reserve L2 starts 1942001 through 1942006. Report every
one separately. Also give the results for all twelve earlier
starts as retrospective comparisons. Use every write with a
following opening. Test only predictions of later labels from
earlier labels on the delivered history. An observer sees this
whole survey at seal.

For the unshrunk forecast initialize X and its error covariance
P to zero. At each opening update the previous prediction with
K=P(P+3I)⁻¹ times the new opening residual. Add the measured
transfer J and the calibrated loop impulse H to predict the
next opening. Propagate P to (I−K)P+Q, where Q is the
instrument's projected loop covariance. Report the raw
errors and normalized innovations. The instrument gives this
update without a gravity model or a fitted gain. As a second
forecast also report half the prediction at each output with
no change to the recursion. This is a chosen shrinkage toward
the successful zero forecast.

Compare each prediction against zero, its own version omitting
H, its own version omitting J, and omitting both. Keep K fixed
in every alternative. Compare realized sums of squared errors
on the same origins. For each pair give a one-sided lower
confidence bound on the cumulative difference against the
ideal noiseless electric signal, evaluated on the predictions
actually made. Condition on the trajectory and the noisy
loop readings. Let V be 12 times the squared separation of the
predictions, summed. With λ=1/12 fixed before looking, subtract
λV/2 + log(1/α)/λ from the measured loss advantage. Justify
this allowance for forecasts using previous electric errors.
Count a strict improvement only for a positive lower bound.
Keep the distinction between better empirical error and a
resolved gain over a control. Report the normalized innovation
power and the conservative free frequency test as well.

Use α=0.01/60 for the ten tests per fresh start. A raw ranking
on a short record is descriptive. No assumption about which
start has a long history or about a pre-existing bulk.
