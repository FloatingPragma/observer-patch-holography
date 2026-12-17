# Seventeen probabilities cannot certify the launch

**2a · OW-13/14/15.** Keep the [same World guide, clocks and cuts](CROSS_LINES.md).
Compare the uniform four-line mixture $R$ with an alternative on the same
inventory. An unread seat-5 charge copy gives $D(R)$. It preserves the
nine local bins by idempotence but moves one delayed rate by over .019.

Use $0.1D(R)+0.9R+K$ instead. Give $K$ only an N/P cross block and its
adjoint in the four-line basis. It cannot change the nine bins. For the
eight delayed probabilities $p$, solve
$X_{cross} k=0.1[p(R)-p(D(R))]$ for the eight real cross coordinates.
This cancels every change exactly whenever the calibrated block is
invertible. Positivity follows if the cross norm is below $.9/4$.
The alternative requires a supplied coherent preparation on the remaining
90% of copies. No held result enters its choice.

[Direct propagation](support_limit.py) gives norm .17356, positive floor
.05143 on that supported part and **4.6753% outside the four lines** in
the full mixture. All 17 discrepancies are below $10^{-12}$. At held
sweep 3 the guard shifts by +.002755 and the opened joint rate by
−.000322 per attempt. These are simulated probabilities with the original
numerical calibration. The residual is a floating-point check, without
interval certification or finite-sample data. Even ideal training rates
alone leave the support premise open.

Run [the test](test_support_limit.py) from the repository root with
`python -m pytest --pyargs model.candidate_laws.reciprocal_seam_v5.openwave.row_14.test_support_limit`.
