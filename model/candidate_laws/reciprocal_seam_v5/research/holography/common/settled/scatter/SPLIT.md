# A fixed three-answer reader for a spatial transfer

[Proof](Split.lean) · [Complementary shutters](ECHO.md) · [Reference](Modular.lean) · [Clock comparison](../skytime/README.md)

**2a · Instrument.** Use the [same eight homes](DELIVERY.md) on the v5 Level 202 fork. On each opportunity choose cell $i$ with fixed probability $\lambda_i$. Retain its D, B or blank report with fixed probability $b_i$, independent of the answer. On rejection take a fresh reference report. Supply the selected report to the calibrated complementary interval on matched copies. The receiver sees exactly one report per opportunity. The controller keeps the cell and rejection flags private.

The calibrated inputs are $P(p)=(p/2,p/2,1-p)$, with common reference $p_*=1/2$. The balanced D/B split and incidence in each cell are preparation requirements. Every selection weight is nonnegative, $\sum\lambda_i=1$, and $0\le b_i\le1$. By `mixed` the receiver's three probabilities are $P(\bar p)$ with
$$
 \bar p=\tfrac12+\sum_i\lambda_i b_i(p_i-\tfrac12).
$$
At the reference, the OPH bulk entropy is the Shannon entropy of the three outcomes with zero internal block entropy. The two complementary shutters give exchange action $2k$ on either occupied answer and zero on blank, subtracting the common electric phase. By `weighted`, for arbitrary differentiable occupancy changes at the reference,
$$
 \delta S=(\ln 2)\sum_i\lambda_i b_i\,\delta p_i,
 \qquad \delta W=2k\sum_i\lambda_i b_i\,\delta p_i
                  =\frac{2k}{\ln2}\delta S.
$$
Here $W$ is the selected interval's action. No area is used in this derivative. Disclosure of a different register, correlated copies or changing the calibration with the perturbation requires a separate calculation.

**2b · A falsifiable comparison.** At $R=3/4$ use separately calibrated clock readings $b_i=(1-\nu_R/\nu_i)/R$. The measured bounds $\nu_i>0$ and $\nu_i/4\le\nu_R\le\nu_i$ suffice for `clock`. With a common scale $\nu_i\propto\sqrt{1-r_i^2}$ these follow for $0\le r_i\le R$. Set $b_i=0$ outside. This is exactly the [diamond weight divided by lapse and scale](README.md#the-finite-radius-comparison) under that correspondence. The [exchange phase per scheduled exposure](CLOCK.md) by itself cannot replace those clock readings. Retention coins are supplied from fixed calibrations. Calibration errors $|\Delta b_i|\le e_i$ permit at most $(\ln2)\sum_i\lambda_i e_i|\delta p_i|$ error in the entropy prediction.

Take equal cell frequencies with $p_1=1/2+t,\ p_2=1/2-t$. The retained entropy slope is $(\ln2)(b_1-b_2)/2$. Any statistic of the pooled incidence alone is constant along the entire transfer by `distinguish`. For example a centre and rim clock in the round dictionary predict $(\ln2)(4-\sqrt7)/6$ nats per unit $t$. Equal retentions erase the test. The proof supplies a calibrated reader. Identifying physical cells, relative clock rates and a proper stress supported there remains an independent task.

The [scopes verifier](../scopes/verify.py) checks `V5Common.Split` and the modular and tensor results together. The [two-radius trial](REDISTRIBUTION.md) gives the measured entropy comparison. [The geometric derivation](CUTS.md#two-readings-imply-the-normal-equation-on-two-shells) explains the additional assumptions of `independent`, `recover` and `normal`.
