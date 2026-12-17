# What H and Y can time across the source exposure

**Result.** A charged H,Y comparison detects whether the same two source banks acted together or separately. It runs through the unobserved transport without a clock visit between its two pulses. The source intervention leaves this clock unchanged. More generally, at one allowed bearing the entire accepted D/B/blank journal is independent of the intervention, although the [proposed crossing-clock difference](../COMPLETION.md#a-clock-comparison-that-separates-them) is nonzero. Retaining one additional gate bit restores a local sensitivity to the intervention.

[Experiment](probe.py) · [Counts](receipt.json) · [Independent checks](test_probe.py)

## 2a · An electric clock on the same connected tree

Use [v5 World fork 204](../../returns/survey.py), Level 202 job 20261216-v5-r13952-02, seed 2026120202 shot 0. [Manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. [111-home extract](../../returns/sites.json) SHA-256 1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110. The archive supplies the opening. All later records below are controlled simulations on fresh copies.

Add 1600534000 to DBACXZUTHY = 782,777,730,731,728,776,729,550,556,559. The [stock preparation](../../scatter/path.py) leaves a charge +1 at H in the integer convention and a neutral single at Y. It also parks a charge at V (545), outside the tree. Retain the electric readings on the seven source links and on TH,HY in that order,
$$
 (0,0,0,0,1,0,-1,-2,0).
$$
The source neutral starts in one of the three [heralded launch codes](../../scatter/ECHO.md). H and Y take a single unmarked turn together, then leave HY exchange off. Run the 54-visit centre delivery, then either stop, expose both banks at once, expose them successively in either order, or append four DB turns to the successive exposures. Only now take a second HY turn. H and Y ask which end carries the charge. They need no activation tag for this reading. Retain the source launch report separately. The site preparation, isolation, copy matching, choice of active exchanges and retention of internal links throughout are supplied controls.

**Why an idle link works.** The [release rule](../../../../../../SPEC.md#release-and-detection) includes every internal electric term on every matched comparison. TH remains internal with exchange off. The moving charge on HY changes its field from 0 to $-1$ while TH stays at $-2$. With the H and Y alternatives in that order the generator on the accessible block is
$$
 G_{\rm source}\otimes I + I\otimes
 \left[\operatorname{diag}(4,5)/108+
      \mathbf1_{\rm pulse}\,k(I-X)\right],\qquad k=\pi/4,
$$
where $X$ exchanges alternatives and the seven source fields contribute $2/108$ inside $G_{\rm source}$. A source exchange preserves the HY alternative, and HY leaves all source links fixed. The reader checks invariance of these 16 joint records inside the 360-word sector, the generator identity and all three coherent launch columns. Turning on TH exchange breaks the invariant block. A clock on another prepared tree need not share this generator.

Let $P$ be the terminal probability at Y, $l$ the independently measured single-pulse transfer probability and $n$ the number of intervening layers in the **prediction**. With $d=1/216$, $\omega=\sqrt{k^2+d^2}$, exponentiating the displayed two-dimensional pulse gives
$$
 l=k^2\sin^2\omega/\omega^2,\qquad
 P=4l(1-l)\cos^2\!\left(\frac{n/108+\phi_0}{2}\right),\qquad
 \phi_0=2\arctan(d\tan\omega/\omega).
$$
Indeed the two ways to end at Y have equal modulus and a relative phase given by the electric hold and the two diagonal pulse phases. Rephasing either joint basis vector leaves the reading invariant. Reading the charge immediately after the first pulse removes the interference and gives $2l(1-l)$ for every program.

The decoder takes only $P,l$ and subtracts the open fringe from the terminal fringe using $\arccos[2P/(4l(1-l))-1]$. It requires a common monotone branch in $(0,\pi)$, checked from the controls and the stated exposure range. The reading alone leaves sign and windings ambiguous. The following are phase advances in radians.

| Program | Measured interval | Independent release prediction |
|---|---:|---:|
| Together | .009059–.009497 | $1/108$ |
| Left then right | .018314–.018748 | $2/108$ |
| Right then left | .018309–.018744 | $2/108$ |
| Left then right, four extra DB turns | .055334–.055756 | $6/108$ |

Every completed program has the same source endpoint map up to a common phase. The complementary exposures commute and a four-turn exchange is identity up to that phase. All four give the same [source modular advance](../../clockmatch/README.md). Thus the H,Y records resolve a physical distinction between procedures hidden from the source return. They give no universal conversion from that modular advance to an electric duration. The successive-to-parallel ratio lies between 1.92 and 2.08. The reader subtracts two ensemble phases on matched copies. It does not record the intermediate path of any individual charge.

## 2b · A local obstruction to the crossing interpretation

Use the [rest-source activation](../LOCAL.md) and [two-pilot admission](../UNIFORM.md). Write $\epsilon=t/9=\pm1/36$. For the registered ray $u=(3,4,0)/5$, the public answer per accepted proposal at $y$ has probabilities $(p/2,p/2,1-p)$, where
$$
 p=\tfrac12+\epsilon q(y),\qquad
 q(y)=[1/6-(u\cdot y)^2]/28.
$$
Admission has probability $7/32$ independent of $\epsilon$. Hidden settings are independent between offers. A clock may interact arbitrarily with the delivered code provided that, **conditional on the label**, its input and response are independent of the intervention. No access to the private gate choices, raw signs, other stations or sign of the controller is included. These are limitations of the channel.

At
$$
 y_*=(0,5,\sqrt{23})/\sqrt{96},\qquad
 |y_*|=1/\sqrt2,\qquad B=u\cdot y_*=1/\sqrt6,
$$
the signed change vanishes exactly. Couple the acceptance flag and the D/B/blank outcome identically in both runs. All fixed downstream measurements, including adaptive repeats at this one setting and independent local clocks, then have identical laws, by induction on successive inputs. Independent preparations of the two signs suffice. The private pairing of opposite interventions is unavailable. This argument also covers rejected counts with no rejected labels.

On the proposed unit de Sitter chart let $r=|y|$, $s=\sqrt{1-r^2}$, $e_\chi=(0,sy/r,-r)$ and $U_\pm=(5n\pm3e_\chi)/4$ for the rest normal $n$. Evaluating the [mixed strain](../COMPLETION.md) on these **fixed, independently identified** tangents gives the difference in log proper-rate derivatives
$$
 D_\alpha=\frac{15}{28}(1-\alpha)\,r B.
$$
In the proper rate the sign is opposite to the half metric variation. The scalar terms and the part quadratic in the radial velocity cancel. At $y_*$ the accepted-action choice $\alpha=1/(3\pi)$ would require **+.138239**. No clock confined to the specified local journal can realize it. The same radius is available to the two-sign gate. This does not show that the clocks have either velocity or that $\alpha=1$ is the physical geometry. In particular a coordinate displacement of the endpoints changes this fixed-tangent comparison.

**At the original crossing** $y=(0,1/2,1/2)$, $q=1/4200$. For any positive mean duration inferred directly as the expectation of a nonnegative reading on at most $m$ independent accepted offers, its log derivative at zero has absolute value at most $2m|q|$. Each label contributes a score $\pm2q$ and the log derivative is an average of the summed scores with nonnegative weights. Stopping before $m$ offers is covered by padding unused inputs. Two such clocks give at most $4m|q|$, so the forecast .135446 requires at least **143 offers per arm as a common upper budget**. This bound concerns raw means. A ratio of two means, nonlinear phase inversion or access to other stations requires a separate bound. The exact zero at $y_*$ does not need a positivity condition.

A short motion segment can include nearby settings. If every setting lies within Euclidean distance $\delta$ of $y_*$, then $|q(y)|\le\delta/14$ by factoring the difference of squares. With a common budget $m$, even adaptive queries in that neighbourhood give a two-clock log derivative at most $2m\delta/7$ by the same score argument conditional on each preceding record. Thus a bounded number of fresh labels per crossing cannot give the nonzero local limit for positive mean durations as $\delta$ shrinks. A clock carrying earlier source information from elsewhere is outside this bound.

**A second ambiguity.** Start the same two heralds at C instead of A. The heralded columns are orthogonal with equal success $5/8$. Individual signed comparisons on DB give opposite $u$. At rest, negating both signal signs in each product preserves every paired score, even conditional on the pilot and axes. This couples the entire rest experiment, including gate choices, at all receiver settings for the two directions. Yet $D_\alpha$ reverses sign. One separate source Y-axis question breaks this ambiguity. The simulated positive fractions from the two starts are .90000 and .10000. The [tilted source experiments](../FOUR.md) also carry additional information.

## What one extra record restores

Keep one bit saying whether the two-sign gate asked its first, opposed pair. At $y_*$ put $e=y_*/|y_*|$, $k_0=122/125$. Conditional acceptance on that branch reweights the pilot by $1-k_0^2(e\cdot v)^2$. The [pilot moments](../README.md#four-pilots-integrate-the-needed-moments-exactly) give $\mathbb E[(e\cdot v)^2]=1/6$ and $\mathbb E[F(v)(e\cdot v)^2]=1/36-(1+2/3)/48=-1/144$. Its conditional activity slope is therefore
$$
 k_0^2/[144(1-k_0^2/6)]=.007864 .
$$

| Active-count comparison | Measured slope | Prediction |
|---|---:|---:|
| All accepted at $y_*$ | −.000163 ± .000972 | 0 |
| Same records, opposed branch at $y_*$ | .007511 ± .002368 | .007864 |
| All accepted at $(1/2,1/2,0)$ | −.011534 ± .000972 | −.011548 |

The H,Y terminal fraction for both successive shutters stays within .000027 of .931326 at all three settings under both interventions. This independence follows exactly from the separated generator, including in the control with a changing active fraction. The extra bit distinguishes the interventions on the same data. It does not give a duration. A genuine crossing test would need a channel carrying the change to a clock, independently matched worldlines and a calibration of the electric phase against proper time.

**Uncertainty and cost.** The reader draws aggregate counts from the terminal laws, $2^{34}$ accepted offers per sign and setting or prepared copies per calibration. Each bin of the source table records menu class, sealed launch label and terminal charge. Rejections are sampled separately. The gate weights, independent copies, enrolled stock transfers conditional on success, source heralds and exact chart matching for the prediction are supplied. No timing or energy cost of preparation is included. The receipt gives the stock transfer probabilities. For a fraction from $n$ trials use $\sqrt{25/(2n)}$ and propagate both endpoints. For a branch condition first on its count. Multiply differences of active fractions by 18. A union bound over fewer than 100 such fractions gives failure probability below $3\cdot10^{-9}$ for sampling alone. Rounding probabilities before drawing changes any reported fraction in expectation by less than $10^{-11}$. The ideal identities use the analytic mixtures.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.clockpath
.venv/bin/python -B -Werror -m "$m.probe"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_probe"
~~~
