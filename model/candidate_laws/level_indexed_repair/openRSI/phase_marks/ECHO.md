# When P must hear back from U

**2a and 2b · OW-03, OW-26 and OW-30 calibration.** U asks how many jobs it can pay. P times the reply. On 26 working blanks, a low-energy passive quantum fit and a constant rate comparison predict that P receives the reply **more than three quarters of the way** to the next send. Every clock assigning fixed prices just by receipt versus issue at P fails this test. The purchase record also admits an earlier return with higher energy. An independent energy upper bound would separate these accounts.

## One exchange on both books

Use [the purchase experiment][jobs] on the two bounded Level 202 patches at ordinary priority. The [replay](echo.py) starts with the same 47 releases passing the exterior and intake controls. Keep all 26 blanks, six original and twenty from changed releases. Twenty-three are on the first patch and three on the second. Set P = 65157 and U = 65180.

At U, after each intake and each following group of issues, offer two jobs on a fresh copy. Count payments before top-up. From the intake containing the fifth receipt from P through the group of issues after the eighth intake from S, U always gives `2010` four times. These are the available jobs on separate tests of the same release. Keep the unprobed continuation for the echo.

For $j=5,6,7$ match the directed payments by ordinal.

| Reading | Event |
|---|---|
| $s_j$ at P | Issue j to U |
| $u_j$ at U | Receipt of that payment, ending the intake |
| $v_j$ at U | Next issue back to P, number $j+1$, ending the third group after $u_j$ |
| $r_j$ at P | Receipt of that reply, first of two receipts in its group |

The five events satisfy $s_j\prec u_j\prec v_j\prec r_j\prec s_{j+1}$. At P the four sends are entries 28, 34, 40, 46. The return always arrives three entries after the send. At U the first tested intake ends at entry 27 in 22 releases and 26 in four. Relative to each $u_j$ the five cuts have entry offsets 0, 2, 3, 4, 6. Neither book measures elapsed time merely by numbering entries.

## From twelve changes to three returns

Use the [passive measurement hypotheses](QUARTERS.md) for the entire run. Each of the three consecutive spans from $u_j$ to $u_{j+1}$ gives 2, 0, 1, 0, 2 with certainty. Use the same mean excitation E on U's clock throughout. For $T=u_8-u_5$,
$$
 ET/\alpha\ge9\pi .
$$
Even if this product exceeds the minimum by at most $(16-5\pi)/3$, **all twelve gaps are equal**. One nonuniform span costs strictly more than $(16+4\pi)/3$ by the five-answer proof, while each other span costs at least $3\pi$. If two internally uniform spans have different gap lengths l and h, then $E(l+h)/\alpha>16/3$ by the two-zero inequality. Four times this already exceeds the permitted joint cost of those spans. The four-phase cycle attains the overall minimum.

Write $\theta_j=(v_j-u_j)/(u_{j+1}-u_j)$ and $\lambda_j=(r_j-s_j)/(s_{j+1}-s_j)$. The result gives $\theta_j=3/4$ without assuming how long an incoming or outgoing group takes. Under an affine relation of the two clock scales and strictly positive flights, $\lambda_j>\theta_j$. The interval from $s_j$ to $r_j$ contains U's response with extra time at each end. The remaining interval to $s_{j+1}$ is shorter than U's remaining interval. This argument allows the flight times to vary.

P counts two receipts and one issue in the echo interval, then one receipt and two issues. Uniform nonnegative prices a per receipt and b per issue at P would give $\lambda_j=(2a+b)/(3a+3b)\le2/3$. Even equal prices per whole group would give at most $3/4$ since the echo is in the third group. This excludes these exact date assignments under the joint hypotheses. A counter allowing unresolved times within each tick remains possible.

## A comparison that needs no affine clock relation

Send weak pilots from P at $s_j,r_j,s_{j+1}$. Let $A(x)$ be the date at U of first light from P's date x. Require an increasing transfer on that interval. Check that the endpoint pilots arrive no later than the corresponding registered payments. The middle pilot follows U's reply back to P and must reach U strictly after $v_j$. This requires a causal return and matched instruments. Then
$$
 A(r_j) > v_j=(1-\theta_j)u_j+\theta_j u_{j+1}
 \ \ge\ (1-\theta_j)A(s_j)+\theta_j A(s_{j+1}).
$$
No equal registration waits are required. A convex A gives $\lambda_j>\theta_j$ again. This includes constant redshift and the [supported plane's positive linear tail](../clock/returns/SWEEP.md), where $A'(x)=1/(1+C e^{-bx})$ for positive b and C. Only the formula transfers to this separate preparation.

Otherwise divide the slope of A on the first interval by its slope on the second, using secants. The ratio must exceed
$$
 \frac{\theta_j}{1-\theta_j}\frac{1-\lambda_j}{\lambda_j}.
$$
At $\lambda_j\le2/3$ the low-energy fit requires a ratio **above 3/2**. Measure three arrival dates, or integrate the inverse optical frequency ratio over each emission interval with a sampling error allowance. Even if this test passes, relative motion and changes of support can also alter A. Inferring gravity requires independent controls on both and a source comparison on these releases.

## A tolerance for imperfect readings

Consider **one** five-answer span of duration L. Assume $m=EL/\alpha\le3\pi+0.02$ and a failure probability at most $10^{-8}$ at each cut. This is a calibration target. One archived outcome at each cut does not estimate those probabilities. Between distinct intended answers the purification overlap has magnitude at most $\eta=2\cdot10^{-4}$ by splitting into an answer and its complement and applying Cauchy–Schwarz.

Let l and h be the shortest and longest gaps as fractions of L. Of the first pair and last pair of gaps at least one avoids a chosen longest gap. Its sum is no greater than $1-l-h$, since the other omitted gap is at least l. Its three answers are distinct. By the [triple error bound][triple] that pair costs at least $4\pi/3-6.1\eta$, so
$$
 m(l+h)\le5\pi/3+0.02+6.1\eta.
$$
Put $r=(h-l)/(h+l)$. If $1/300\le r\le5/12$, the [finite certificate](QUARTERS.md#a-finite-certificate-of-positivity) gives $D>0.019$ throughout, including the tail. The two trigonometric products using the sum of the moments together cost at most $3.2\eta$, and the divided sine difference costs at most $0.8\eta/r$. Thus
$$
 m(l+h)>16/3+0.038-2\eta(3.2+0.8/r).
$$
For $r>5/12$ the single-gap bound instead gives $m(l+h)\ge(\pi-4\eta)/(1-r)$. Both lower bounds exceed the upper bound. Therefore $r<1/300$, $h/l<301/299$ and $\theta_j>897/1198$. Even with these errors the required slope ratio for the fixed contact prices is **above 1.49**. Use this tolerance separately on each span whose energy and error bounds have been certified.

## Two calendars fitting the same records

Use the [exterior receipt dates][jobs], with 48 units between consecutive registrations from P, 24 between P and S and the three-unit shift at exterior sites. Take $s_j=u_j-1$ and $r_j=v_j+2$. Place the end of each outgoing group at delay d after the preceding intake. The [replay](echo.py) verifies both assignments jointly with all fixed dates, local orders and matched payment dependencies across 57,522 entries. Each unpriced event can be inserted in topological order between its dated predecessors and successors.

| d | U's four gaps | P's echo fraction | One passive fit, $EL/\alpha$ |
|---:|---|---:|---:|
| 12 | 12, 12, 12, 12 | 39/48 | $3\pi$ |
| 6 | 6, 18, 6, 18 | 33/48 | $7\pi$ |

For the second fit use the [eight-phase Fourier cycle](PERIOD.md) at step 6 with labels 2, 0, 1, 0 at phases 0, 1, 4, 5. Fill the untested phases arbitrarily. The two witnesses fit these blank job questions, including the last three cuts after $u_8$. They make no claim on the occupied preparations. They demonstrate why a grant saving alone cannot select the echo prediction. The order check supplies no optical frequency, absolute energy, gravitational field or clock calibration.

Run **python3 -IBS echo.py**.

[jobs]: ../../experiments/collective_current/phase_transport/half_rate/independent_time/BETWEEN_JOBS.md
[triple]: ../../experiments/tidal_shape/registration/sky/TRIPLE.md#a-conservative-tolerance
