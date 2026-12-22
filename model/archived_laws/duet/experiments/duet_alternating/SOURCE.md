# Can a local comparison give the rest term a source?

[Duet Alternating](PLAN.md) is a proposed change to the memory and its price. The final law remains open. On the specified flight, **the mean number of charged halves measures a conserved spectral quantity**. The quantity is positive on both senses of rotation. The number of halves in the account remains fixed. This distinction matters for both mass and gravity.

## 1 · Substrate

Use [the paid memory](../duet_paid/THEORY.md). The reflection $R$ tests the local direction. The involution $S$ exchanges the two slots of each contact, fixes the even idle slot and reverses the odd one. Reading the sign of $S$ means comparing the symmetric and antisymmetric combinations at each contact and the two idle parities. Collect the address after this operation. The local sign $R$ and the contact sign $S$ need no momentum, mass or chart.

For one fixed set of prices put $U=SR$. First read $R$. In the experiment every launch is already positive. After $k$ exchanges read $S$ for stop $2k-1$ or $R$ for stop $2k$. Charge the occupied half at collection if the answer differs from the first sign. The [code](run.py) computes the two projected amplitudes and then sums squared entries by home. The sign and address are measured before the held clock questions. All trials end with one source half and one probe half paid back to 5.

### A conserved reading for arbitrary inputs

Consider also a general launch, with a first sign measurement that preserves coherence between addresses. Write $T$ for the final sign pulled back through $k$ exchanges. The effect for disagreement is

$$
P_R^+P_T^-P_R^+ + P_R^-P_T^+P_R^- = \frac{2I-RT-TR}{4}.
$$

Since $RUR=U^*$ and $S=UR$, the two products $RT,TR$ are $U^n,U^{-n}$ in some order for either stop $n$. Thus the effect is positive, bounded by one and commutes with $U$. On phase $\omega$ it gives $\sin^2(n\omega/2)$. This calculation concerns the total probability over all addresses. A selected address has a different effect. Conditioning on a measured sign can change the state. Conservation here means that delaying the entire test by any number of free exchanges preserves its unselected probability at fixed prices.

### Why these stopping probabilities

Of $2n+1$ independent continuous priorities the initial one is smallest with probability $1/(2n+1)$. Stopping when either of two new priorities first beats it gives

$$
w_n=\frac1{2n-1}-\frac1{2n+1}=\frac2{4n^2-1}.
$$

The [earlier payment lottery](../duet_paid/METER.md) read only the local sign after groups of exchanges. The intervening contact test here supplies the odd harmonics of the individual exchange. This removes the frequency folding of a comparison using only even harmonics.

Integrating $\sin(x/2)\cos(nx)$ on $[0,\pi]$ gives $-2/(4n^2-1)$ for $n\ge1$. Its integral at $n=0$ is 2. The even periodic extension is continuous and the coefficients are absolutely summable. Hence

$$
\sum_{n\ge1} w_n\sin^2(n\omega/2)=\frac{\pi}{4}|\sin(\omega/2)|,\qquad
\sum_n w_n\frac{2I-U^n-U^{-n}}4=\frac\pi4\sqrt{\frac{2I-U-U^*}{4}} .
$$

This lottery is forced **within a restricted class**. Suppose a probability distribution on positive integer stops, independent of the input and normalized to one, gives a multiple of $|\sin(\omega/2)|$ for every phase. The constant Fourier coefficient fixes the multiple to $\pi/4$. Each cosine coefficient then fixes the corresponding $w_n$. In particular no bounded stop or finite mean stop can give that exact response on the whole circle. A finite list of realized phases alone does not force the distribution.

The actual detector stops after 4,096 comparisons and assigns zero on a timeout. Its effect lies below the ideal one by a positive operator of norm at most $1/8193$. The bound is uniform in the input, graph, setting and price. The ideal infinite-mean instrument is a calculation. The finite detector is what ran.

## 2a · Observer measurements and effective fields

For a uniform extra reserve $d$, put $r=e^{-d/64}$ and $C=\exp[(3+\sqrt5-14)/64]/16$. From the [field recurrence](../duet_rate/FIELD.md) a positive launch in an adjacency mode of normalized eigenvalue $\lambda$ obeys

$$
x=\sin(\omega/2)=\frac{Cr}{2}\sqrt{\mu_s^2+2(1-\lambda)}.
$$

The expected charged fraction differs from $\pi x/4$ by at most the tail. The terminal price changes the receiver's upper ready probability from $p$ to $p\exp(-1/64)$ on a disagreement. With no sign information the mean deficit in units of this stationary difference is exactly the charged fraction. Thus the price source responds to the finite difference energy, including the spatial part. The uniform mode gives the resting term. Subtracting squares at fixed nonconstant mode cancels the spatial part. The clock calibration and the contact coefficient remain inputs.

More generally let $V$ insert the positive local directions, $L=I-P$ for the neighbour average $P$, and $D$ be diagonal with the measured relative ready rates. The positive subspace reduces $K=(2I-U-U^*)/4$ because $R$ interchanges $U$ and $U^*$. Hence
$$
V^*\sqrt K V=\sqrt{V^* K V}=\frac C2\sqrt{D(2L+\mu_s^2 I)D}.
$$
The second equality follows by multiplying the supplied slots. A common rescaling of every $D_{ii}$ scales the ideal response by that same factor for **every** fixed launch profile in the positive coordinates. This is a stationary comparison. The [obstruction for the two angular clocks](../duet_rate/FIELD.md#why-exact-proper-time-is-still-open) persists. A count per offered question does not calibrate the duration between offers, particularly along a moving path.

### Error control

The [reader](read.py) sets a threshold midway between the two independent calibration fractions for each background. Four exact binomial intervals share error probability 0.003. Conditional on the calibrations covering and on a fixed comparison outcome, the largest probability of crossing the threshold in the wrong direction is bounded by the Bernoulli Chernoff tail at the nearest endpoint. The reader requires the sum over all trials to be below 0.001. The upper ray is unchanged under a stable comparison. Summing out other replies on a stable face preserves this marginal. A register counting $m$ such answers therefore has the exact binomial instrument used here. It contains no ordering information.

On the true signs the twelve exact count intervals share another 0.003. Add the timeout bound to their upper endpoints before converting to the ideal response. The [delay inverse](inverse.py) conditions on the delays. Its mixture likelihood divided by the likelihood of the true phase has mean at most one, even for zeros of the latter. The missing outcomes can only reduce the sum of mixture probabilities on the true support. Markov's inequality at 4,000 costs at most 0.003 over twelve panels. This allows both uses of the same trials. The four error budgets sum to 0.01.

At radius $\rho$ around a trial phase, each absolute sine or cosine in a delay $n$ likelihood is bounded above by its central value plus $n\rho/2$, capped at one. Use those upper bounds for every likelihood factor to reject whole intervals. Retain all unresolved branches including endpoints. The calculation uses a log margin of $10^{-5}$ and floating point, without certified rounding. The single-phase model applies to the two supplied preparations. A general superposition need not have a single frequency.

## 2b · Observer comparison

A charge held at $a$ multiplies the local clock rate there by $e^{-1/64}$ and changes the same local factor in the probe. Predict the later home from the clock class, address and known background. All other homes retain their old prices. A change in the distribution of distant arrivals could therefore be caused entirely by encountering a local change of propagation.

There is an exact limit. For a held charge, the logarithmic clock deficit relative to blank at the same background is $f_i=\delta_{ia}/64$. For the measured contact graph $Lf$ is positive at $a$, negative at its three neighbours and zero elsewhere. Every cut enclosing $a$ and those neighbours has zero outward sum of price differences, even with arbitrary positive edge conductances. Thus a static potential given by this deficit cannot carry a nonzero flux across such a cut. A constant compensating background would also give a nonzero right side at more distant homes. This excludes the unscreened graph Poisson interpretation of this **local price**. It leaves open a geometry reconstructed from other records. A second signal responding to the price would establish a source effect under this apparatus. It would leave the independent clock, range and free motion tests of gravity open.
