# Seven separate measurements at 233

**2a and 2b · Bounded Level 202, q97, seed 1477.** The [five-stop comparison](../LAUNCH.md) gives two possible readings for observer 233's fourth receipt. How many uses of an independent two-level clock would let 233 guess which one, with success strictly above one half on **each** possibility for **every** allowed winding?

**Seven suffice, even with separate preparation and readout.** Six fail even with an arbitrary joint measurement. This holds if the calibration error is strictly less than $1/242$ of a turn. At or above that error no number of identical probes suffices. A success advantage can be very small. The test does not promise a certain answer.

**What if the fraction is 3/5?** [A third prediction](THREE.md) can be tested against the other two with five separate readings. Certainty for all three needs 291 coherent uses. Even a small uncertainty in that fraction requires a further winding bound.

## What is supplied

On moved A and B after 18's credit 57, at both priorities of 27, take the [registered books](../../CLOCK.md) and the two minimum-span clock hypotheses with their respective constraints. Call them I and II, distinct from the purchase names A and B. Keep the equal normalized intervals on the two identical signed books at 233. At that observer divide the duration from receipt close 3 to 4 by the duration from close 3 to 5. The two predictions are
$$
 x=5/7,\qquad y=8/13.
$$

Supply a constant-frequency two-level probe prepared at close 3 and read at close 4. In turns its full phase over closes 3 to 5 is $k+t+u$, where $k$ is an unknown nonnegative integer, $t=1/18$ and $|u|\le r$. Only that calibration interval is known. All probes in a batch share the same phase. One use multiplies one amplitude by $\exp(2\pi i p)$, with
$$
 p=x(k+t+u)\quad\text{or}\quad p=y(k+t+u)\pmod{1}.
$$
Assume the Born measurement rule, ideal phase references for preparing and reading the probes, and no additional measurement of the outer phase, elapsed time or winding. The scheduled payment records constrain the competing hypotheses. None of the phase readings below is claimed as a recorded repair.

## Sharp limits

At $u=0$, I has the seven phases $xt+j/7$ and II the thirteen phases $yt+j/13$ modulo one. Their differences are odd multiples of $1/182$ since $(x-y)t=1/182$ and 7 and 13 are coprime. Each phase expands to an arc of radius $xr$ or $yr$. The arcs first touch at
$$
 r_*=\frac{1}{182(x+y)}=\frac1{242}.
$$
Indeed $x(t-r_*)=y(t+r_*)$ already at $k=0$. No uniformly successful test can give different answers on two identical inputs. This compares two possible actual calibrations within the reported interval.

With $n$ uses every event probability is a trigonometric polynomial of degree at most $n$ in $p$. Each path amplitude is a polynomial of degree at most $n$ in $\exp(2\pi i p)$ by expanding the two spectral projectors at each use. Squaring and summing preserves the frequency bound. This also allows auxiliary systems and phase-independent controls. Below seven uses the mean over either zero-error phase set equals the constant coefficient. A decision probability cannot be uniformly above one half on I and below one half on II. More generally at **any** positive calibration error, a flag never raised on I must vanish identically, since a trigonometric polynomial vanishing on an arc is zero.

**Control.** If each use can instead have a different unconstrained integer winding, average each one independently over its allowed residues at zero error. Both hypotheses give the same dephasing channel on every use. A uniform advantage is then impossible even with arbitrary controls. Sharing one winding within the batch is essential.

## What to record

Prepare seven independent equal superpositions. At close 4, for each $j=0,\ldots,6$, measure one probe against the pure output predicted by $xt+j/7$. Record one if it lands on the orthogonal outcome. Raise the flag only on seven ones. Each of the seven probabilities is $\sin^2(\pi(p-xt-j/7))$. By factoring $1-z^7$ over the seventh roots of unity, their product is
$$
 P(p)=v\sin^2(7\pi(p-xt)),\qquad v=4^{-6}.
$$

For $0\le r<r_*$ the following are a uniform upper bound on I and lower bound on II.
$$
 U=v\sin^2(5\pi r),\qquad L=v\sin^2\!\left(\pi(1/26-56r/13)\right).
$$
Indeed at zero error the nearest value of $7(p-xt)$ to an integer is zero on I and $1/26$ on II. The uncertainty moves those distances by at most $5r$ and $56r/13$. Since $5r<1/26-56r/13$, we have $U<L$.

Guess II on a flag. Otherwise guess I with probability $1/(2-U-L)$ and II with the remaining probability. Here $U+L<1$. The worst-case success is at least $(1-U)/(2-U-L)>1/2$. The random decision can use outward rational bounds with the same strict inequalities.

## What coherence buys

Keep the seven equal superpositions, but allow a joint measurement. Project onto the normalized difference of the all-zero and all-one configurations, compensating the known phase $7xt$ of the second component. This gives $v=1/64$. Preparing an equal superposition of just those two configurations and using the same joint projection gives $v=1$.

Both latter factors are optimal in their classes for a seven-use **flag with no false positives at zero error**. A nonnegative trigonometric polynomial of degree at most seven with seven distinct prescribed zeros has double zeros there. Multiplying by the seventh power of the phase variable gives an ordinary polynomial of degree at most fourteen. It must vanish identically or be proportional to the product with those double roots. Thus every such flag has the form $P$ above, with $v\le1$. For parallel product inputs of seven two-level systems, the seventh Fourier coefficient uses only the coherence between all zeros and all ones. Its input magnitude is at most $2^{-7}$ by positivity on each system. The corresponding entry of a measurement effect has magnitude at most $1/2$, since the effect minus half the identity has norm at most $1/2$. Hence $v/4\le2^{-8}$. Mixtures obey the same bound. This argument does not optimize the general two-sided decision rule.

| Outer error bound | Separate readouts | Product, joint readout | Coherent input and joint readout |
|---|---:|---:|---:|
| 0 | 0.0000008867 | 0.0000567607 | 0.0036588527 |
| $1/484$ | 0.0000004606 | 0.0000294830 | 0.0018959240 |

Entries are certified **increments above one half** for the stated decision. With separate measurements the margin is below one part per million even at zero calibration error. Independent detector uncertainty could swallow it. No range, source strength or preferred clock follows without actual probe and calibration evidence.

Run `python3 -IBS check.py` here. [The check](check.py) replays the two clock witnesses, enumerates the phase residues, multiplies the seven factors using integer root counts and encloses the two example probabilities by rational alternating series. It uses $\pi=16\arctan(1/5)-4\arctan(1/239)$, followed by sine bounds on $[0,\pi/26]$.
