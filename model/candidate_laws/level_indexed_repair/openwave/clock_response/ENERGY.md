# Six switches in one proposed rest period

**2a · A conditional calibration test.** In each [measured interval](README.md) P asks nine yes or no questions from the first identified X report at P through the second. The answers switch six times. How much energy would a closed device need to supply those answers on its own?

Give these nine local readings **any strictly increasing dates** on P's proposed elapsed-time scale. Let T span them and E be the device's mean energy above its ground. Take a fresh copy of the same preparation for each query, one fixed binary measurement, a finite-dimensional time-independent Hamiltonian, and no further input. The answer must come from the evolved copy. Giving the device a date or a payment record would supply an extra input. The actual S and X stations exchange payments.

The comparison under test identifies T with one de Broglie period and grants the whole device at most the rest energy. With $h=2\pi \hbar$ this requires $ET/h\le 1$. It concerns a specific proposed link between a bit and a material phase. A receiver with additional energy, a phase reference or a weaker measurement of the reply dates can evade it.

## One finite interval

Even if the predictor never repeats, **exact answers need $ET/h\ge 3/2$**. More generally, if the error at each query is at most $\varepsilon \le 1/2$, then

$$
\frac{ET}{h}\ \ge\ \frac{6}{4}\left(1-\sqrt{1+4/\pi^2}\,2\sqrt{\varepsilon (1-\varepsilon)}\right).
$$

Thus $ET/h\le 1$ forces more than 2% error at some query. These are limits on a hypothetical predictor's probabilities. There is no fitted error rate in the payment books.

For a proof, purify the preparation and evolve only the device. Between opposite answers at gap t, let $z$ be the overlap up to a phase. Applying Cauchy–Schwarz to the two effects gives $|z|\le 2\sqrt{\varepsilon (1-\varepsilon)}$. Indeed the two outcome distributions have their largest possible overlap at $(1-\varepsilon ,\varepsilon)$ and its reverse. In spectral coordinates $z$ can be written as the mean of $e^{ix}$ with $x=2\pi  t(E_j-E_{\min})/h$. The inequality

$$x\ge (\pi /2)(1-\cos x)-\sin x,\qquad x\ge 0$$

follows by differentiation. On the first turn the difference has minima at 0 and $\pi$, and later turns add $2\pi $. Average and bound the two terms involving z by their coefficient norm times its modulus. This gives the displayed bound divided by six for each of the six disjoint switching gaps. The other two gaps have positive duration, so the exact bound is strict for these books. This is a simple form of the [Margolus–Levitin speed limit](https://arxiv.org/abs/2301.10063). The error term here need not be optimal.

## A periodic reader with unknown spacing

Suppose only that the **answer probabilities** are T-periodic for all times. The device's state need never return. If an ordered cycle has $2m$ sign changes around the circle, then

$$
\frac{ET}{h} \ge \frac{m}{2}\left(1-2\sqrt{\varepsilon (1-\varepsilon)}\right).
$$

At m = 3 and $ET/h\le 1$, the **worst error is at least $1/2-\sqrt{2}/3$**, about 2.86%. This stronger test uses periodicity of the probabilities as an additional hypothesis. A finite line of receipts cannot establish that hypothesis.

**Proof.** Let A be the difference of the two measurement effects, a Hermitian contraction. Its mean f at each query has the required sign with magnitude at least $v=1-2\varepsilon$. In the purified state let p be the weight on energies at least $mh/T$ above ground. Then $ET/h\ge mp$. For $p\ge 1/2$ this suffices. Otherwise let L be the normalized projection of the preparation onto lower energies.

The expectation f differs at every date from $(1-2p)$ times the expectation on the evolved L by at most $2\sqrt{p(1-p)}$. In the normalized low and high directions the difference of the two weighted density matrices has diagonals p,p and off-diagonal magnitude $\sqrt{p(1-p)}$. Its trace norm gives the bound. For zero high weight the difference vanishes.

Average both functions over translations by $jT$ for $0\le j<N$ and let N increase. The first remains f. In the second every energy difference that is not an integer multiple of $h/T$ vanishes by the finite geometric sum. The remaining differences have indices at most m−1 in magnitude. Thus f is uniformly approximated by a real trigonometric polynomial of degree at most m−1 with the same error bound.

If $v>2\sqrt{p(1-p)}$, this polynomial has all the specified strict signs. It has at least $2m$ distinct zeros around the circle. Multiplying by the $(m-1)$st power of the circle coordinate gives an ordinary polynomial of degree at most $2m-2$, a contradiction. Solving $v\le 2\sqrt{p(1-p)}$ for p proves the claim. The same sign count also excludes a single sinusoid at $2\pi /T$ plus a constant as the direct mean of this bit at any error below one half.

**Sharpness for order alone.** For m = 3 use a pair of levels at 0 and $3h/T$, with weights 2/3 and 1/3 in a pure superposition. Measure the exchange of the two levels, giving mean $(2\sqrt{2}/3)\cos(6\pi t/T)$. Place successive alternating signs at the extrema and place repeated signs arbitrarily close, with strictly increasing dates. If T must be the least period of the probabilities, give a small positive mixture weight to a second two-level copy at 0 and $h/T$ with the same populations and reader. The mean energy does not increase, and the errors approach the same threshold. Thus the bound gives the infimum of the worst error over unrestricted dates with that order, including when T is fundamental. It does not fix the optimum for independently measured dates.

This extends the [equally spaced comparison](../../experiments/collective_current/phase_transport/paired_clock/return_phase/ENERGY.md) to a different question. Six switches suffice without taking eight equal intervals. No identification of energy with a grant, or of elapsed time with a service index, enters either test.
