# How much of a flip belongs to the source?

**2a and 2b · OW-26 and OW-27 · Conditional implication.** Follow the [eight changes in balance parity at 10](RESETS.md) between receipts 1 and 22 at observer 40, on the 104 contrast of bounded opening 1486. Which energy has to be inside the region weighed by observers? The answer depends on what can change the bit. Arbitrarily large remote energies which leave that question unchanged cost nothing in the following bound. An interaction across the boundary can invalidate the inference even if 10 records no incoming payment.

## A comparison with one energy meter

Within each flip take a fixed projection P for odd, $Q=I-P$ and a common unitary description with generator H, including controls. Use 40’s clock extended by the calibrated static comparison. Require continuous evolution with integrable generator. Use reproducible copies stopped independently of the answer, with endpoint error at most $\epsilon$ for each bit. Allow fresh preparations between intervals. All time integrals below are sums over the **disjoint flip intervals**, weighted by duration in this clock, excluding the shell crossings.

Identify a positive excitation A inside the source and put $B=H-A$. Require the [energy coverage inequality](../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs) for the expectation of A on the undisturbed trials, with a fixed independently justified subtraction. A is allowed to vary with the control. No positivity of B is needed. Measure just the total instantaneous energy difference
$$
 \Delta_H=\langle PHP+QHQ-H\rangle
$$
between an unread parity measurement and a sham at a random stop. This assumes a nonselective projective measurement and the same generator and reference in both arms. The sign of the integrated difference needs only a common positive meter gain. No actual energy difference has been recorded on this preparation.

For an endpoint change towards odd take $\sigma=+1$, otherwise $-1$. Let $U=\exp(-i\sigma\pi P/2)$ and write $E_C=\langle C\rangle$, $E_C^U=\langle U^\dagger C U\rangle$. Direct multiplication gives
$$
 \sigma\hbar \frac{d\langle P\rangle}{dt}
 = E_A-E_A^U + E_B-E_B^U + \Delta_H .
$$
Indeed $\hbar\langle P\rangle'=2\operatorname{Im}\langle PHQ\rangle$ and $E_H^U=E_H+\Delta_H-2\sigma\operatorname{Im}\langle PHQ\rangle$. The phase turn here is an algebraic comparison. Its implementation is unnecessary for the bound.

The only possible loss from B is work extractable by this particular turn. Set $z=\langle PBQ\rangle$ and $p=\langle P\rangle$. Then
$$
 E_B-E_B^U=2(\operatorname{Re}z+\sigma\operatorname{Im}z)
 \le 2\sqrt{2p(1-p)}\,\|PBQ\|\le\sqrt2\,\|PBQ\|.
$$
The middle bound uses Cauchy on the two projected parts of a purification. The last constant is sharp at a single stop. Use equal real amplitudes and off-diagonal entry $1+i\sigma$ with P first. Since $E_A^U\ge0$, for N flips
$$
 \boxed{\int E_A\,dt\ge N\hbar(1-2\epsilon)
 -\int\Delta_H\,dt-\sqrt2\int\|PBQ\|\,dt .}
$$

If the remainder commutes with P the final cost vanishes, even for rapidly changing controls or entanglement with remote equipment. The same holds if no positive work can be extracted from B by the signed turn. The operator bound is an **independent premise**. A sufficient control is a support certificate placing every term that connects the two parity sectors inside the weighed region, including its power supply and interactions. An empty receipt interval cannot supply that certificate. The [two-meter comparison](PARITY_WORK.md) instead reads the source and the whole apparatus separately. The [sampling test](SAMPLING.md) examines bias in the stopping distribution.

## A stronger bound for a remote interaction

Keep the same single unread test. Replace the auxiliary quarter turn by any $U_\theta=\exp(-i\sigma\theta P)$ with $0\le\theta\le\pi$. In the identity, multiply the derivative by $\sin\theta$ and the unread change by $1-\cos\theta$. The remote cost is now at most $2\sin(\theta/2)\|PBQ\|$ since $|1-e^{i\theta}|=2\sin(\theta/2)$ and $2|z|\le\|PBQ\|$. If $\int\Delta_H\,dt\le0$ and $\int\|PBQ\|dt\le N\hbar\eta$, a valid price in units of $\hbar$ per flip is
$
 L(\theta)=r\sin\theta-2\eta\sin(\theta/2),\qquad r=1-2\epsilon .
$
The sign test stays fixed, and the choice of angle needs no additional experiment. With $w=\cos(\theta/2)$ maximize $2\sqrt{1-w^2}(rw-\eta)$. For $\eta<r$ the maximum is positive at $w=(\eta/r+\sqrt{(\eta/r)^2+8})/4$ by differentiation. For larger leakage this bound gives zero. This optimizes a bound, with no assertion of sharpness for an entire trajectory.

For example with exact bits and $\eta=4/5$ the quarter turn gives no positive price. Taking $w=12/13$ yields $L=16/169$, still enough for $gT^3>668\ell^2$ on seven trips with eight flips under the assumptions below. The needed bound on the time integral of a coupling has units of action and must come from an independent calibration.

## What would 19 observe?

If $\int\Delta_H\,dt\le0$ and $\int\|PBQ\|dt\le N\hbar\eta$, use any positive L above, for example $L=1-2\epsilon-\sqrt2\,\eta$ from the quarter turn, in the [release comparison](RESETS.md#from-one-bit-to-the-release). Only an aggregate action bound is needed. Under the [same spherical, optical and energy premises](FALL.md#the-physical-premises), $G E_A\le Z=M/F_{40}$, $D/Z>C$, and $gD^2/Z\ge2/3$. Here D is one radial light crossing in 40's units, g the inward acceleration in local proper range of a probe released from rest at 19, and $\ell^2=G\hbar$ with light speed one. With j round trips and $T$ measured by 40,
$$
 T\ge2jD+N L\ell^2/Z,\qquad T^2>8jNC L\ell^2,\qquad
 gT^3\ge18j^2 N L\ell^2 .
$$
For the measured seven brackets and eight flips, exact bits, commuting remainder and the tangential pilot give $T>32\ell$ and $gT^3\ge7056\ell^2$. Even with $\eta=1/10$, endpoint error $10^{-4}$ and the near-tangential pilot, the bounds exceed 28 and 6056 in the respective units. These are resolution targets. The geometry, G, duration, excitation and control tests are open. The records check the brackets and parity changes only.

## A version without interior stops

The two posting dates alone cannot calibrate a random interior stop. All the rotation could occur between samples. If instead an independent instrument specification bounds the available excitation over the intervals, the following test only needs the **endpoint** probabilities. For bounded positive A write
$
 S=\int E_A\,dt,\quad W=\int\|A\|\,dt,\quad
 J=\int\|PBQ\|\,dt,\qquad
 \theta_\epsilon=\pi/2-2\arcsin\sqrt\epsilon .
$
Use the same clock, support and controls. Then
$
 \boxed{N\hbar\theta_\epsilon\le \sqrt{S(W-S)}+J.}
$
Indeed the A commutator contributes at most $2\sqrt{p(1-p)}\,\mathrm{sd}(A)$ to $\hbar|p'|$ by Cauchy applied to the centred observables. Positivity gives $\mathrm{sd}(A)^2\le E_A(\|A\|-E_A)$. For B the bound is $2\sqrt{p(1-p)}\|PBQ\|$. Divide by $2\sqrt{p(1-p)}$ to integrate the absolute rate of $\arcsin\sqrt p$. One may first clip p to $[\delta,1-\delta]$ and send $\delta$ to zero. Each endpoint pair costs at least $\theta_\epsilon$. Cauchy over all the intervals gives the stated inequality.

If $W\le wN\hbar$ and $J\le\eta N\hbar$, set $a=\theta_\epsilon-\eta$. For $a>0$, $w<2a$ rejects the comparison. Otherwise with $a>0$ one may use
$
 L=(w-\sqrt{w^2-4a^2})/2 .
$
For exact bits, $w=4$ and $\eta=0$, this gives $L>0.76$, hence $gT^3>5362\ell^2$ with seven trips and eight flips. A limit on the generator for all occupied levels during the flip is stronger than a bound on the measured mean. It must also cover any levels reached by the evolution. No such bandwidth or elapsed-time certificate follows from a finite list of posting dates. The remote example below attains the leakage threshold $J=\pi\hbar/2$ for a single exact flip with $S=0$.

## A control which breaks coverage

Take $P=|0\rangle\langle0|$ on the detector, a remote two-level control in the +1 eigenstate of the Pauli matrix X, and $H=B=\beta(I+Y\otimes X)$ with Pauli matrix Y and $\beta>0$. Set $A=0$. Starting in detector state 0, evolution for $\pi\hbar/(2\beta)$ gives state 1 up to phase. The rotating amplitudes are real. Both measured energies on this path are $\beta$, so $\Delta_H=0$. The measured sign and the complete flip coexist with zero excitation assigned inside. The interaction crosses the boundary and $\|PBQ\|=\beta$. This tests the split alone. It does not supply a physical remote drive on the reference law.

Run **python3 -IBS coverage.py**. The [replay](coverage.py) checks the same brackets on 288 records, both signs of the work identity on a finite panel, sharpness of the operator cost and the numerical bounds.
