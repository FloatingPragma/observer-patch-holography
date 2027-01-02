# What the sign changes cost with an external drive

**2a · Control for OW-26 and OW-27.** On the [same 28 purchases](INTERVAL_ACTION.md#four-tests-with-one-interval-each), suppose 23 only reports the **sign of its current entry** after each completed update. For the four listed intervals the signs alternate across $k=13,18,19,23$ gaps respectively. This is a simpler measurement than the signed pair with parity. Every lower bound here also applies to the fuller answer because the sign is part of it.

Consider a different instrument. Allow an outside controller to prescribe a time-dependent quantum generator. Charge the energy of the driven system alone. The receiver reads no date or index and uses one fixed measurement on identically prepared copies at the specified stops. The dates refer to one calibrated clock and evolve in increasing order over a duration $T$.

**If the largest available excitation is unbounded, even certain sign reversals can cost arbitrarily little mean excitation action.** With a measured upper limit on that excitation, the cost has a sharp positive lower bound. This control isolates the role of a controller omitted from the budget.

## A test using a measured energy range

Let the instantaneous generator, after removal of a scalar, lie between $0$ and $B(t)I$. Assume unitary evolution in finite dimension with piecewise continuous generator. Denote its instantaneous mean excitation by $e(t)$. Put

```math
 a=\frac{\int e(t)\,dt}{\pi\hbar},\qquad
 b=\frac{\int B(t)\,dt}{\pi\hbar}.
```

Then $b\ge k$ and

```math
 a(b-a)\ge k^2/4,\qquad
 a\ge\frac{b-\sqrt{b^2-k^2}}2.
```

To see this, use a pure preparation or a purification with an idle reference. Successive certain opposite signs imply orthogonal vectors. Choose a phase along the path making its derivative orthogonal to the vector. Its speed on the unit sphere is the instantaneous standard deviation of the generator divided by $\hbar$, from the evolution equation. Orthogonal endpoints require an arc of at least $\pi/2$ in each gap. Indeed differentiating the angle to the initial vector on the real unit sphere bounds its rate by the speed, by projection perpendicular to the moving vector. The squared generator is bounded by $B(t)$ times itself. Therefore

```math
 \frac{k\pi\hbar}{2}\le\int\sqrt{e(t)(B(t)-e(t))}\,dt
 \le\sqrt{\int e(t)\,dt\ \int(B(t)-e(t))\,dt}.
```

The last step is Cauchy–Schwarz. One can also apply the inequality to each gap separately if its own budget is known.

## Equality and a failing control

Use a two-dimensional real rotation $\psi(t)=(\cos\theta,\sin\theta)$ with $\dot\theta=\omega=k\pi/(2T)$. Put $\phi=(-\sin\theta,\cos\theta)$. Use the fixed coordinate measurement with appropriately assigned signs. At equal stop intervals the vectors alternate between the two coordinate rays. For any $\epsilon>0$ prescribe

```math
 v(t)=\sqrt\epsilon\,\psi(t)
       +i\frac{\hbar\omega}{\sqrt\epsilon}\phi(t),
 \qquad H(t)=v(t)v(t)^* .
```

Acting on $\psi$, this gives $\epsilon\psi+i\hbar\omega\phi$, exactly the generator needed for $e^{-i\epsilon t/\hbar}\psi(t)$ with time measured from the start. Its mean is $\epsilon$ and its upper eigenvalue is $\epsilon+\hbar^2\omega^2/\epsilon$. This gives equality in the product bound for every $\epsilon$, and equality in the lower bound on $a$ for $\epsilon\le\hbar\omega$. In particular, $a$ can approach zero while $b$ diverges.

For a prescribed sequence of **full answers** take one basis vector for each distinct label. In each interval rotate from the current label to the next through a right angle at constant speed for that gap. Adjacent labels differ. The same prescription, with $\omega$ adjusted to each gap, gives mean $\epsilon$ throughout. A single basis measurement suffices. The controller knows the requested sequence and dates. This is a supplied program and gives no explanation of the signed records. It shows that omitting the controller can invalidate even a positive lower bound from all of those records.

Run `python3 -IBS interval_action.py` here for the [sign and product checks](interval_action.py). The reference books supply neither $b$ nor a driven generator. In the [autonomous test](INTERVAL_ACTION.md) all necessary controls are included. An energy range for the driven part alone says nothing about whether the entire source fits inside the weighed region.
