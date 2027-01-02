# Which massive waves could give the three clock records?

**2a and 2b · OW-03 and OW-30 · 2 January 2027.** One test concerns the direction of a wave. Another concerns its speed. Both start from the [three readers](../README.md). Their signed observations admit independent oscillators. Interpreting them as phases of pure travelling waves makes additional predictions that can fail.

## The measurements

Use the [two-clock releases](../../independent_time/README.md) on bounded Level 202 at rotation zero. Left, centre and right are 65266, 65180 and 64128. Their primary payers are 65173, 65157 and 62721. Their intervening payers are 65271, 65171 and 64135. In each intake closed by an issue, score +1 if the companion also paid and −1 otherwise. On the eight combinations of the first and opposite launches, all three readers see the same sign on a primary and its intervening mark, then the opposite sign on the next pair. This holds for six pairs in both scans. The laboratory chose **three local launches**.

| Launch | First signs | Left and right differences from centre in half turns, if phases |
|---|---|---|
| fff | − − − | 0, 0 |
| off | + − − | 1, 0 |
| ffo | − − + | 0, 1 |
| ofo | + − + | 1, 1 |

Here f and o mean first and opposite. The [reader](read.py) checks 576 signs, matching all three contacts per observer by ordinal and payload in the [archive](../../independent_time/books.json.gz). The timing comparison in the original experiment gives a common primary interval under repeatable passage assumptions. It leaves relative origins and the fraction to an intervening mark open.

## Two independent spatial differences

Assume the samples are phases of a single coherent plane wave per launch, with a common phase reference. Each sign change must be a half turn modulo whole turns, and each equality zero modulo whole turns, also between stations. This would follow from a calibrated oriented phase or samples established to be opposite extrema of one sinusoid. A threshold sign alone leaves these premises open.

Use phase $\mathbf k\cdot\mathbf x-\omega t+\phi$. Assume a common primary interval $T$ and fixed offsets $\delta_j$ of the outer readers from the centre across launches. Let $\mathbf r_j$ be their displacements in the same chart. A temporal sign reversal requires $\omega T/\pi$ to be an odd integer. Assume independently that fff is a rest mode with $\mathbf k=0$ and positive harmonic $a=\omega_0T/\pi$. Its equal signs give $a\delta_j/T=2m_j$ for integers $m_j$.

For any other trial $i$ with positive odd harmonic $b_i$ and table entry $s_{ij}$, phase comparison gives

$$
M_{ij}=\frac{a}{\pi}\mathbf k_i\cdot\mathbf r_j
=a(2r_{ij}+s_{ij})+2b_i m_j,\qquad r_{ij}\in\mathbb Z.
$$

For off and ffo this integer matrix reduces to the identity modulo two. Its determinant is odd. Thus the two gradients have independent projections and **cannot both run along one fixed axis**, however many turns the primary clocks missed. Several directions or mixtures of waves remain possible. This inference uses no dispersion law.

There is another way to obtain the determinant if all three releases share a known angular frequency $\omega=\pi/T$. Suppose each sign is the exact value of a calibrated real sinusoidal signal on both marks, with the same local sampling times across launches. At one reader the two samples determine both quadratures because the determinant is $\sin(\omega\Delta_j)\ne0$ for an intervening delay $0<\Delta_j<T$. A pair that reverses both samples reverses the whole tone. An unchanged pair preserves it. Comparing each launch to fff therefore gives the same parity argument for the **differences** of gradients from fff, with no rest assumption. Neither the lowest frequency nor a sinusoidal signal follows from the bit counts.

## Exact speed test on two primary patterns

Take only fff at rest and ofo, under the first phase assumptions. Choose a longitudinal axis with known projection $d>0$ to one outer reader and a gradient along that axis. Assume the two positive frequencies obey $\omega^2=\mu^2+c^2 k^2$ with common gap $\mu>0$ and speed $c>0$. Then $L=akd/\pi$ is odd, and subtracting the rest equation gives

$$
q=\left(\frac{cT}{d}\right)^2=\frac{a^2(b^2-a^2)}{L^2}.
$$

The difference of two odd squares is divisible by eight. In lowest terms **the numerator of q must be divisible by eight** and the denominator must be odd. This necessary condition tolerates the fixed clock offsets. An exact $q=1$ fails for all aliases.

Conversely let $q=8A/B$ in lowest terms with $A,B>0$ and $B$ odd. For synchronized primary clocks and projections $-d,0,d$, choose

$$
a=2AB-1,\qquad b=2AB+1,\qquad k=B\pi/d .
$$

Then $b^2-a^2=8AB=q B^2$. Set $\mu=a\pi/T$ and start each central cosine at its minimum. Both reverse on each primary tick. The outer readings agree for the rest mode and reverse relative to the centre for the other. Thus the condition suffices for **these two primary patterns** when the gap is free. It does not predict the intervening samples, additional directions or an independently weighed mass. The [earlier example](../README.md) uses $q=8$.

## Which new reading matters?

The allowed ratios are dense. Take arbitrarily large odd $B$ and round a positive target times $B/8$ to obtain $A$. The error is at most $4/B$, and reducing the fraction preserves the factor eight. A finite precision speed measurement by itself cannot exclude every harmonic.

An independent frequency bound changes this. For example, suppose $0.97\le q\le1.03$ and both harmonics are at most five. For each odd $a<b$ enumerate positive odd $|L|$ while $0.97 L^2\le a^2(b^2-a^2)$. None reaches the interval. Allow seven and $a=1,b=7,|L|=7$ gives $48/49$ there, even with synchronized clocks. These are illustrative calibration choices. The [payment delays](../../independent_time/flight/README.md) include handling and the [work ruler](../../work_ruler/README.md) leaves projection free. Neither supplies this interval. A held test needs an independent bound on missed turns, a speed and projected length on the same records, and evidence identifying one free matter mode.

Run **python3 -IBS read.py** in this directory to verify the records and exact numerical examples.
