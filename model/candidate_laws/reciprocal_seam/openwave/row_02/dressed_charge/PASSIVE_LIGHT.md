# Can an unobserved light line carry the missing work?

**None of the six directed deliveries balances one incoming quantum on this aperture without another source or sink of work.** Even giving the receiver all 26 stationary energies of the two-marker apparatus, the smallest absolute mismatch exceeds 0.00911 energy units. The test allows any outgoing population of the measured light modes. It also checks the separate clock phases.

[Bernhard’s light comparison](../light_balance/README.md) · [Calculation](passive_light.py) · [Independent spectra and timing controls](test_passive_light.py) · [Receiver spectrum](MARKER_TURN.md#find-the-line-without-supplying-a-spin-state)

## Define a passive comparison

Use `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The code checks the [light receipt](../light_balance/light.json) by digest and recomputes its six rates. A (1553752664), B (1553752667) and C (1553752665) compare one lower with the neutral partner held at 1553752688. Keep the three surveyed hexagons and the original static calibration. An arrival from A to B, A to C or B to C raises the static cost by $1/28$, $25/112$ or $3/16$, respectively. Reversing the direction reverses this sign.

On new comparison copies let the initial chamber be on its one-stock ground line. Allow any one-stock line at the destination. Use the same unit exchange calibration and the same load gain in both chambers. The common contact term $5g$ cancels. Allow also the entire [coupled spectrum](MARKER_TURN.md), granting every destination line even when a selection rule would remove it. In this more permissive test use separate auxiliary marker registers with no additional energy, avoiding use of a receiver port for two purposes. This enlarges the set of possible final energies. No assumption about a transition amplitude into a particular line is needed.

For a passive balance the incoming and outgoing free records must account for the entire energy. The supports return to their initial work readings and the interaction energy vanishes at both ends. Include all photons on both measured spacings, including the two independent high directions. A changed backing, another mode, kinetic motion outside the allowed spectrum or an active controller would change this test.

## One incident quantum

Write $\delta$ for the signed static cost and $K$ for a final chamber energy above its ground line. In the conserved field quadratic the spacings are
$$
\Omega_4=4\sqrt2/3,\qquad \Omega_7=\sqrt{203}/6.
$$
For incident line $i$, count $j$ low and $k$ high outgoing quanta. The uncompensated energy is
$$
W=\delta+K+j\Omega_4+k\Omega_7-\Omega_i .
$$
For $j+k\ge2$ it exceeds $2\Omega_4-\Omega_7-25/112>1$. For zero and one outgoing quantum isolate every root of the two integer characteristic polynomials and the two spacings in rational intervals of width at most $10^{-12}$. Minimize the absolute difference over both directions, both incident lines and every destination line. The [test](test_passive_light.py) repeats the comparison using the actual Fourier sectors of the marker instrument.

| Route | Ordinary receiver minimum | Coupled minimum | Closest coupled reading |
|---|---:|---:|---|
| A and B | 1/28 | 0.00911762 | B to A, low to vacuum, $K=1.912215$ |
| A and C | 25/112 | 0.01469145 | A to C, high to vacuum, $K=2.136729$ |
| B and C | 3/16 | 0.01446661 | C to B, high to low, $K=0.690983$ |

The minima in the enlarged spectrum are given to eight decimal places. They bound the mismatch even when the light or matter detector fails to resolve the final mode.

## Any finite incident population

The same exact obstruction extends to arbitrary finite photon counts with the same initial chamber. The following algebraic argument does not use a photon cutoff.

Let $s=\sqrt5$, $u=\sqrt{(5+s)/2}$ and $F=\mathbb Q(s,u)$. All chamber eigenvalues lie in $F$. For the quartic factors of the [integer spectrum](MARKER_TURN.md#find-the-line-without-supplying-a-spin-state), put $v=s/u$. Up to signs the roots are $u,v$, $su,sv$, and $(1+s)u/2,(s-1)v/2$. The quadratic roots lie in $\mathbb Q(s)$.

Every element of $F$ with rational square lies in $\mathbb Q(s)$. Indeed $u^2$ has norm 5 down to the rationals and cannot be a square in $\mathbb Q(s)$. If $(a+bu)^2$ is rational with $a,b\in\mathbb Q(s)$ then $ab=0$. For $b\ne0$ its norm would be five times the square of a nonzero rational, impossible for a rational number's norm. In $\mathbb Q(s)$ a rational square of an element is either a rational square or five times one. Thus none of $\sqrt2,\sqrt{203},\sqrt{406}$ belongs to $F$.

A nonzero integer multiple of just one spacing is therefore outside $F$. If a sum of two nonzero integer multiples belonged to $F$, squaring it would put $\sqrt{406}$ in $F$. Only unchanged totals on each spacing remain possible. But then the chamber must absorb $-\delta$. Its first positive energy exceeds 0.373, while $0<|\delta|\le25/112$. This excludes exact balance. The one-photon numerical margin need not hold for arbitrary incident counts.

## What the actual switches supply

Return to the six [reported joint events](../light_balance/README.md#what-is-counted) with stationary stocks, so $K=0$. Each row below is a separate input preparation. For an incoming free energy eigenstate, a joint bin of probability $p$ and energy change $W$ contributes $pW^2$ to the mean squared energy change. Thus the root mean square change over **all** outcomes is at least $\sqrt p\,|W|$. Positive and negative events cannot cancel this bound. This is a work requirement for the stated system boundary. The location of the compensating work in a larger apparatus would need its own measurement.

| Delivery | Light | Signed change | Lower bound on root mean square change |
|---|---|---:|---:|
| A to B | High to vacuum | −2.338920 | 0.35969 |
| A to B | Vacuum to high | +2.410349 | 0.36851 |
| A to C | High to low | −0.265802 | 0.00708 |
| A to C | Low to high | +0.712231 | 0.01881 |
| B to C | High to low | −0.301516 | 0.00312 |
| B to C | Low to high | +0.676516 | 0.00696 |

## A separate test with the observers’ clocks

On the measured field step the free phase factors are algebraic, with positive-angle representatives $(7+4i\sqrt2)/9$ and $(11+i\sqrt{203})/18$. Their arguments $\theta_i$ differ from $\Omega_i/3$. An exact free-step intertwiner can connect only equal phases. For any finite photon counts their ratio is algebraic. The compensating matter phase $\exp(i(\delta+K)/3)$ is transcendental because the exponent is nonzero algebraic, by the [Hermite–Lindemann theorem](https://www1.cmc.edu/pages/faculty/lenny/papers/GNT_lecture_notes.pdf#page=142). This rules out an exact match even allowing whole turns. This phase argument assumes free chamber evolution for one third exposure per local field record.

There is a finite control using the original pulses. Give the pulse word $L$ possible start times on the participating clocks with the same total duration. Take an equal coherent superposition of starts and compare the final time control to its initial direction. For the selected light event the contribution of start $r$ carries the additional phase $r\alpha$, with $\alpha=\delta/3+\theta_{\rm out}-\theta_{\rm in}$ and zero angle for vacuum. The joint success probability is
$$
p\left|\frac{1}{L}\sum_{r=0}^{L-1}\exp(ir\alpha)\right|^2 .
$$
For $L=1024$ all six calculated probabilities fall below $4.2\times10^{-8}$. Copy the start into another record and the result is $p/L$. Giving the controller an exact compensating phase restores $p$. This last intervention supplies the missing phase. All rates here are calculations on replica instruments. No new photon counts are attributed to the archive.

These tests exclude inferring a free recoil mass from the standing lines on this finite apparatus. A larger freely recoiling system with independently measured momentum and a closing work account remains outside the exclusion.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.passive_light
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_passive_light.py
~~~
