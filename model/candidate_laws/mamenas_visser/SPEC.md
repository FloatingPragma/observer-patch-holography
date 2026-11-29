# Mamenas-Visser repair law and observer clock

Piotr Mamenas and Maarten Visser’s law assigns a six-level register to each of the 12 ports of an icosahedral cell with 30 seams and 20 faces. Two rank-three projectors $P_0,P_1$ resolve the register into two sectors. A port observer can commit its sector label and later compare it with a second reading. Within either sector the observer can also compare a phase with a prepared reference. [Implementation](candidate.py) · [Port calibration](../../experiments/mamenas_visser/README.md#declared-construction)

## A booked seam

For port $p$, let $v_p$ be its unnormalized icosahedral coordinate, $\widehat v\,x=v\times x$, and $\sigma$ replace the golden ratio in the coordinates by its algebraic conjugate. The proposal allows a Hermitian $Q_p$. The registered experiments use $Q_p=0$. On an ordered seam $e=(a,b)$, set

$$
D_p=\operatorname{diag}\!\left(\widehat{v_p/2}+iQ_p,\ \widehat{\sigma(v_p)/2}\right),
\qquad \Gamma_e=\tfrac12(D_a+D_b),\qquad \Delta_e=\tfrac i2[D_a,D_b].
$$

Before service, the observers measure SWAP signs on independent pairs of copies from stocks $aa,bb,ab$. The mean signs give $\operatorname{tr}\rho_a^2,\operatorname{tr}\rho_b^2,\operatorname{tr}(\rho_a\rho_b)$. Their combination estimates the squared contrast $\Phi=\|\rho_a-\rho_b\|_{\rm HS}^2$. The observer publishes $s=\sqrt{\Phi}$, using the estimate clipped to $0\leq\Phi\leq2$ for a finite bank, and holds the recorded setting fixed during service. At $\theta=\pi/5$ the operators are

$$
H_{e,s}=is\Gamma_e+s^2\Delta_e,\qquad W_{e,s}=\exp(i\theta H_{e,s}),
\qquad K_{e,k}=W_{e,s}P_k .
$$

The unobserved one-port channel is $\mathcal T_{e,s}(X)=\sum_k K_{e,k}XK_{e,k}^\dagger$. Each addressed endpoint receives that channel, so the two-port operation is $\mathcal T_{e,s}\otimes\mathcal T_{e,s}$ at the shared setting. The Hermitian generator gives a unitary $W_{e,s}$, and $\sum_k K_{e,k}^\dagger K_{e,k}=I$. Re-estimating the contrast when the source changes describes the larger measurement-and-feedback experiment. [Fixed-contrast proof and mixture test](../../experiments/mamenas_visser/README.md#fixed-contrast-and-mixture-consistency)

## A committed record

For a sharp public outcome $E$ with projector $P_E$ on the delivered register $X$, the probability is $\operatorname{tr}(X P_E)$. A positive-probability outcome delivers $P_E X P_E/\operatorname{tr}(X P_E)$ to the next reader. Because $W_{e,s}$ preserves each registered sector, a committed sector label repeats with probability one for every real contrast in the booking range. A phase-sensitive measurement within that sector can still change with the seam orientation and contrast. [Repeat measurements](../../experiments/mamenas_visser/README.md#committed-records) · [Two-defect persistence](openwave/row_04/README.md)

## A clock made from shared records

Let $b_j\in\{0,1\}$ be the accepted repair bit published at opportunity $j$ by the Interval Echo observer. The experiment supplies a listener that applies the same fixed $W_{e,s}$ to an enrolled triplet on a one and holds on a zero. After the word $b_1,\ldots,b_m$, the hand has undergone $W_{e,s}^{\,n}$ with $n=\sum_j b_j$. A superposition of two generator levels with gap $\Delta h$ therefore advances by $n\theta\Delta h$ radians modulo $2\pi$. On separately prepared copies, two calibrated detector settings read the cosine and sine of this phase.

The discrete tick and the sampled continuous hand refer to the same public event. Reading the phase alone requires a rate calibration and a range that resolves its winding. The registered generator specifies fractional exposures. Whole-tick records alone also admit generators that differ by an integer turn per tick. A modular-time interpretation further requires an appropriate reference population on the measured modes. [Reunion and half-tick controls](../../experiments/mamenas_visser/README.md#interval-echo-clock-comparison) · [Field and modular calibration](../../experiments/mamenas_visser/CLOCK_FIELD.md)
