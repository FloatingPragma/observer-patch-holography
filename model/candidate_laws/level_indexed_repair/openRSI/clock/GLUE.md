# Can two local laboratories read the shell phase?

**2a and 2b · [PC-002472](https://openrsi.foundation/openrsi-physics/commons/p/PC-002472/) · Conditional obstruction.** In the [pinned concentric model](NESTED.md) a logical joint phase survives Newtonian cancellation. Suppose the two laboratories retain a vacuum gap and can use independent local apparatus, including coherent batteries. Can they read that phase as entanglement? Under the cut conservation and independence conditions below, **no**. Four parity readings have a sharp discrepancy. A second test concerns just one analyzer. The angular reaction at B limits how rapidly A could read a phase even if later transfer across the gap were allowed.

## Count the battery inside the cut

Fix a spherical cut in $R_1<r<S_0$ and include every inner energy store in its mass $M$. The vacuum constraint fixes the same mass throughout a connected vacuum gap. In particular a vacuum tube has constant mass in time as well as radius. This follows from the [spherical mass balance equation](https://arxiv.org/abs/gr-qc/9710089) with zero supply and work. Angular pressure on a static shell does no work across that tube.

Use the following precise quantum extension of this conservation law. Include local auxiliary systems and keep all records. A closed operation with no crossing intertwines every total cut mass projector before and after, including any change of the local store. The projectors may be degenerate. This is automatic for the published diagonal hold. We impose it on added controls. Within one mass sector each laboratory acts on its own systems and can use local memories. Initially there is no shared entanglement conditional on mass. The only joint evolution is the specified static hold. There is no separate shared time register, propagating mode, or control whose clock supplies an extra joint coupling. All records used for the test are readable without shifting total cut mass. These restrictions specify the local account under test. The [endpoint time of an open interval](https://arxiv.org/abs/gr-qc/9403003) does not by itself supply a transfer after gluing.

On the sector $M=\mu$, B at $S_j$ and wall D have
$$
 h_j(\mu)=\mu+b\sqrt{1-2\mu/S_j}-b^2/(2S_j),\qquad
 e_j(\mu)=D[1-\sqrt{1-2h_j(\mu)/D}].
$$
Hence the hold acts as identity on the inner degeneracy times a unitary on B with phases $-c^4 T e_j(\mu)/(G\hbar)$. It cannot entangle the two laboratories **inside that sector**. This remains true if the two inner packets use different battery levels to reach the same $\mu$. Their exterior phases coincide exactly for each $j$.

**A classical replacement test.** Take finitely many mass values. Replace the hold by a sharp mass reading with its outcome discarded, followed by the same exterior phase conditioned on that mass. Every allowed transcript probability stays exactly the same, even for adaptive use and a spectator quantum memory. Indeed, for each retained outcome map $K$ on the enlarged system, $P'_\mu K=K P_\mu$ gives
$$
 K\bigg(\sum_\mu P_\mu\rho P_\mu\bigg)K^\dagger=
 \sum_\mu P'_\mu K\rho K^\dagger P'_\mu.
$$
Move each dephasing forward until it drops out of the final record probabilities. This identity needs no product-input assumption. It explains why the loss of the [logical witness](NESTED.md#what-the-analyzers-report) on measuring mass is diagnostic of an analyzer **outside** this class.

For the local account, in each remaining block conditional product components stay product through local operations and the hold. Earlier classical coordination merely enlarges the shared classical label. Thus one can simulate all later separate readings by first sampling the mass, preparation component and earlier transcript. The same classical simulation applies to a direct integral with measurable conditional preparations and decomposable operations. Integrate their conditional probabilities, without assuming a normal sharp dephasing channel for a continuous spectrum. A local battery can make the two **total** mass distributions overlap or even coincide. Coherences within the overlap see no differential exterior phase, and coherences between masses are inaccessible. Compare [accessible entanglement under local conservation](https://arxiv.org/abs/0807.0064). Here the decisive extra fact is the exact dependence of the exterior Hamiltonian on the same conserved quantity.

## A sharp four-question comparison

Choose settings independently of each other and all shared resources after distribution. Allow no communication from either choice to the other sealed reply. Keep every trial with a binary answer, including any declared failure assignment. Let $s=\sin(\Phi/2)$ for the clock-predicted phase in [NESTED](NESTED.md#what-the-analyzers-report) and $d=\sqrt{1+s^2}$. Compare to the ideal logical state $\exp(-i\Phi Z_A Z_B/4)|++\rangle$, with its known one-probe phases absorbed in the ideal analyzer axes. This comparison needs no physical midway flip. Ask A for $X,Y$ and B for $(X\pm s Z)/d$. In the order $X+,X-,Y+,Y-$ the product means are
$$
 (1,1,s^2,-s^2)/d.
$$
Indeed the $XX,YZ$ means are $1,s$ and $XZ,YX$ vanish. The [CHSH sum](https://doi.org/10.1103/PhysRevLett.23.880), the first three minus the last, equals $2d$. Any local reply table gives at most two, since either B’s answers agree or they disagree. Consequently at least one **probability of equal answers** must differ by
$$
 \eta_*=(d-1)/4
$$
or more. At $\Phi=\pi$ this is 0.10355. The bound is sharp for the four parity probabilities among all shared classical tables. With probability $[1+(1-s^2)/d]/2$ share a fair sign for both B answers and A’s first answer, leaving A’s other answer an independent fair sign. Otherwise give B opposite answers and match A’s second to B’s first, leaving A’s first fair and independent. All four errors are exactly $\eta_*$. No claim of matching each marginal is needed. For fixed analyzer settings use the directly observed signed sum minus two, divided by eight, as a lower bound on the largest parity discrepancy from any local table after subtracting uncertainty in the sum.

Thus arbitrary strictly internal stores cannot implement the ideal comparison by hiding the gap mass. Escapes include changing the mass across the cut, a shared entangled reference at fixed mass, or a separate interaction. A test of such an escape must include its dynamics and records. The result gives no impossibility for general gravitational mediation.

## B's support as a local check on A's analyzer

Now fix B at one occupied site $S$ and use the original two A alternatives with definite $m_i$. At B put $q_i=\sqrt{1-2m_i/S}$, $z_i=q_i-b/S>0$. The junction requires the dimensionless pressure to surface energy ratio
$$
 P_i=(1/(q_i z_i)-1)/4.
$$
It increases strictly with $m_i$. B can infer the gap mass from this single local stress comparison given $b,S$, by taking the positive root of $q_i(q_i-b/S)=1/(1+4P_i)$. A support with an independently calibrated reaction meter is **extra apparatus**. The multiplier in the ideal action has no independent pointer.

Suppose B can optionally read a binary threshold between these two pressures with wrong-tag probability at most $\delta\le1/2$ on each localized input. Suppose also that this comparison can be made jointly with A’s binary analyzer in spacelike separated windows, with neither marginal changed by the other choice on the whole two-dimensional input. This operational compatibility, which a causal completion must check, avoids assuming that anyone actually reads the tag in the interference runs.

For equal A superpositions of the two packets with variable phase, the largest minus smallest probability for A’s positive answer obeys
$$
 V_A\le 2\sqrt{\delta(1-\delta)}.
$$
To see this, let $E_{ag}$ be the joint effects with A's sign $a$ and B's tag $g$. The range is the absolute off-diagonal of $\sum_{ag}aE_{ag}$, since the effects sum to identity. Positivity and Cauchy–Schwarz bound it by $\sum_g\sqrt{p(g|0)p(g|1)}$. With wrong-tag rates $u,v$ this is $\sqrt{(1-u)v}+\sqrt{u(1-v)}$, increasing up to $u=v=\delta$ in this range. This is a [which-path bound](https://doi.org/10.1103/PhysRevLett.77.2154) with the physical tag fixed by the gravitational junction. It is sharp as a compatibility statement. Use amplitudes $\sqrt{p(g|i)}|g,i\rangle$ summed over $g$ on input $i$, symmetric error $\delta$, and measure the second register in the $X$ basis. This construction of joint effects says nothing about a local implementation. If inserting B's meter can change A's event probability by at most $\xi$ on any input, add $2\xi$ to the bound.

The short-window condition can be stated in the labs' own units. Bound A's support inside $R_1$ and its total duration there by $t_A$ on a stationary edge clock, B's by $t_B$ on B’s clock. Use the static gap for the causal comparison, with unchanged radial light fronts up to first contact. Match window centres by separate radar calibrations, allowing a mismatch $\Delta_i$ in gap Killing time. Sufficient for spacelike separation on **each** branch is
$$
 \frac{t_A}{2q(m_i,R_1)}+\frac{t_B}{2q_i}+|\Delta_i|
 <
 \frac{S-R_1+2m_i\log[(S-2m_i)/(R_1-2m_i)]}{c}.
$$
This integrates the fastest radial null path in the gap, with the stationary redshifts converting the two half widths. No synchronization by a scheduler is involved. The bound requires the whole operation including any already distributed controls relevant to the measurement to respect the compatibility premise. If the apparatus changes the light paths, the causal comparison must be redone.

For the [numerical example](NESTED.md#a-check-with-reserved-readings) at $S=4$ the ratio split is $3.13047\,10^{-8}$. With matched centres and $t_B=0.5$ in length units divided by $c$, $t_A<3.50089$ suffices. A hypothetical one-percent tag error would limit $V_A$ to 0.199. No such meter speed or precision is established. A causal theory permitting eventual transfer would still have to explain how the incompatible readings escape this joint window.

[Replay](glue.py) with `python3 -IBS glue.py` checks the static inversion, causal windows, mass replacement with allowed and forbidden mixing, saturating effects, logical projections and optimal local parity tables. It supplies no native operation or actual pressure measurement.
