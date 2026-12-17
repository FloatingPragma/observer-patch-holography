# When two independent readers give one area slope

**2a · Matched offers.** Use the [same sharp offers](JOIN_PLAN.md) for the AC path record and [H's first-disclosure journal](../inclusion/README.md). Keep the slot when reading the prefix. On a fixed finite grid the comparison is between a signed variation of occupied visits and the entropy derivative of that public record. A change of frequency, path selection, clock or disclosure settings during the derivative would introduce extra terms.

**2b · Conditional prediction.** Let $C=-\delta A|_V/(8\pi a^2)$ be the normalized contraction on the corresponding fixed-volume region. With the calibration and quadrature below [Balance.lean](Balance.lean) proves
$$
 C\ln 2=\frac{\sin\theta}{\theta}\,\delta S_{\rm prefix}.
$$
The proof uses the actual [prefix theorem](../inclusion/Journal.lean) and [conductance theorem](Flux.lean). It assumes no entropy law for the relay.

## From visits to H's record

1. Launch $i$ has fixed frequency $\lambda_i$ and active probability $p_i(t)$ with $p_i(0)=1/2$. Write $v_i=\lambda_i p_i'(0)$. Set $I_{ei}=1$ if the launch starts on or inside the inner station of edge $e$, zero otherwise. Paths stop beyond the edge. For an individual path let $g(j)$ indicate that the path is still on the inner side at its $j$th station. Each outward crossing contributes $+1$, inward $-1$, and waits zero. The sum of $g(j)-g(j+1)$ is $I_{ei}$ by telescope. Thus the signed mean net crossings are $J_e=\sum_i I_{ei}v_i$. A source on the outer side may make many visits without contributing net flux.
2. With signed pre-stop mean visits $V_0,V_1$ and conditional step probabilities $Q_+,Q_-$, the net is $V_0 Q_+-V_1 Q_-$. Detailed balance gives $c_e=\pi_0 Q_+=\pi_1 Q_-$. Normalize by $\pi_j H_j=V_j/(kT)$. Then $c_e(H_0-H_1)=J_e/(kT)$. For the long-survival law, the [finite spacing calculation](FLUX.md) gives $m_e=(H_0-H_1)/(F_1-F_0)=(\sin\theta/\theta)J_e$. These are current and gradient.
3. Use $g_R(r)=[1-N(R)/N(r)]_+/R$ with $N(r)=\sqrt{1-r^2}$ and $w_e=g_R(r_{\rm left})-g_R(r_{\rm right})$. If $m_e$ is constant on each interval then the [geometric variation](../scatter/CUTS.md) gives $C=\sum_e w_e m_e$ by integration by parts. This holds for affine interpolation of $H$ in $F$. A measured secant alone averages with $dF$, whereas this integral weights by $-dg_R$. Other interpolations require their own check.
4. The edge tail telescopes to the launch's weight $b_i=\sum_e w_e I_{ei}$ since $g_R$ vanishes at the rim. The theorem tail proves this on consecutive nodes. Interchanging the two finite sums gives $C=(\sin\theta/\theta)\sum_i b_i v_i$ by cut.
5. Let $a_{ji}$ be the conditional launch weights within first-disclosure slot $j$ and $m_j^{\rm slot}$ its fixed probability. The remaining check is $\sum_j m_j^{\rm slot} a_{ji}=\lambda_i b_i$ for every launch. Then Journal.prefix_rate gives $\delta S_{\rm prefix}=\ln2\sum_i b_i v_i$. The theorem matched identifies its derivative with the contraction above.

## Matching and finite corrections

If the geometric weights are $\tilde b_i$ while H uses $b_i$, the right side needs the additional term $(\sin\theta/\theta)\ln2\sum_i(\tilde b_i-b_i)v_i$. In the [joined comparison](join.py) the centre launch starts at station one and the constant core value of $H$ gives zero mass inside it. Consequently the weight shortfall at $R=3/4$ and $n=24$ is $g_R(0)-g_R(\sin(\pi/48))=0.00189230$. An extrapolation of nonzero mass all the way to the origin would remove this shortfall but would make the first variation of the central proper length divergent. The finite core avoids that assumption. Finite tickets, survival depth and noisy gate and station estimates also require their own errors. In particular finite conditioning changes the edge factors as in [finite_drop](FLUX.md). No measured slope has to be fitted to remove one of these differences.

For arbitrary source weights, an additional mass error $e_e$ on edge $e$ changes $C$ by at most $\sum_e |w_e|e_e$. This allows the same comparison with propagated station errors instead of exact calibration.

The status of the AC experiment is given in the [replay](AUDIT.md). The spatial ruler, station correspondence, area quadrature and normalization of the reference are hypotheses. This comparison establishes neither proper elapsed time nor physical gravity without those identifications.
