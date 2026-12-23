# Can the records themselves force this memory rule?

**2a · Observer measurements.** For the middle question along the midpoint of ports 0 and 1, the twelve port directions suffice to force the update on all 144 ordered input pairs, under three operational requirements below. This finite argument assumes no completely positive extension. It uses no entangled auxiliary system and no unmeasured pure input. The [real detector](memory.py) implements the resulting rule with supplied polarizers. The final law remains open.

## A finite selection theorem

Use the [pentagon representation](../return_vote/QUANTUM.md). Its twelve direction probabilities determine a matrix. Let $\rho_j$ denote the represented input of ordered pair $j=(u,v)$. Let $P$ be the plane spanned by the plus and minus rays at the first axis and $C=I-P$. Use the following conditions.

1. For the plane answer, the unnormalized follow-up matrix $B_j$ is positive with trace $q_j=\operatorname{tr}(P\rho_j)$. One can check the trace from the first bit and reconstruct $B_j$ from joint counts with the twelve-direction analyser. Positivity is an explicit requirement on the representation of the follow-up.
2. Two mixtures giving the same twelve input probabilities give identical joint probabilities for the bit and each follow-up direction. This is a finite linear check on tables of probabilities. It excludes using an unobserved preparation tag.
3. On the twelve ordered pairs with $v=R_a u$, the answer is certain and the follow-up has the original twelve probabilities. Here $R_a$ is the native half turn around the first axis $a$.

**Conclusion.** On every one of the 144 inputs, $B_j=P\rho_jP$. Thus the conditional rule is fixed even for inputs for which the answer was uncertain. Neither a prior assumption of repeatability nor a postulated law on every density matrix is needed.

### Proof

The second requirement gives a linear map $L$ on the real span of the inputs with $L(\rho_j)=B_j$. Indeed, take any real linear relation. Its coefficients sum to zero by trace. Separate the two signs and normalize the common sum to compare two mixtures. The twelve-direction reader separates matrices, so their two output sums agree. This proves well-definedness.

Write the native coordinates in the port chart as $X,Y,Z$, so $a=Y$. Take the transverse basis $X,-Z$. For a single port write $t=u_Y$ and $\theta$ for its transverse angle. For $j=(u,R_a u)$ the symmetric input is certain of the plane. In the two pole coordinates its ray is proportional to
$$
 (1+t,-(1-t)e^{2i\theta}).
$$
These projectors span the four real Hermitian directions of the plane. In the $XY$ plane, changing the sign of $t$ isolates the diagonal difference. The averages for opposite $t$ on $XY$ and $YZ$ have opposite real off-diagonals and equal diagonal entries. They span the identity and the real cross term. A port in $XZ$ with both coordinates nonzero adds the imaginary cross term. Hence $L$ is the identity on the plane block.

For any native pair $j$ the pair $j'$ obtained by turning both inputs by $R_a$ is native too. On the symmetric space this turn has opposite phases on the plane and on its complement. Averaging the two inputs erases the cross terms. Thus
$$
 \bar\rho_j=P\rho_jP+(1-q_j)C .
$$
Some $q_j<1$, so $C$ lies in the span. Set $D=L(C)$. It is Hermitian and traceless, since the trace on every input is $q_j$. It need not be positive. Linearity gives
$$
 0\le \bar B_j=P\rho_jP+(1-q_j)D .
$$

It remains to show that $D=0$. Take the four pairs $(u,u)$ with $u$ at ports 0, 2, 4 and 5. Their plane projections have weights $q=(1+t^2)/2$ strictly between zero and one and normalized rays
$$
 (1+t,(1-t)e^{2i\theta}).
$$
Call the four normalized projectors $A_j$. They sum to a positive multiple of $P$ when weighted by $(1+t^2)/(1-t^2)$. In each opposite-$t$ pair the diagonal difference cancels. The transverse directions in the two coordinate planes give opposite real cross terms, which cancel at these weights.

Since $P\rho_jP=q_j A_j$, positivity of the averaged output implies both $\operatorname{tr}(CD)\ge0$ and $\operatorname{tr}((P-A_j)D)\ge0$ for those four pairs. The same positive weights on $P-A_j$ give a positive multiple of $P$. Consequently $\operatorname{tr}(PD)\ge0$. The total trace vanishes, so all these inequalities are equalities. A positive matrix with zero weight on a subspace annihilates it. Each of the four averaged outputs is therefore supported on its one ray $A_j$. Its trace fixes it to $q_j A_j$, forcing $D=0$.

For every pair the averaged output now equals $P\rho_jP$, of rank at most one. Two positive summands cannot have support beyond that of their sum. The two traces are equal, so both outputs are exactly the average. This proves the claim without assuming that the update commutes with the half turn.

## Working backwards to the repair

There is a direct cost in the language of the original detector. Compare two twelve-direction probability tables. Split their difference into odd and even parts under reversal of the signed direction and call these $O_x,E_x$. Give each of the twelve directions equal weight. Among pure two-filter replacements certain of the obtained answer, minimize
$$
 \left\langle O_x^2+5E_x^2\right\rangle .
$$

To see what this measures, write the symmetric input in the Pauli basis as in [the balance calculation](BALANCE.md), with local vector $b$ and symmetric correlation matrix $M$ of trace one. The ordinary outcome at $x$ has probability $(1+2b\cdot x+x^\top Mx)/16$ since its effect is $P_x\otimes P_x/4$. Directly summing the twelve port coordinates gives the second moment $I/3$ and fourth moments $\langle x_i^4\rangle=1/5$, $\langle x_i^2 x_j^2\rangle=1/15$ for $i\ne j$, with the odd terms zero. Hence the two mean squares are $|\Delta b|^2/192$ and $\|\Delta M\|_F^2/1920$. The cost multiplied by 96 is precisely the squared Hilbert-Schmidt distance between the represented inputs.

For pure inputs, minimizing it maximizes squared overlap. For any nonzero answer weight the unique maximizing ray is the normalized projection, by Cauchy-Schwarz. Every symmetric ray can be stored in two polarizers because its homogeneous quadratic factors into two linear factors over the complex numbers, allowing repeated factors and poles. In the plane the minimizing pair is exactly the [equalization rule](MEMORY.md).

**Why five?** In the class of positive relative weights $w$ on the even part, no other choice implements the finite selection theorem. Parameterize a pure replacement on the plane by a unit Bloch vector $r$. The projected input has Bloch vector $r_*$ and weight $q$. On the replacement the longitudinal local vector component is $r_z$ and the transverse correlations are $M_{xx}=-M_{yy}=r_x$, $M_{xy}=M_{yx}=r_y$ in the spin frame. For the incoming pair the corresponding local component and traceless transverse part are $q$ times those of $r_*$. The middle ray has isotropic transverse correlations and the cross terms drop out under the half turn. Up to a constant and scale the cost is therefore
$$
 (r_z-q r_{*z})^2 + \frac w5 |r_\perp-q r_{*\perp}|^2 .
$$
Use the input $(0,0)$ in port indices. Both components of $r_*$ are nonzero and $0<q<1$. At $r=r_*$ the gradient is radial only for $w=5$. Thus even an infinitesimal motion along the plane's sphere improves any other proposed weight. This uniqueness is restricted to that cost family and the stated measurement conditions.

The finite theorem concerns probabilities. The current [compound measurements](sequential.json) test particular axes. They do not measure all the mixture identities or prove positivity of an arbitrary reader. The observer can only make the full comparison with a sufficient set of later settings. The [fresh release](RELEASE.md) explains when additional public words can be retained without changing the detector experiment.

## A follow-up using all twelve directions

Use every corner of 512 new bookings 23129001 through 23129512. The two settings use the balancing and resetting memories after the same first comparison. For the second question choose a port uniformly, require two fresh and independent agreements with its direction on the two retained polarizers and repeat on failure. The probability of a particular direction conditional on success is $(1+u\cdot x)(1+v\cdot x)/(4(3+u\cdot v))$ by the second moment. Release the port of this question and the sign of the preceding bit by the fresh voting rule. These two fields give 24 possible commands. No third column is required.

Check every preparation on a matched witness that retains its earlier inputs. Verify agreement with the release variant on the target answers. This comparison uses replicas. It is an implementation test. It gives no private preparation knowledge to the public observer. At the final question compare the two conditional twelve-direction forecasts given each prepared input and first bit. Require likelihood factors of 1,000 in each direction across the panel and keep the result for the certain subset separately. Reject any forbidden outcome, change of the first bit, unmatched witness, disagreement across recipients or dependence on reversed order. Protect the main calculation with an independent check of the complete table on all 144 input pairs.

Run the finite linear test on the ideal tables. As an adverse control, replace the updated pair after every uncertain success by equal mixing between the two pole preparations and keep every certain input unchanged. Require that this false rule preserve trace and positivity and pass the certain cases while breaking the mixture requirements. No fitted weight or sample estimate enters the exact tests.
