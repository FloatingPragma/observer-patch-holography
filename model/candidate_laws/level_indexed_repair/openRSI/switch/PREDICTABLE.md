# Choosing a delay and waiting for an answer

**2a and 2b · implication for [N's forecast](FORECAST.md).** On both enrolled tours the seventh new receipt of N suffices to predict the next terminal currents in the books of W, P and Z. The pair sometimes changes. Can an observer of a reversible diffusion achieve this by varying the delay to its next reading in response to its history?

**A delay chosen before each move cannot do it under the hypotheses below.** A receiver waiting until a target appears can. The distinction matters even if both receivers call every accepted visit one tick. All durations here belong to the proposed explanation of a single receiver's records.

## Finite version

From any point of a reversible finite continuous-time Markov chain, every point in the same connected component has positive probability at every finite positive time. A path can take all its jumps within the allotted time and make no further jump. Each duration can depend on the entire history up to the start of that move. No positive duration can remove the possibility of the original terminal reading. Thus any perfect forecast with even one move left must give the original reading. The changed pairs in the [two books](FORECAST.md) fail this prediction.

## A general version with arbitrary predictable delays

Take a standard Borel space, a probability measure $\mu$ and jointly measurable Markov kernels $P_s$ for $s>0$. Require pointwise composition $P_sP_t=P_{s+t}$ and a strongly continuous reversible semigroup on $L^2(\mu)$, so $P_s=e^{-sH}$ with $H\ge0$ self-adjoint. Start with any distribution absolutely continuous with respect to $\mu$. Keep the same finite terminal readout. The controller can use the current hidden point, its entire past and fresh randomness to select each strictly positive finite delay $T$. Conditional on that information, the next point has law $P_T(X,\cdot)$ or a law with exactly the same null sets. The controller has no further access to future draws. The result holds for any fixed finite number of moves.

There is a measure-theoretic issue here. A null exception for each fixed delay might be selected by an adaptive clock. We first show why the stated assumptions prevent this.

### A split inside a chosen delay

Suppose the current point X has a density. Let $\nu$ be the history measure restricted to $T>b>a>0$, to a bounded range of that density and to any further event known when choosing T. Countably many such restrictions suffice. On this piece the marginal density $h$ of X is bounded. Introduce the intermediate point $y$ at a split $q$ and the remaining length $r$ by
$$
 M(dy,dr)=\int \nu(d\omega)\int_a^b
 P_q(X(\omega),dy)\,\delta_{T(\omega)-q}(dr)\,dq .
$$
Then $M\ll\mu(dy)\,dr$. To see this, let $g_\xi\,d\mu$ be the pushforward by X of $e^{i\xi T}\nu$. Its density has modulus at most $h$. By reversibility the Fourier transform in $r$ has density
$$
 \widehat M_\xi=\int_a^b e^{-i\xi q}P_qg_\xi\,dq,\qquad
 \|\widehat M_\xi\|_2\le \min(b-a,2/|\xi|)\|h\|_2 .
$$
The bound follows by integrating $e^{-(E+i\xi)q}$ for each spectral value $E\ge0$. It is square integrable in frequency. Plancherel gives an $L^2(\mu\,dr)$ density, identified with M by testing rectangles using the indicator of the first set and smooth compactly supported functions in the second variable.

For any $\mu$-null set Z, invariance gives $P_r(y,Z)=0$ for almost every $(y,r)$ under the product measure. Exact composition now gives
$$
 (b-a)\int P_T(X,Z)\,d\nu = \int P_r(y,Z)\,dM=0 .
$$
Thus the next point again has a density. This argument also works on any invariant measurable region with the restricted initial law, as detailed below.

### Which original answers remain possible?

Fix an initial tag set B of positive measure, and put $S=\{P_1 1_B>0\}$. For each fixed $s>0$ the set $\{P_s1_B>0\}$ equals S modulo null sets and contains B modulo null sets.

Here is a proof. For every positive-measure set D,
$\langle 1_D,P_u1_D\rangle=\|P_{u/2}1_D\|^2>0$
because the spectral multiplier never vanishes. Consequently $P_u f>0$ almost everywhere on $\{f>0\}$ for $f\ge0$. Otherwise take D to be a positive-measure subset of the failure where $f$ is bounded away from zero. The positivity sets of $P_s1_B$ therefore increase with s modulo null sets. If $P_s1_B$ vanishes on D it vanishes there at all smaller positive times. Analyticity of $\langle 1_D,P_u1_B\rangle$ for $u>0$ then gives zero at every positive time. This proves equality of the sets.

For fixed $q>0$, $P_q(P_1 1_B)=P_{q+1}1_B$ vanishes off S up to null sets. Hence no transition from its complement enters S in equilibrium. By reversibility none exits S either. Starting with a density supported on S, the intermediate point in M lies in S almost surely. From product absolute continuity, $P_r(y,S)=1$ and $P_r(y,B)>0$ almost everywhere under M. Applying the split identity to every restriction $\nu$ gives
$$
 P_T(X,S)=1,\qquad P_T(X,B)>0
$$
almost surely, even for the adaptive delay. These conclusions and preservation of absolute continuity survive replacement by an equivalent next-point law.

Condition on the initial tag. Iterating keeps the hidden point in S with a density. At the last move the initial tag is still possible given the entire preceding history. A perfect earlier prediction of a changed tag is therefore impossible.

**Why exact kernels matter.** With uniform measure on $(0,1)$ take identity kernels except at $x=s\in(0,1)$ where the kernel sends $x$ to $1-x$. Every fixed-time operator is the identity on $L^2$. Choosing $T=X$ now flips sides almost surely. These kernels fail pointwise composition.

## Control with a stopping rule

Consider an auxiliary register redrawn independently and uniformly on the nine addresses at every visit. Its underlying kernel is reversible. Starting from address $x$, privately draw a target $y$ according to the measured row $T(x,\cdot)$ of the command transfer matrix. Make the target available to the forecaster by the seventh receipt. After the thirteenth receipt accept as the fourteenth the first subsequent visit with address $y$. This takes nine visits on average and succeeds almost surely.

With uniform starts and fresh targets the terminal pairs and triples have exactly the measured law, and the middle prediction is perfect. The target and the filter are supplied. The example matches these comparisons alone and makes no claim to reproduce the actual payment books. It shows how selecting the endpoint after inspecting candidate visits evades the proof. An independent observer counting candidate visits would distinguish this example from immediate acceptance. The enrolled tours give no such independent count of hypothetical rejected visits.
