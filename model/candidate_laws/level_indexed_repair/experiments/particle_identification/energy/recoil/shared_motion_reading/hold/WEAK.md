# Can a composite probe tell which release came back?

**Yes, under a specific coupling to the paper's code.** At the fork a single phase forgets the order of the four tickets. A pair of weak probes compared against a reference gives four different probabilities. Six exposed weak inputs suffice for a perfect decision in one ideal trial, and fewer cannot do it in the parallel experiment defined below.

The [ticket records](README.md) come from [level-indexed repair v0.1](../../../../../../RULE.md). The pulse on each ticket, the coherent inputs and the final projector are **supplied**. This calculation tests a proposed detector. The traffic itself never executed these commands. The final law remains open.

## 2a · What the observer could read

Use the fork's own sides. Call the arriving target's side a, the driver's side b and the other exit c. At 1994 the three neighbours are 2011, 1999 and 2037. Decode a receipt by its payer and the local side toward that payer. Its priority slot can differ from its side number.

[The five-level code](../../../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L532) assigns the weak pair a projector $Q_i=(I+m_i\cdot\sigma)/2$ on side $i$. Use the [three gateways](../../../../../../PORTS.md) of one face. Their twisted axes have pairwise dot product $t=-1/\sqrt5$. For a receipt apply six positive clicks of length $\pi/6$ on its side. For an issue apply the inverse. Each complete command is $e^{-i\pi Q_i}=-m_i\cdot\sigma$, its own inverse. Denote the three matrices by $A,B,C$. The most recent command acts on the left.

| Fork tickets in order | Setting | Product $W$ | Half trace of $R^\dagger W$ | Probability |
|---|---|---|---|---:|
| +b −c +a −a | Early | $CB=R$ | 1 | 1 |
| +a −c +b −a | Late | $ABCA$ | $1/5+4/(5\sqrt5)$ | 0.31110835 |
| +a +b −c −a | Joint, a first | $ACBA$ | $1/5-4/(5\sqrt5)$ | 0.02489165 |
| +b +a −c −a | Joint, b first | $ACAB$ | $-3/5$ | 0.36 |

Without a reference, even the entire spectrum of the product misses the early–late exchange. For arbitrary reversible commands with issues acting by inverses, early gives $R=C^{-1}B$ and late gives $A^{-1}BC^{-1}A$. The latter is $(A^{-1}B)R(A^{-1}B)^{-1}$. Every class function agrees. Every commuting representation gives the same product for all four orders. In particular the weak determinant is one in all four cases. The [group and charge result](../../../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L727) restricts possible charges. It cannot pick the payer from this determinant.

Prepare the antisymmetric state $(|01\rangle-|10\rangle)/\sqrt2$ on two **separately addressable** weak inputs. Apply $W$ to one and the fixed comparison $R$ to the other. The squared overlap with the input is $|\operatorname{tr}(R^\dagger W)/2|^2$ by expanding the two terms. That is the probability in the table. Acting on both inputs together by the same command would retain only the determinant. The probability requires repeated trials to estimate. It is invariant under a common change of basis.

To check the entries, write $T$ for half the trace of an even product of the Pauli factors. Moving the first factor past every other factor using $AB+BA=2tI$ for distinct axes, then using cyclicity, gives

$$
T(i_1\ldots i_{2k})=\sum_{j=2}^{2k}(-1)^j(m_{i_1}\cdot m_{i_j})
 T(i_2\ldots\widehat{i_j}\ldots i_{2k}),\qquad T(\varnothing)=1.
$$

The hat omits that factor. Apply this to each pair of words, reversing the first. The three half traces quoted for late and the two joint orders exhaust the distinct relative half traces for all six pairs. Changing to ordinary axes with $t=+1/\sqrt5$ interchanges the late and joint-a probabilities. The cell's exact choice of axes matters even though the directions still span three dimensions.

## A sharp bound for one trial

Fix one input before learning which of the sixty oriented charts is used. It may include an arbitrary reference that never receives the unknown command. Apply the same four-ticket product once in parallel to each of $N$ weak inputs. The final measurement can use the calibrated chart. It has no access to the tickets or intermediate responses. The task is to report early, late or joint with certainty. Adaptive queries and direct inspection of the original book are outside this bound.

**Necessity.** Purify the input, granting access to the purification. Outputs requiring different answers must be orthogonal. For each of the three comparisons with early this requires

$$
\langle\psi| (V^{\otimes N}\otimes I)|\psi\rangle=0,\qquad
 V=R^\dagger W=xI+i\sqrt{1-x^2}\,n\cdot\sigma
$$

in every chart. Here $V$ has determinant one. Average over those charts. A degree $k$ term in $n$ averages to a rotation-invariant polynomial under the sixty turns. Through degree five its restriction to the unit sphere is constant, and odd degrees vanish by parity. This is the [angular theorem](../../../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1877). The twisted copy permutes the same set of rotations. Thus for $N\leq5$ the average is one common polynomial
$\sum_j c_j x^{N-2j}(1-x^2)^j$ with value one at $x=1$. Removing a factor $x$ for odd $N$ leaves degree at most two in $x^2$. The three required nonzero half traces have distinct squares. No such polynomial can vanish at all three.

**Construction.** Use six inputs. For $j=0,1,2,3$ take the symmetric subspace of the first $2j$ inputs and pair the remaining inputs into antisymmetric states. A branch uses a maximally entangled state of that symmetric subspace and a passive reference of dimension $2j+1$. Superpose the branches coherently, with disjoint reference labels and positive amplitudes equal to the square roots of

$$
(w_0,w_1,w_2,w_3)=
(512829,3172575,4328125,2734375)/10747904.
$$

For two words with relative half trace $x$, the passive reference makes the overlap in branch $j$ the normalized symmetric trace. With eigenvalues $e^{\pm i\theta}$, $x=\cos\theta$, summing the $2j+1$ monomial eigenvalues gives $U_{2j}(x)/(2j+1)$, where $U_0=1$, $U_1=2x$, $U_{k+1}=2xU_k-U_{k-1}$. The unused pairs contribute determinant one. The total overlap is

$$
\sum_{j=0}^3 w_j\frac{U_{2j}(x)}{2j+1}
=\frac{(25x^2-9)(125x^2-50x-11)(125x^2+50x-11)}{167936}.
$$

It is one for identical words and zero for every distinct pair. Project onto the four calibrated orthogonal outputs, grouping the last two answers together. A component outside their span is a failure. If each full command differs from its ideal unitary by at most $\epsilon$ in operator norm, telescoping bounds the state error by $24\epsilon$. With ideal preparation and readout the wrong or unassigned probability is at most $\min(1,576\epsilon^2)$. No experimental error rate was assumed.

## 2b · What the result identifies

[Exact arithmetic](weak.py) checks 204 stored four-ticket records, including the marker controls and the undiverted echo tests. They repeat four words. The [independent matrix test](../../../../../../test_clocked_target.py) recovers the twisted axes from the screen adjacency matrix and constructs the six-input state with sixteen passive reference labels in all sixty orientations.

The proposed instrument reads a **local order** already available to the fork. Combined with the long pilot and the paid route, the separated orders predict who funded X. The two joint orders identify the priority and still admit either funding history. No operation on identical command words can select one of those histories. The six inputs are a detector resource. They give no count of constituents of a travelling particle, elapsed proper time or mass.
