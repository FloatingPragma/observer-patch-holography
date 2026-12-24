# Can we correct all the messages and keep the clock?

[Hinge Votes](README.md) · [Native experiment](INTERFACE.md) · [Port commands](native_hand.py) · [Exact checks](test_gateway_algebra.py) · [Scorecard](SCORECARD.md)

**Any two distinct nonopposite gateways generate the whole installed response by commutators.** On the hand as prepared, even one positive message acts exactly like a free turn. On the full carrier, a decoder that perfectly corrects every unknown sequence of up to sixty signed pulses on two nonopposite gateways must also undo a free turn. A record of the signs changes the problem. The [stopped hand](INTERFACE.md#when-the-hand-stands-still) gives a second way to distinguish the causes on a prepared patch.

This is a finite result about a supplied response on the Hinge Votes receiver. The final law remains open.

## 1 · What generates the response

Each home uses the same [Fold motor](../fold/instrument.py) on the two probe columns and on the hand. Its twelve generators on thirteen complex coordinates are $D_i=A_i+\phi B_i$ for integer matrices $A_i,B_i$ and $\phi^2=1+\phi$. A setting $v$ gives $D(v)=\sum_i v_iD_i$. By the [bracket identity](../fold/PROBES.md#supplied-command-and-exact-turns),

$$
[D_i,D(v)]=D(M_i v),\qquad M_i=(D_i)_{0:12,0:12}.
$$

Start with the two coordinate vectors of a pair of ports. At each step prepend either generator to each previous bracket by applying its $M_i$. Keep the span of every column reached so far. The [check](test_gateway_algebra.py) gives the ranks below. Length counts all generators in a bracket, so a single generator has length one.

| Pair | Number | Length 1 | 2 | 3 | 4 | 5 | First length containing the uniform setting |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Nonopposite | 60 | 2 | 3 | 5 | 8 | 12 | 5 |
| Opposite | 6 | 2 | 2 | 2 | 2 | 2 | Never |

Opposite axes commute. The other pairs reach all twelve dimensions. By the Jacobi identity, brackets with the first entry a generator span all bracketings at that length. In particular four factors cannot produce the uniform setting by linear combinations of brackets. This lower bound concerns bracket length only.

To compute the exact rank of $A+\phi B$, take half the rational rank of the block matrix with rows of blocks $(A,B)$ and $(B,A+B)$. It represents the same map in the rational basis $1,\phi$. The rank over $\mathbb Q(\phi)$ equals the real rank since the nonzero minors stay nonzero. A second calculation takes commutators of the full matrices for pairs $(0,1),(0,2),(0,3)$, representing adjacent, next-nearest and opposite axes.

Every home on the three tested spheres has at least two generating pairs among its three gateways. The counts of homes with all three pairs generating are 20 of 20, 56 of 80 and 216 of 320. These are counts on the supplied [atlas](../fold/screen.py).

## 1 · The gauge implication on this apparatus

The [four conditions](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L260-L280) apply to the real command family installed here. The [tests](test_interface.py) call the motor's exact coefficient checks. Its generators are independent and skew on complexification, the bracket identity covers all 144 ordered pairs, and opposite settings generate the sixty proper turns by the [pentagon calculation](../fold/PROBES.md#supplied-command-and-exact-turns). Acting on several columns by the same generator preserves its kernel, brackets and conjugations. This applies the [gauge theorem](../fold/GAUGE.md) to the same hardware used for the messages and the clock.

In particular the angular block has rank eleven as a map on settings. Injectivity and the bracket formula identify its kernel with the centre, spanned by $C=\sum_i D_i/12$. The invariant trace form gives compact type. Of the compact simple dimensions up to eleven, 3, 8 and 10, only $3+8$ accounts for the remaining eleven dimensions. Thus the installed Lie algebra is $\mathfrak u(1)\oplus\mathfrak{su}(2)\oplus\mathfrak{su}(3)$.

This implication uses the actual continuous motor. The signs in a journal alone do not identify it. The [alternative response](../fold/PROBES.md#what-the-signed-commands-leave-open) illustrates that limitation. Matter transport, a global group and measured couplings remain separate questions.

## 2a · What a blind correction would erase

Fix two nonopposite axes $i,j$ and the supplied hold $T=1.6309682414-\phi$. Allow either sign of each pulse $U_k=\exp(TD_k)$. A word is a product of pulses, including the empty product. The following is an upper bound on the length needed for an obstruction. It does not assert that every such word occurs in the journal protocol. The [test on reachable histories](CUT.md) uses only the first two or three versions and allows one comparison across a boundary.

1. The absolute row sums of each skew generator are at most 12. Its eigenvalues $ix$ have $|x|\le12$. Since $0<T<0.013$, distinct $x$ give distinct $\exp(iTx)$. Interpolate the values $ix\exp(6iTx)$ on those points by a polynomial of degree at most twelve. Diagonalizing the generator gives $D_k=U_k^{-6}p(U_k)$. Thus each generator lies in the complex linear span of signed words of length at most six.
2. Expand the length-five brackets in the table as sums of products. It follows that $C$ lies in the word span through length thirty. The equal setting acts only on the plane of the hand and satisfies $C^3=-12C$. Consequently $\exp(TC)$ is a quadratic polynomial in $C$ and lies in the word span through length sixty. A linear combination of words need not itself be a realizable sequence.
3. Consider any quantum encoding and recovery with Kraus operators $V_a$ and $R_b$, using the same recovery for every word. An unaffected auxiliary space is allowed by tensoring every word with its identity. Suppose recovery gives back every encoded input as the original logical state after every word through length sixty. For a pure logical input $\psi$, each $R_b W V_a\psi$ must lie in the line of $\psi$. Indeed the recovered rank-one density is a sum of the positive outer products of these vectors. By linearity this inclusion holds for the free turn too. The turn is unitary, so preservation of trace fixes the output to the same pure state. Mixtures follow by linearity.

This proves a restriction on exact recovery of arbitrary unknown pulse histories. The quantum channel in the argument is a proposed remedy. The experiment assumes no quantum code. For the actual hand starting on the last axis, all generators already agree on its two-dimensional plane. A positive pulse and a free turn are indistinguishable there even before rounding. Conditioning on the delivered signs, using a separate wave reading, restricting the allowed errors or retaining other measurements escapes the blind recovery premise.

~~~sh
python -m pytest -q model/candidate_laws/hinge_votes/test_gateway_algebra.py model/candidate_laws/hinge_votes/test_interface.py
~~~
