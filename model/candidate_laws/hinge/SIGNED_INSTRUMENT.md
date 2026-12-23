# What the signed checks measure

[Hinge](README.md) · [Signed memory](memory.py) · [Exact calculation](signed_instrument.py) · [Tests](test_phase_and_instrument.py) · [Counts](records/signed_instrument.json)

**Two cells sharing a helper can check a joint parity while leaving phase information intact.** Reading their separate answers and keeping the parity gives the same probabilities but a different next reading. A further test after a successful parity check predicts a Bell combination of $14/5$.

**2a · OPH-02, OPH-03 and OPH-05.** These finite calculations use the supplied signed memory of Hinge. The final law has not been found. The experiment supplies the preparation, the choice of X, Y or Z at each end of a neighbouring link, the sequence and the comparison of the reported signs. This tests the commands accepted by `memory.check` on adjacent cells. A screen with only one fixed pair of axes per link would need a separate realization of these choices. Settlement and the packet wave do not generate this signed memory. The [$63/25$ prediction on the T records](BELL.md) belongs to a different protocol.

## The prediction for neighbours

Use cell 0 as a helper. Its three neighbours are data cells 1 and 2 and flag cell 5. Cell 8 beside 2 assists only with the later local readout. The labels are those of the level-zero screen array. A clock counts the questions involving that cell. Each party keeps its signs in issue order. The experimenter groups the complete sign histories and supplies the herald before choosing any later settings. The test enumerates exact joint probabilities. It establishes no passage time for delivering the herald.

Prepare a sharp Z answer each on helper and flag. For data cell $j=1$, then $j=2$, issue the following three checks in order.

1. Ask $X_0Z_j$ with answer $u_j$.
2. Ask $Y_0X_5$ with answer $v_j$.
3. Ask $Z_0$. Continue only if its sign flipped from $r_j$, the value before this block.

If either block fails, record the failure and end this preparation. After two flips, ask $Z_5$ again. A flag matching its initial reading heralds success. The two data cells each participated in one weak check. In this protocol the helper's seventh check and the flag's fourth check finish the preparation. Report
$$
 \sigma=-h_1h_2,\qquad h_j=r_j u_jv_j .
$$

The probability of success is **$32/625$** for every data preparation. Given success, this is exactly the sharp parity measurement of $Z_1Z_2$, including the change of memory within each two-dimensional result space. This is a heralded measurement. The unsuccessful records have nonzero weight and are accounted for.

**Control.** Start both data cells with sharp X answers $+1$. Both parity signs occur equally often. After success the two X answers always agree, for either parity. If instead the cells ask Z separately and group the two replies by their product, both parities still occur equally often, but the next X answers agree with probability $1/2$. The two methods have the same parity effects for every data input. Their branch operations differ.

## Why the full finite sign record has an effect

For analysis represent a comparison word Q by the corresponding tensor product of Pauli matrices. This uses the quarter-turn multiplication table of the signed rule. For n cells put
$$
 T(c)=2^{-n}\sum_Q c(Q)Q,\qquad \operatorname{tr}T(c)=c(I).
$$
The blank has $T=I/2^n$. For issued word A, support size k and report w, the integer update obeys
$$
 T(c_w)=(kI+wA)T(c)(kI+wA).
$$
Indeed, for a commuting Q the cross terms add to $2kwAQ$ including its orientation sign. For an anticommuting Q they cancel and the conjugation term is $-Q$. This proves the identity on every word, for arbitrary spectator cells. The sparse implementation need only visit nonzero inputs and their compatible products with A.

Both branch traces sum to $2(k^2+1)c(I)$. The exact fraction returned by the signed rule is therefore the trace of the branch on $T(c)/c(I)$ with operator
$$
 K_w=(kI+wA)/\sqrt{2(k^2+1)} .
$$
The two effects sum to I. Induction proves positivity for every reachable nonempty history. An impossible outcome has zero output on this input and is never used as a new normalized input.

For any finite adaptive question tree let $K_s$ be the product in time order, last operator on the left. The effect of a collection of complete records S is $\sum_{s\in S}K_s^\dagger K_s$. The product of the issued probabilities telescopes to the trace against this effect. Disjoint alternatives add, all leaves sum to I and equal effects on different trees have equal probabilities on the same input. This verifies the equal-effect requirement on the issued domain of the [event-algebra theorem](../../../Lean/EventAlgebra/OperationalBornBridge.lean#L127-L137). The primitive rule already supplies the signed products, branch coefficients and normalization.

For a primitive sharp check $k=1$, $K_w=(I+wA)/2$ is a projection P. The actual branch is completely positive, has effect P and fixes every input supported in P, including coherent superpositions and entanglement with unasked spectators. These are the premises of the [finite Lüders selection theorem](../../../Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean#L430). Here they follow by direct calculation of the supplied map. The result applies before any reset. Forgetting which suboutcome occurred does not in general give this update for a coarser event.

## Why parity succeeds

Given the initial Z answer r at the helper, the two weak checks and third sharp check give the following operators on data and flag, up to a common phase in each branch.
$$
 \text{same}:\ (4I-i r u v Z_jX_5)/10,\qquad
 \text{flip}:\ (uZ_j+i r v X_5)/5 .
$$
Each fixed $u,v$ has same weight $17/100$ and flip weight $2/25$, independent of the data and flag. These weights include the two weak replies. With two flips, projecting the flag back onto its initial Z gives
$$
 \frac{u_1u_2}{25}\big(Z_1Z_2-h_1h_2 I\big).
$$
For each fine success history the branch operation is $4P_\sigma\rho P_\sigma/625$, where $P_\sigma=(I+\sigma Z_1Z_2)/2$. Exactly eight choices of the four weak replies produce each parity. The total success effect is $32I/625$. The operation given success therefore fixes every input certain of the reported parity. The algebra is unchanged with additional spectator cells.

## Independent late questions

On an X-positive pair prepared as above and heralded with parity $\sigma$, the data have $XX=1,\ ZZ=\sigma,\ YY=-\sigma$ in expectation, with zero one-cell means. Choose independent binary settings **after** the herald. The setting choices are external. The calculation conditions on each choice explicitly. Cell 1 asks either Z, multiplying its answer by $\sigma$, or X. Cell 2 receives setting $b=\pm1$ and uses the following procedure.

1. Cell 8 asks Z with answer t, checks $Y_2X_8$ with answer u and asks Y with answer s.
2. Take $h=-tus$. If $h=b$, cell 2 asks Z. Otherwise it asks X and multiplies its answer by b.

Cell 8 starts blank. The eight triples $t,u,s$ are equiprobable, with conditional rotation $(2I+i hY_2)/\sqrt5$ on cell 2. Thus the average measured observable is $7(Z_2+bX_2)/10$. The conditional means for the two hands are different. Both hands and all subsequent outcomes count. The correlation table, with columns $b=+1,-1$, is
$$
 \begin{pmatrix}7/10&7/10\\7/10&-7/10\end{pmatrix}.
$$
Each marginal is fair. The first three entries minus the fourth give $14/5$. Placing cell 1's one question at any of five cuts among the four questions at 2 and 8 preserves **every** fine joint probability. Any common table of preassigned local answers with independent settings on the heralded ensemble would obey the bound 2. For each row of that table exactly one of the sum and difference of the two answers at cell 2 vanishes and the other has magnitude two. Averaging cannot exceed that bound. The public implementation updates a shared dictionary. Independent physical setting generation, the local implementation of that dictionary and exclusion of record exchange outside the protocol remain open.

## Checks and the remaining effect domain

The calculation verifies all 19,968 word, test and sign combinations on the four-cell star, then enumerates 3,072 positive-weight preparation leaves for 64 cases. The product preparations $X+,Y+,Z+,Z-$ at each data cell span the Hermitian inputs. Both helper signs and both flag signs are covered. Of the 3,072 leaves, 896 are successes. The probability $32/625$ comes from summing their weights separately for each input. All eight combinations of settings and parity are checked at five order cuts, totaling 1,280 late record branches. The matrices in the checks have dyadic Gaussian entries with small integer numerators. All matrix comparisons are exact, and the probabilities are rational fractions.

For these commands with deterministic adaptive choices and no additional random mixing, the exact finite effect domain is countable. Even granting arbitrary finite programs built from these questions, finite adaptive trees cannot provide *every* complex effect. For example on a blank input a finite tree has rational probabilities. The scalar effect $I/\sqrt2$ would require an irrational one. There is a stronger positive result about approximation in [the effect-domain argument](SIGNED_EFFECTS.md). Closure, the identification of its limit experiments and the physical origin of the signed rule are distinct requirements.

From the repository root run

```sh
python -m model.candidate_laws.hinge.signed_instrument
python -m pytest -q model/candidate_laws/hinge/test_phase_and_instrument.py::test_signed_parity_and_all_late_settings
```
