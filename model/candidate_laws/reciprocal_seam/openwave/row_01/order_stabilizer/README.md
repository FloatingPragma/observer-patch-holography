# Which weak turn leaves a product unchanged?

**A partner's report picks out one direction. The other report picks out a different direction.** When the observers keep all conversions together, every nonzero weak turn changes their comparison. A phase on the electric link agrees with the direction picked out by one of the two reports. Changing the electric write to carry two halves leaves all 576 material comparisons per report unchanged.

This is a test for [OW-01](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L101). The observer needs an integer charge and an exclusion of two sharp halves. [Issue 783](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) accepts other ways to the reading. The [M10.2 review](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/openwave/xperiments/m10_oph/research/findings/m10_2_maintainer_review.md#5-the-three-rows) excludes a unit supplied by the carrier. The present experiment identifies a conditional mechanism and an open premise. **Local Partial, expected 🚧, filing on hold.**

[Design and choices](DESIGN.md) · [Sharp Collider replay](source.mjs) · [Coherent calculation](measure.py) · [Return probabilities](readings.json) · [Finite implication](WeakOrder.lean) · [Tests](test_order.py)

## The observation

The Level 202 radius-3,000 camera records a double at A, owner 1569405423, facing a vacancy at B, owner 1569405422. Their rank-eight service records are 18 and 24. At A's later rank-30 service with C, owner 1569405421, the records are 1 and 4. A now has one stock and C remains vacant. Their ordinary comparison returns it to A. Ranks identify the order of bookings. They measure no elapsed time.

On fresh replicas the Collider replays the conversion, including both signs and both private coins. Each term has weight ¼. B reports its original weak label 4 or 5, each with probability ½. No electric report enters that selection. A and C coherently split their order, A applies two signed material port pulses to whatever is home, and they undo the split. A and C report which end is occupied. Comparing their answer with B's report is enough to find the silent directions.

| Partner report | Spectrum relative to both partner reports together | Silent turn on A's two weak labels, up to scale |
|---|---|---|
| 4 | 0, 1, 1, 2 | diag(−1, 0) |
| 5 | 0, 1, 1, 2 | diag(0, −1) |
| Both together | 1, 1, 1, 1 | None |

The spectra describe four independent weak turn directions. A zero means no change at all along that direction. Making a copy of which end was occupied halfway through removes the comparison. Every return probability then becomes ½, including idle. The splitters, pulse programme and readout are supplied. The archive records the source and the contacts. It contains no trials of this interferometer.

## Why the comparison sees a vector

Let $x$ be the normalized weak product at A given the report at B. Write $S$ for the whole exchange including both facing copies of its signed change. The supplied splitter is $(I-iS)/\sqrt2$. During the two turns $U$ at A the path through C has a vacancy at A. In that path the inverse exchange puts the stock back and exactly reverses the flux shift. With the free field parked, the amplitude vector for return to A is $(Ux+x)/2$. Thus

$$
P_A(U)=(1+\operatorname{Re}\langle x,Ux\rangle)/2, \qquad
1-P_A(U)=\|(U-I)x\|^2/4.
$$

A common phase on the occupied arm alone is visible against the vacant arm. For a Hermitian turn $H$, the return is certain at all small angles exactly when $Hx=0$. Merely preserving the ray of $x$ would allow a second independent phase. This distinction is the one made in the [gauge paper](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1460).

To measure the full quadratic form, use each of the twelve signed π/6 material turns $U_p^s$, with $s=\pm1$. The [port construction](../../../SPEC.md#material-repair-and-booked-measurements) supplies the weak matrices and fixes the vacancy. No linear combination is chosen as an electric direction. Set $D_p=(U_p^+-U_p^-)/i$. The factor $2\sin(\pi/6)$ is one. The measured matrix is

$$
G_{pq}=\sum_{s,t=\pm 1}st\,[2P_A((U_p^s)^*U_q^t)-1]
=\operatorname{Re}\langle D_p x,D_q x\rangle .
$$

The decoder receives only the 24 by 24 probabilities. It removes the eight redundant directions of the pooled matrix and scales its four positive modes to unit weight. It then finds the null of each conditioned matrix. The pulse calibration translates the resulting weights into the two displayed turn matrices. The sign and scale in the table are conventions.

For an exact check, $D_p=-(I+w_p\cdot\sigma)/2$ in the registered weak frame. Its unit vectors sum to zero and $\sum_p w_p w_p^T=4I$. Hence the four directions span all Hermitian two-by-two turns and the pooled Gram matrix has positive eigenvalues 3, 1, 1, 1. In the product basis put $H=\left(\begin{smallmatrix}a&c+id\\c-id&b\end{smallmatrix}\right)$. The two costs are $a^2+c^2+d^2$ and $b^2+c^2+d^2$. Dividing by their average as a quadratic form gives exactly the two reported spectra. Both costs can vanish together only for the zero matrix. This argument also applies when B keeps no report because the two orthogonal B records eliminate interference in every A–C outcome.

If each return probability has absolute error at most $\epsilon$, every Gram entry has error at most $8\epsilon$ and its operator norm error is at most $96\epsilon$. On the calibrated four-dimensional support the exact pooled metric is at least identity, so with that fixed metric the eigenvalue errors are at most $96\epsilon$. If one estimates the denominator as well, the error of each generalized Rayleigh quotient is at most $288\epsilon/(1-96\epsilon)$ there for $96\epsilon<1$, since the true quotient is at most two. These bounds need a fixed support. Finite counts alone cannot certify an exact null. The replay evaluates the simulator probabilities numerically and stores them rounded to eleven decimals.

## Does the link choose that direction?

On separate replicas replace the two material turns by a phase on the A–C link relative to its opening. Given the sharp outward change $f$ at A, the occupied return is $(1+\cos(\theta f))/2$. Using $\theta=1,\sqrt2$ radians per raw unit rules out an exact nonzero alias of the silent reading because the ratio is irrational. This does not measure sign. At finite precision there can be near returns, including at arbitrarily large changes without a prior range bound.

| Exchange write or preparation | Partner 4, two return probabilities | Partner 5, two return probabilities |
|---|---|---|
| Registered | 0.00500, 0.27367 | 1, 1 |
| Reverse the two responses | 1, 1 | 0.00500, 0.27367 |
| Equal halves | 0.53537, 0.23843 | 0.53537, 0.23843 |
| One quarter and three quarters | 0.39460, 0.99837 | 0.53537, 0.23843 |
| Zero response | 1, 1 | 1, 1 |
| Registered after one extra turn | 0.07166, 0.32232 | 0.93335, 0.95135 |

The quarters control keeps the original contrast by doubling the parent magnitude. The opposite-sign equal-magnitude control has the same phase returns as equal halves. The first five rows have identical material returns, as any reversible change of the signed exchange would. The last row first turns A's product at port 2, the gate to C, by +π/6. The two material nulls rotate with the preparation. Neither product now gives a silent response to the link phase. The charge paid by a drive lies outside this release comparison.

## What would make this an electric unit?

A silent turn for one product with nonzero response to the other has eigenvalues zero and its trace. [Lean](WeakOrder.lean) proves that if the two electric responses have that trace and determinant, one must carry their entire nonzero sum. Neither can carry half. Additivity on the strict conversion identifies that sum with the parent charge relative to vacancy. The [closed-cut proof](../../experiments/return_balance/ClosedCuts.lean) separately addresses recorded sharp counts and coloured spectators.

The missing premise is why the physical electric generator must be the stabilizer of a particular order. A heralded displacement gives a measurable local phase reference. A vacancy is an empty material register. Neither establishes a physical scalar vacuum. The [earlier stiffness comparison](../../../observer_tests/scalar/ELECTROWEAK_STIFFNESS.md) chose one input orientation. Here both orientations arise from the source, and the common stabilizer is trivial. [ElectroweakBreakingComposition](../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean) establishes the unbroken line on a declared nonzero scalar minimum. This experiment supplies no independent selection of that minimum. The link check finds which way the [declared electric rule](../../../SPEC.md#electric-seams) acts, while the changed writes show exactly what the material comparison leaves free.

## Replay

From the research repository with the sibling Collider checkout, Node, NumPy, SymPy and pytest installed, run

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/order_stabilizer
python3 -B "$p/measure.py" --ldc ../large-defect-collider
python3 -B -m pytest -p no:cacheprovider -q "$p"
(cd Lean && lake env lean -DwarningAsError=true "../$p/WeakOrder.lean")
~~~

The default check leaves the receipt intact. Only `--write` regenerates it. [Design](DESIGN.md) gives the manifest digest for release `20261203-electric-seams-v1`. The receipt includes the camera, decoder, exchange reader and WebAssembly hashes. The finite algebra of the two costs and their conditional electric implication is checked in Lean. The instrument, frame identities and spectral reconstruction are separate from that proof.
