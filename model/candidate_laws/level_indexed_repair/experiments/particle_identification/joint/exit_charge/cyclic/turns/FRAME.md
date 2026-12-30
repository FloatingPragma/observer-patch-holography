# What do sixty turns tell the observers?

The two pairs see every even permutation of five readings. The same payments give a set of twelve commands with the neighbouring relations of the twelve cell ports. Identifying the five readings themselves with the five levels of the [gauge paper](../../../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L532) fails even if each change can carry an arbitrary phase.

This is a finite comparison on the [stopped apparatus](README.md) of level-indexed repair v0.1. The final law remains open.

## 1 and 2a · Which openings recur?

Use the [single-launch calibration](../README.md). On a recurrent opening, following each worker's last paid direction leads outside. These 320 openings are distinguished by later paid questions. A survey adds one at each worker. One complete turn per worker would pay one to each catcher and two to other workers, restoring the opening. The calibrated maps check the return and the two reporting pairs on the selected orbit. For a fixed donor each single grant permutes the recurrent openings. Returning to the first subsequent opening where the three workers report outward therefore permutes that subset. In each cycle of the original permutation just skip the other openings.

The [enumeration](selection.py) tries all 20 triples of stopping workers and every unordered donor pair from the same initial survey. Twelve of the 300 choices give a five-element orbit with sixty actions. For workers 0, 1 and 3 the whole stopping subset has 24 elements. Its orbits under the two chosen commands have sizes 2, 2, 2, 3, 4, 5 and 6. The five answers need the preparation in the plan.

## 2b · From the books to the ports

The [120-command sequence](PLAN.md) returns to its starting reading. One extra A leads to the next start. At each position in the sequence line up the five passes by their starting reports. Their next reports give a permutation. The [ticket reader](read.py) checks every one of the sixty permutations followed by each command. The registered A and B act in cycle notation as

$$A=(0\,1\,2\,4\,3),\qquad B=(0\,1\,3\,4\,2).$$

Write products in execution order. Run a change of frame backwards, apply A, then run the change forwards. Across the sixty frames there are twelve different such actions. A challenge at one fixed input gives four distinguishable answers. Any two inputs give nine distinct pairs. Any three distinguish all twelve. The menu and positions come from the calibration. At the 24 enrolled positions of the sequence the first three reports predict the two remaining reports in every run.

Call two different actions neighbours when their product has order three. Use A for port 0 and B twice for port 1. Turning about each port by conjugation advances the neighbours in order. With the [installed numbering](../../../../../../PORTS.md), the first prefix lengths giving ports 0 through 11 are

$$1,\ 12,\ 18,\ 4,\ 40,\ 36,\ 52,\ 54,\ 58,\ 16,\ 48,\ 19.$$

The [comparison](frames.py) checks every oriented face and antipode. The convention for adjacency and the two starting labels are supplied. B lies in the other class of fifth turns. Taking the square of each turn exchanges the two classes. Recovering a rotation action on paid questions does not calibrate the current on a moving excitation.

## Why phases cannot make these five outcomes a colour triplet and a weak pair

Suppose the readings are five perfectly distinguishable inputs in five complex dimensions and each command acts on them unitarily. They form an orthonormal basis up to phase. Indeed the effect that accepts one with certainty and rejects the others has that input in its one eigenspace and the others in its kernel. A command permuting the five readings can add a separate phase to each.

If the same rank-two orthogonal projector $P$ were preserved, then $M_{ij}=|P_{ij}|^2$ would be unchanged by all sixty simultaneous permutations of its indices. The action is transitive on ordered pairs of distinct indices. The diagonal of $P$ must be $2/5$ and the diagonal of $M$ is $4/25$. Its other entries must equal $3/50$ because $\sum_j |P_{ij}|^2=P_{ii}$. This matrix has rank five. Yet $M$ is the Gram matrix of the five operators $|P e_i\rangle\langle P e_i|$ acting on a two-dimensional space. Hermitian operators there have real dimension four. This rules out the split in **any** basis.

There is a second test on the same permutation table. ABBA and BAAB are distinct commuting half turns. Both fix reading 4. With any phases on the five basis vectors their two orders agree on that line. They cannot differ by a minus sign on every input, as the two lifts of perpendicular half turns would on a pure spinor. This tests that proposed lift only.

## An error bound for the same five-dimensional interpretation

Allow a different unitary $U_g$ for every action $g$, all preserving a common plane $P$. Score the mean probability of missing the prescribed output, weighting all sixty actions and all five basis inputs equally. It is at least **1/2000**.

For each $g$ let $V_g$ send each input to its intended output, choosing its phase to minimize the column error against $U_g$. Let $M_g$ permute both indices of $M$ by $g$. Their average has constant diagonal $d=\sum_i P_{ii}^2/5\ge4/25$ and off-diagonal $(2/5-d)/4$. Its smallest eigenvalue is at least $1/10$. Since $M$ has a null vector, its Frobenius distance from the average is at least $1/10$. Group averaging is an orthogonal projection, so

$$\operatorname{mean}_g\|M-M_g\|_F^2\ge 2/100.$$

Entrywise squared magnitudes are 2-Lipschitz on the unit disk. Writing $L_g=\|(I-P)V_gP\|_F^2$ therefore gives

$$\|M-M_g\|_F^2\le4\|P-V_gPV_g^\dagger\|_F^2=8L_g.$$

The two off-diagonal blocks of $V_g$ relative to $P$ have equal squared norm $L_g$ by unitarity. Those of $U_g$ vanish. Hence

$$2L_g\le\|U_g-V_g\|_F^2
=2\sum_i(1-|(U_g)_{g(i),i}|)\le2\sum_i(1-|(U_g)_{g(i),i}|^2).$$

Averaging and dividing by five gives the bound. This is a constraint on the proposed unitaries. The deterministic turns are verified on the stated apparatus. The trials supply no statistical confidence interval for a quantum device. A larger memory or a different measurement of matter lies outside this exclusion.
