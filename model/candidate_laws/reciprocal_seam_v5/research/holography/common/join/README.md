# Which field measurements belong to an arrived record?

[Reproducible certificate](proof.json) · [Field readings at 1104](../field/README.md) · [Echo charts](../../cycle/README.md) · [Consultation order](../../diamonds/README.md)

**2b · Shared records.** One fitted 3+1 chart represents the seven receiver histories, home X and all 15 homes of the colour experiment. It preserves all inclusions and exclusions on 86,538 events. The 16 echo charts give interchangeable addresses for the same observations. Their Euclidean distances fail one direct timing test.

**2a · Field comparison.** Conditional on the regular paired surface channels in RER, one can choose 15 qubits in a single free scalar field so that at **each** event, precisely the factors for homes received by then belong to its local measurement algebra. Their one-tag sector realizes the calibrated colour experiment. In the simulated follow-up at 1104, the inferred net outward probability is positive across all 14 cuts of each booked tree. No detector measured a free scalar realizing these tags.

## A joint causal chart

The Level 202 [manifest](../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. [Inputs](bridge.py) match the registered central records, echo survey, joint order certificate and the 1104 experiment. Short addresses add 1597150000. In [the integer witness](placement.py) the first seven rows are observer 0 (C), A0, A1, A2, B, B−, B+. The eighth is X = 1510014976. The last eleven supply the remaining field homes. Keep the complete seven productive chains and only the initial records of the other twelve.

By retention and full earlier-version consultation, a home i is known at receiver j exactly from its first count $D_{ij}$ onwards. A chain event at count m arrives at $m+D_{ij}$. The [journal implication](../../diamonds/README.md) uses all consultations. A single credited supplier would be insufficient.

Choose positions $x_i$ and offsets $b_i$ from the four columns of the witness divided by $10^9$. Each local label n maps to $t=b_i+n$. Six chain offsets vanish. A0 uses 0.110686319. These are fitted labels. Local first records still start each observer's own count. Integer squaring verifies 126 windows with margin $m=9\times10^{-6}$,

$$
D_{ij}-1+m<\|x_i-x_j\|+b_i-b_j<D_{ij}-m.
$$

All distinct homes are mutually spacelike with the same margin, so no later chain event can precede a different home. Thus the fit gives **2,911,504,821 comparable and 832,864,632 incomparable pairs**. Advancing the reading of 1115 at A1 by one fails the check. Both $\eta(t)=t$ and $\eta(t)=L(1-e^{-t/L})$, $L\ge 10^{14}$, preserve the result. On $|t|<14000$ the latter moves each mark by less than $14000^2/L<2\times 10^{-6}$ by Taylor's bound. These give a static and a de Sitter option in fitted units. Neither the expansion nor a proper duration is selected.

In this restricted class three spatial dimensions are necessary. The planar exclusion in [RER `prop:shared-patch`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L22414) uses only C, A1, A2, B and X. The four chains still share the required increasing concave conformal time list. X's home label is free. The sector cosine bound $1883/3728-2/9278>1/2$ conflicts with the two neighbours' mutual separation. Arbitrary independent clocks fall outside this claim. The fit covers these named events, with no claim for additional remote homes.

## Exact finite register in a regular scalar net

Assume the ordered regular Gaussian limit, calibrated surface filters and access to the parent history of [RER `prop:seam-diamond`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L20341) and [`prop:seam-fold`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L20655). The two 2+1 channels map to the two normal signs by $F_\pm=f\mp iqg$, $q^2=E^2-|p|^2$. Use the resulting 3+1 free scalar **von Neumann** net, with conformal transport for the expanding option. One common unitary brings every comparison below back to that surface history. The [observer ball](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L23178) gives its spherical version with two angles and a calibrated front parameter.

Let $D_e$ be the diamond centred at $(\eta_*,x_e)$ of radius $\eta_e-\eta_*$ on the auxiliary conformal cut $\eta_*=-10$. All fit in the diamond centred at the spatial origin on this cut of radius 15000. The [diamond argument](../../diamonds/README.md) gives $D_e\subseteq D_f$ exactly for $e\preceq f$. Put $V(e)=\{i:\text{field home }i\preceq e\}$. There is one register $\mathcal B=\bigotimes_i M_2$ in the parent with

$$
\mathcal B\cap\mathcal A(D_e)=
\bigotimes_{i\in V(e)} M_2 \otimes I_{V(e)^c}
\qquad\text{for every event }e.
$$

1. For each tag i, reserve small private diamonds inside its home diamond. For each other station j it suffices that one such diamond be spacelike to the **last** j-event still lacking i. This is count $D_{ij}-1$ on a chain, or the other station's sole home. Every previous diamond there is nested. To obtain a separator move from $x_i$ directly away from $x_j$ almost to the edge of the home ball. [Exact checks](placement.py) generate 18 candidates plus a central one per tag, quantize their centres, check pairwise separation and cover the 18 exclusions with an odd subset. A radius of $10^{-9}$ in chart units works even allowing the conformal error above. The 49 selected diamonds suffice for all 270 exclusions. The receipt indexes candidates by zero for the centre and then by station order omitting i.
2. In each private diamond use compact conjugate Cauchy smearings with symplectic pairing $\pi$. Their Weyl unitaries U,V anticommute. Neither has eigenvalues, since the continuous conjugating Weyl group would rotate an eigenvalue to distinct ones, taking its eigenvector to orthogonal vectors arbitrarily close to the identity action. Thus $Z=\operatorname{sgn}\Re U$ and $X=\operatorname{sgn}\Re V$ are involutions. Conjugation by V reverses Z, so conjugation by Z reverses X by functional calculus. Different cells commute by locality. For each tag multiply the Zs and multiply the Xs of its cells. Odd cardinality yields an anticommuting pair, and the commuting tag factors give a faithful matrix algebra by simplicity.
3. Arrived factors belong by isotony. For every missing tag, any register operator in $\mathcal A(D_e)$ must commute with the two private Pauli operators in its spacelike separator. Conjugating the logical Pauli expansion by these operators removes every term acting nontrivially on that tag. This proves the reverse inclusion.

Write $P_i=(I-Z_i)/2$, $Y_i=iX_iZ_i$. Compression to exactly one marked tag gives $M_{15}$ globally. The compressed arrived algebra is an arbitrary matrix on visible sites and a single scalar on the unresolved complement. Indeed every hidden tag gives the same visible vacuum, with orthogonal labels outside. This describes the finite register and its compression, without asserting that compression commutes with intersection for the ambient field.

The full one-tag algebra first fits at counts **3, 4, 4, 4, 3729, 3728, 3730** in receiver order. At C(2), for instance, 787, 796, 1104, 1105, 1112 and 1114 are still missing. In the compressed register these six alternatives have identical local readings. At C(3) all six tag projectors are available. These thresholds concern the conditional assignment of observables. Running the 1104 experiment requires its own following visits and fresh copies.

The operator $S_{ij}=(I+X_iX_j+Y_iY_j+Z_iZ_j)/2$ swaps two labels. The booked colour gate is $[(1-i)I+(1+i)S_{ij}]/2$ in the single-tag phase convention. A sharp question uses $P_i$ and an unread one sums both projection branches. These operators realize the complete circuit and its ordered comparisons, with gates available together wherever both factors have arrived. Any finite preparation extends normally by matrix units in this representation. This is a programmed measurement algebra. The gates, state preparation and spectral sign readout require apparatus. The joint register does not identify passive scalar evolution with a booked return, or give an observer all counterfactual measurements in one history.

## A nonzero field comparison and the geometry it leaves free

Use [the registered two-tree probes](../field/README.md), one label 2 on background 1, blank links, fresh copies, identical charge and vanishing electric flux. The field-probe return count, the echo timing instrument and the journal count are separate. At 1104 the binary readings up to return 127 plus its extra unread test forecast 420 withheld binary readings, with largest error 0.000043909. Swapping the trees misses 330 allowances. These are the same held trials.

For the localized opening at 1104 and the unmarked stop 157 orient each tree away from 1104. Cut a link. The component beyond it starts with probability zero, and only that link can change its total. Summing the single-gate differences shows its final probability equals the integrated **net** outward transfer. The 28 rows of `outward_probability` give endpoints, prediction, allowance and held sum. At 1104 → 1107 the two predictions are 0.962828 and 0.857322. All 28 lower endpoints exceed 0.02598. This is a colour probability current, with no inference of an electric current or a marked trajectory.

The [1104 error model](../field/SOLO.md) uses $2^{36}$ independent simulated repetitions per binary setting. For prediction versus expectation the same weighted Hoeffding bound as for prediction versus held frequency is conservative because the extra held variance term can be dropped. Retaining that term, adding $2\times10^{-9}$ per entry for rounding and summing absolute errors covers all derived quantities on the same simultaneous event. Allow risk .001 per comparison bank, at most .002 together, conditional on the calibration and numerical allowances.

For each of the 16 echo placements, undo the calibrated transpositions and the reversible three-coordinate projection after adding the receiver's anchor. All $16\times7\times15=1680$ relative addresses recover the same seven counts apiece. The field factors attach to **these recovered homes**. Permuting their spatial names conjugates all gates, preparations and projections together. Induction over any sequence of the named operations preserves all outcome probabilities, even for adaptive settings. Thus the measured field and the charged path ruler still allow all 16 charts. Of 105 Euclidean distances 44 vary.

Conversely, none of those integer charts with one overall scale works directly as the synchronized Euclidean causal chart. In all of them C, A1, A2, 1115 lie at $(0,0,0),(1,0,0),(0,0,1),(0,1,1)$. C reaches A1 at one, so scale is at most the first conformal increment. Home 1115 reaches A1 at three and A2 at one. Its range difference must exceed the second increment regardless of its own offset. Yet the difference is only $\sqrt3-1$ times the scale. This rules out equal increments and both near-flat calendars above. The causal fit and echo charts correspond through common records.

**A discriminating additional reading.** On the early tree, the same 1104 launch at 157 gives 16 disjoint forecast intervals for an independently calibrated signed centroid $\sum_i p_i(1,3,-2)\cdot x_i$ in the pinned echo axes. The smallest interval gap is 0.005801161. An absolute additional error at most 0.0029 still separates them. This direction was selected using the existing forecasts. The comparison would require a physical directional response calibrated independently of the unknown site assignments. Computing weights from a proposed chart cannot decide among them. No such outcome was used.

## Replay

From the RER root with Python, NumPy, NetworkX, SciPy, python-flint and pytest, run

```sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.join
.venv/bin/python -B -m "$p.bridge"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true \
  model/candidate_laws/reciprocal_seam_v5/research/holography/common/join
```
