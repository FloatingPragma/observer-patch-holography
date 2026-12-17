# A finite entropy gain implies a smaller exit survey

**2a → 2b · Scope.** On each of 98 matched v5 preparations, increasing the compared charge flag's entropy reduces the expected number of interior launches detected outside by any fixed positive survey depth. The total number of accessible homes is unchanged. This is a statement about measured transport. A metric interpretation has the [separate rim test](../loggate/rim/README.md).

[Plan](PLAN.md) · [Predictions and counts](result.json) · [Experiment](survey.py) · [All-depth proof in Lean](Volume.lean) · [Entropy proof](../loggate/README.md) · [Observer 0 aperture](../area/README.md)

## Two ways to measure a volume

Use v5 Level 202 job `20261216-v5-r13952-02`, manifest `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Add 1597150000 to home names. The primary data give the [shared fields and order](../consensus/README.md). This follow-up replaces the original stocks. Use tag 1 among 5, charge contrast $j=-4$, and the registered fields when the tag is at the specified root. For a launch elsewhere use the Gauss-compatible field of that **same sector**. Keep the exterior fixed within one sector. A counterfactual field or a different root can select a different sector.

Read the tag location at the end of each registered list, continuing after the reading with the matching tag and links. Each home has one, two or three active contacts per list. These cuts are a declared synchronization of the experiment. For an interior set $P$ of $N$ sites write $U$ for one list, $W_{xy}=|U_{xy}|^2$ for the sharp transition and $K=W_{PP}$. The columns are launches. $W$ is doubly stochastic. Compare

* an interior survey reporting $N$ times the probability that a uniformly launched tag exits by list $n$,
* a boundary survey summing over all exterior launch sites the expected number of consecutive interior observations from the **first** list, censored at $n$. A failure to enter at the first list counts zero.

The summed injection is $b=W_{P,P^c}\mathbf1=(I-K)\mathbf1$. The two surveys must agree, since
$$
 V_n=N-\mathbf1^TK^n\mathbf1=\sum_{t=0}^{n-1}\mathbf1^TK^t b.
$$
This is a weighted count in units of one interior home. $V_1$ is the entrance flux $A$. All edges have positive transmission and holding probability. Every interior site can exit in at most $N$ lists with positive probability, by following one edge per list and waiting at the remaining contacts. Hence $K^n$ tends to zero and $V_\infty=N=A\bar D$ with $\bar D$ the mean residence conditional on entry. This finite identity resembles the flux and length relation in the [RER observer instruments](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5270). It has a different detector from an unmonitored ballistic geodesic.

## Why the sign is strict at every finite depth

Link 11 joins 790 inside to 796 outside. Hold the other signed fields fixed and write $E_{11}=-3J$. All 98 pairs allow both values $J=0,1$. In each specified sector the outward orientation here is positive. Each edge is used once within a list. On a tree a path between two sites cannot traverse a side branch and return in that list. The [one-contact probabilities](../echo/README.md) therefore compose exactly for a sharp terminal measurement. They must be composed afresh after **each** observation. Simply squaring a coherent many-list amplitude is a different test.

Under $j=-4$, the transmission at link 11 drops by
$$
 \kappa=p_{-4}(0)-p_{-4}(-3)=0.00498348227683838\ldots>0 .
$$
The squared detuning grows from $(16/216)^2$ to $(40/216)^2$ on the decreasing lobe of squared sinc. Before that contact all weight at 790 comes from interior starts, and none at 796 can have arrived from the interior. The only previous contact at 790 is link 4 with 1113. On the late tree the other side of 796 leads to an entirely exterior subtree. On the other tree 796 is a leaf. After this contact neither endpoint acts again. Thus
$$
 K_1=K_0+\kappa\, e_{790}u^T,\quad u\ge0,\quad u^T\mathbf1=1,\quad u_{790}>0,
$$
where $u^T$ is the pre-contact row at 790 restricted to interior inputs. In particular $A_0-A_1=\kappa$. Nonnegative matrix multiplication preserves the order. At every finite $n\ge1$, the path staying at 790 at each stop contributes a strictly larger survival weight. Therefore **$V_n(1)<V_n(0)$**. [`contraction`](Volume.lean) proves this step for any finite interior. For the archive four-word test, edge 15 has outward level $0$ or $+4$. Its detuning has the same magnitude for both, so $B$ drops out of the sharp record.

The 98 comparisons have $d$ versus $d-1$ equiprobable public completions. Starting at the conditional reference $p_*=(d-1)/(2d-1)$, a finite *binary* entropy increase requires $p>p_*$, since the binary entropy increases up to $1/2$. The survey changes by exactly $-(p-p_*)[V_n(0)-V_n(1)]$. The proof [`entropy_contracts`](Volume.lean) bounds the finite entropy gain by $(p-p_*)\ln[(1-p_*)/p_*]$, using the tangent inequality for each of the two Shannon terms, and combines it with the matrix argument. This gives a finite sign beyond the derivative. In the four-outcome test use $H(J,B)\le H(J)+\ln2$, saturated at the reference. The same implication holds with fixed conditional preparations. Selecting histories does not cause a change in earlier events.

## Measured transfer and controls

The guide ball at 1113 has radius one. The late tree omits links 0 and 3, the field-separating tree omits 0 and 6. The radius-two case uses the latter at 1118, observer 0. The four matched archive words have indices 347, 346, 341, 340 in $(J,B)$ order. Arrows compare $J=0,1$.

| Centre, reference | $N$ | Flux | Exit survey at two lists |
|---|---:|---|---|
| 1113, 1113 on late tree | 2 | .499046265 → .494062783 | .872090296 → .864627286 |
| 1113, 1113 on separating tree | 3 | 1.248091621 → 1.243108139 | 1.996945183 → 1.990402546 |
| 1113, 1118 on separating tree | 3 | 1.248091621 → 1.243108139 | 1.996945183 → 1.990402546 |
| 1118, 1118 on separating tree | 8 | 2.243687658 → 2.238704175 | 3.770723377 → 3.763260367 |

These are exact-model means shown rounded. Two independent simulated detector cohorts check each at depths 1, 2, 3, 4, 8, 16, 32. For $2^{46}$ samples per proportion or duration histogram, use $\epsilon=\sqrt{13/2^{46}}+10^{-11}$. The two tolerances are $N\epsilon$ and $(15-N)n\epsilon$ respectively. All 224 comparisons pass. The simultaneous Hoeffding risk is at most $448e^{-26}$ under independent repetitions per reading and the specified numerical guard. Both methods separate every displayed two-list pair. Both are underpowered for the three-home contrast at 32. The proof supplies the strict sign there. Histograms are simulated from native release probabilities. No such controlled sequence was present in the original archive.

Among the seven allowed signed contrasts on this aperture, only −4 gives a drop with $J$ and no $B$ effect at observer 0. The equal-charge control sees no change. The +4 control gives an increase with $J$. Thus a fixed geometry with a charge-selective interaction remains compatible with these results.

Calibrating $\eta_{\rm flux}=\ln(4/3)/\kappa=57.72711860\ldots$ on the two-home cell predicts the first-variation balance at all three larger settings for that same coarse transfer. The slope is copied by the same changing edge. The [cross-context check](../loggate/README.md) rejects this as a universal area gain. In the two- and three-home cases the exterior final loads distinguish every completion in the experiment. The eight-home case needs another report for some contexts. The equality $V_\infty=N$ is a fixed monitored count. Neither it nor $V_n$ establishes the physical small-ball premise.
