# Which work measurement could distinguish a whole charge from a half? [OW-01]

On opening 5007 of the whole Level 0 sphere, six observers can tell two sources apart even when their total collection and the future payment directions agree. We ran **114 doubled and mixed preparations** in the native engine. For the two unit standards, three proposed charging-work meters predict contrasts of **0, ¼ and 2/365** from the very same receipts. An independent measurement of reversible electric work could decide between these forecasts. The new records supply the six outlet counts. [Native books](books.json.gz) · [Exact readings and controls](readings.json)

## 2a · What did the observers count?

Let A fund observer 0 with 162 successive grants and B fund observer 1 with 162. Each grant clears before the next. On three copies of the same cold opening, run AA, AB and BB. Each of observers 32–37 counts its own payments to the collector between its opening cut and the end of the preparation. Each row below gives the six counts in station order. The unit cycles restore every ready door.

| Native preparation | 32 | 33 | 34 | 35 | 36 | 37 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AA | 56 | 52 | 56 | 52 | 56 | 52 |
| AB | 54 | 54 | 54 | 54 | 54 | 54 |
| BB | 52 | 56 | 52 | 56 | 52 | 56 |

Three forecasts use a work function $U(x)$ of these counts. In the table $p=(E+O)/162$ and $s=(5E-4O)/108$, where $E,O$ count at even- and odd-numbered outlets. Each meter is normalized to the same positive self-response on the unit cycle A. The third allows six independent response components.

| Proposed work $U(x)$ | $K(A,A)$ | $K(A,B)$ | $K(B,B)$ | Three-work contrast $\Delta$ |
| --- | ---: | ---: | ---: | ---: |
| $p(x)^2/2$ | 1 | 1 | 1 | 0 |
| $s(x)^2/2$ | 1 | ½ | ¼ | ¼ |
| $\sum_j x_j^2/(2\cdot4380)$ | 1 | 364/365 | 1 | 2/365 |

We also doubled and mixed both arms of each of the [37 all-site substitutions](../all_sites/README.md). In all 37, AA and BB differ from AB by equal and opposite count vectors, and all three end on the same ready doors. For these short preparations the second half can follow different paths than the first. The reader verifies the midpoint identity directly from tickets. The pooled meter predicts zero throughout. The signed meter resolves **three** substitutions, each at $1/144$. The six-component meter resolves **five**, each at $1/2190$. [Acquisition](acquire.py) · [Reader](read.py)

## When a zero settles the comparison

Suppose observers have independently established that source drives compose by addition in a common electric response channel. Let the reversible work in that channel be $U(X)=c+L(X)+K(X,X)/2$, where $L$ is linear and $K$ is symmetric bilinear with nonnegative self-response on the real span of the admitted drives and probes. Observers can infer the mutual reading $K(X,T)=U(X+T)-U(X)-U(T)+U(0)$. The three-program test needs only

$$
\Delta=U(2A)+U(2B)-2U(A+B)=K(A-B,A-B).
$$

No negative source need be run. For a probe $T$, positivity on every real linear combination of $A-B$ and $T$ gives

$$
|K(A,T)-K(B,T)|^2\le \Delta\, K(T,T).
$$

An exact null gives equality for every probe in that response channel, including untested probes covered by the positivity theorem. Equal electric actions can thus be established without assuming one scalar force coefficient or guessing the six outlet gains. A meter bank calibrated only on a finite roster establishes the implication inside its certified span. A bound of $\epsilon$ on each of the three work measurements contributes at most $4\epsilon$ to the upper bound on $\Delta$. Include superposition, calibration and higher-order errors as well. [Lean proof](Work.lean)

For an electric standard $E$ with $K(E,E)>0$, set $r=K(X,E)/K(E,E)$. When $K(X,X)K(E,E)-K(X,E)^2=0$, the same bound applied to $X-rE$ proves $K(X,T)=rK(E,T)$ for every admitted probe. The signed ratio comes from the cross reading. In the six-component example $r=364/365$ but the determinant is $729/133225>0$. Probing with the standard alone would miss the additional component.

**What 37 nulls could establish.** Apply the test to the all-site relations, with site 0 as an independently identified nonzero standard $E=e_0$. Write $D$ for an upper bound on every relation's $\Delta$. For the reading $q_i=K(e_i,E)/K(E,E)$, each substitution then differs by at most $\sqrt{D/K(E,E)}$. The measured relation matrix has inverse row-sum bound $1381/216$ with $q_0=1$. On these 38 sites,

$$
\max_i|q_i-1|\le (1381/216)\sqrt{D/K(E,E)}.
$$

Exact nulls force equal action per site against **every** probe in the same response space by applying the same relations to $K(e_i,T)$. This route tests the electrical consequence of each substitution directly. Extending integer readings to OW-01 still requires independently isolatable products and their compositions to be covered by that source grammar and a common electron unit. Finite uncertainty bounds each enrolled comparison. [Relation matrix and proof](../all_sites/README.md)

**Five comparisons settle the six-outlet question.** At each site $j=33,\ldots,37$, replacing one source arm by the other moves precisely one collector count from outlet 32 to outlet $j$. The remaining 32 substitutions give identical six-outlet counts. If inputs to the *same* work form have been independently identified with these six counts across cuts, a redistribution $d$ with zero total is exactly $\sum_{j=33}^{37}d_j(e_j-e_{32})$. Five measured work nulls would make every such redistribution invisible to every admitted probe. With upper bounds $\Delta_j$ on the respective contrasts, a probe $T$ can distinguish $d$ by at most $\sqrt{K(T,T)}\sum_{j=33}^{37}|d_j|\sqrt{\Delta_j}$. This follows by linearity and the probe bound term by term. The five-difference requirement is sharp in this unrestricted six-input model. With fewer independent comparisons, a linear function $f$ exists that vanishes on their differences yet sees an untested zero-total direction. Subtracting a multiple of the pooled count makes $f(A)=0$ too. Adding $f(x)^2/2$ to pooled work preserves the entire tested set of nulls and the unit self-calibration, yet responds in that untested direction. If the electric channel also sees source history, the 32 matching-count comparisons remain independent physical checks.

## What would make the instrument credible?

An affine capacity meter gives zero contrast even for a unit versus the blank. Check positive self-response on an independently charged standard and a nonzero contrast for a held source pair known to differ. Even those checks cannot replace joint positivity. The indefinite work $U=ps/2$ gives self-responses 1 and ½, mutual response ¾ and $\Delta=0$ on these standards. Probe A nevertheless distinguishes them by ¼. Its two-source determinant is **−1/16**, which the measurements can reject. Three work readings alone cannot certify a passive quadratic response on an enlarged apparatus. Reversal, independent drive amplitudes, order exchange and held mixed probes must support the work and superposition calibration, or a theorem must establish it on the same channels.

Compare the same enrolled products, with the same geometry, boundary conditions and detector settings. Include source, apparatus and return work. Distinct spatial charge profiles can have different self-energies even at equal total electric charge. A positive contrast identifies a difference in the measured channel. Interpreting it as a difference of *total charge* requires an independently calibrated monopole measurement or matched normalized profiles. The native receipts above supply neither an electric work calibration nor particle identification. A separate target experiment gives a concrete affine-capacity control. [Same-target counterforce](../../../../experiments/particle_identification/joint/counterforce/README.md)

Run `python3 -IBS read.py` here to verify both ends of every working payment and reproduce the tables and replay card. Run `python3 -IB acquire.py` in the reference environment to regenerate all three programs for each of the 38 pairs. From the RER Lean directory run `lake env lean ../model/candidate_laws/level_indexed_repair/openwave/charge/coverage/work_null/Work.lean`.

On a transported signed target at Level 202, switching the active outlet lets the same receiver remeasure three work surpluses after payout. Doubled-drive and held higher-dose tests determine whether this readout supplies quadratic charging work. [Active outlet switch](target/README.md)
