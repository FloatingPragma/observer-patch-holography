# Separation by sharp-link comparisons

## Observer and calibration

A source chooses material labels and a sequence of local contacts. Each pair of owners adds opposite electric changes on their common link. A receiver compares the material outputs, including any retained references and coherent route register. Use the [sharp opening and unread-link rule](../../../../coupled/ELECTRIC_READERS.md#what-the-driven-terminal-reader-sees) on **changes** from a common initial reading. The weak unit $e$ makes the lower stock negative. The inventories $(C,L)$ are $(1,0)$ on each colour, $(0,1)$ on a lower weak stock or a double, and $(0,0)$ on a vacancy or the upper weak stock. Compare laws with charge $q_x/e=xC-L$ for real $x$. These alternatives keep the material alphabet, amplitudes, geometry and bookings fixed.

Take finite histories with one seven-label stock per owner. Each contact records the separate local changes of $C$ and $L$ on its operated link, with the opposite changes at the peer. For histories $h,k$ let $A=J_C(h)-J_C(k)$ and $B=J_L(h)-J_L(k)$ denote their differences in those signed integer currents. The link change on one history is $xJ_C-J_L$. With signed outward incidence $D$, each of $DA,DB$ is the difference of the two net inventory changes at that vertex. The [material columns](../../../experiments/return_balance/SELECTION.md) for repair, exchange and withholding conserve both inventories. Drives are covered only when the accounts include any compensating stock and satisfy the same balances.

There is no intervening field evolution, electric phase, link-dependent control or link readout. Initial links are sharp and common to the alternatives within a comparison. Distinct link records are orthogonal. Comparing changes permits common openings for different input words. Absolute Gauss balance with a fixed exterior can restrict these words further. A separate calculation below treats a common initial inventory at each vertex.

## Forest theorem

Every pair of material histories contributes to a terminal detector probability with its ordinary material coefficient multiplied by

$$
M_x(h,k)=\mathbf{1}\{xA=B\}.
$$

Indeed, after the material amplitudes are expanded in histories, ignoring the links multiplies every cross term by the inner product of the two final link records. For sharp translations that product is precisely $M_x$. Other unread records contribute their own overlaps independently of $x$. Equality of these factors for all pairs gives the same probabilities for all common inputs and terminal material effects, including entangled references and coherent routing. A changed factor need not alter a particular detector if its coefficient vanishes.

At a vertex put $a=(DA)_v$ and $b=(DB)_v$. A single history can change its inventory by one of

$$
(0,0),\quad \pm(1,0),\quad \pm(0,1),\quad \pm(1,-1).
$$

Thus $|a|,|b|,|a+b|\le 2$. Equality of the final links implies $xa=b$. For $a\ne 0$ the possible ratios $b/a$ are exactly

$$
-2,\quad -1,\quad -1/2,\quad 0,\quad 1.
$$

For instance, when $a=2$, $b$ ranges from $-2$ to zero, and when $a=1$ it ranges from $-2$ to one. Simultaneously negating both gives the other cases. Outside the five values, both divergences therefore vanish. On a finite forest a nonzero current has a leaf in its support. The single nonzero edge there contributes a nonzero divergence. Consequently on a forest

$$
M_x(h,k)=1\quad\Longleftrightarrow\quad A=B=0
$$

for every $x$ outside that set. It suffices that the union of the two difference supports be acyclic. The full chart may contain cycles. For common opening inventories, $a,b$ reduce to the difference of the final inventories, so the bounds tighten to one. Only $-1$ and $0$ are exceptional there.

**Sharpness of the five exceptions.** Take one full exchange on one edge. Prepare a coherent equal superposition of the two indicated opening words and project the output on the ideal swapped superposition. Here $c,u,l$ denote one colour, the upper weak and the lower weak stock. Each row gives probability one at its exceptional value and one half elsewhere, since the two distinct swapped words retain equal link changes only there.

| $x$ | First input | Second input | Two changes at the first owner |
|---:|:---:|:---:|:---|
| $-2$ | $cl$ | $lu$ | $-x-1,1$ |
| $-1$ | $cc$ | $cl$ | $0,-x-1$ |
| $-1/2$ | $cu$ | $lc$ | $-x,x+1$ |
| $0$ | $cc$ | $cu$ | $0,-x$ |
| $1$ | $cu$ | $ul$ | $-x,-1$ |

These superpositions require the change reference and a supplied coherent source. With fixed opening words, coherently compare an exchange and withholding on $cl$ or $cu$. Their changes agree only at $-1$ or $0$, respectively. The projections are operational predictions with that apparatus. [The finite check](check.py) reads 153 nonzero Collider terms from all 147 columns. On the Level 1 star at observer 0 it explores contacts with neighbours 16, 3, 4 and 16 in order, using all three contact types and every opening word. There are 2,401 words, 81 opening inventories and 109 distinct current pairs across the star. Solving the equality for every distinct pair gives the same five exceptions, or two with the initial inventories fixed. Counts in [the receipt](checks.json) describe pairs of distinct current records, irrespective of amplitude or multiplicity.

## A one-third resonance requires a cycle

For any finite graph and finite family of programmes, each pair with $(A,B)\ne(0,0)$ either never agrees or agrees at one rational ratio. The detector probabilities are therefore constant away from a finite set of rationals. Consider a pair that agrees at $1/3$ and disagrees at some other coupling. Then

$$
A=3B,\qquad DA=DB=0,\qquad B\ne 0.
$$

The support contains a cycle. On each active edge, the difference in net colour crossings has magnitude at least three. Further, each contact changes $C+L$ by at most one in magnitude because this inventory is binary. Counting the second history with reversed sign, the two histories together need at least $|A_i+B_i|=4|B_i|$ contacts on edge $i$. For a graph of girth $g$ the lower bound is $4g$ contacts. This bound concerns agreement **at one third** that fails elsewhere. Rejecting a different rational by observing a lost coincidence at that other ratio need not cost as much.

[Lean](Forest.lean) checks the inventory bounds, the two local implications for rational gains, the leaf argument, the mask equivalence and the contact bound. It takes the incidence identity and leaf property as hypotheses. The integer-ratio argument above handles all real gains. The observer trace and physical source assumptions are separate from those arithmetic lemmas.

The [complete circuit](../../complete_code_circuit/README.md) versus idle has $A_i=-3$, $B_i=-1$ around each directed ten-link ring for the forward route. Its 90 slots include 40 exchanges of two vacancies and ten involving the neutral upper stock. Replacing that stock by a vacancy and skipping the empty pairs gives the same currents with exactly four contacts per edge. The material selector of all five distinct single labels is lost. [The checker](check.py) compares both current records on all 120 permutations, five starting vacancies and both signs. It executes the compressed route and the two omissions through the Collider on both enrolled rings, 240 exchanges in total.

## One field step on the complete Level 1 sphere

Allow one field step between a matching of disjoint exchanges and its exact inverse. Compare with a parked arm with the same opening records and field schedule. This is a comparison of sharp signed readings. The controller need not preserve phase. Let $R$ be the oriented seam-by-face matrix and $H$ the diagonal of the face areas. If the outward transfers add $F$ in raw units, the returned differences obey

$$
\delta b=-hH^{-1}R^T F,\qquad
\delta E=hR\delta b,\qquad h=1/3.
$$

The return subtracts $F$ itself. Thus identical terminal field records are equivalent to $R^T F=0$, a condition on face circulations even for an acyclic set of operated links. The field step is a programmed comparison. It supplies no elapsed-time calibration. The formula concerns a differential return against idle and says nothing about an electric phase in a coherent controller.

For each face let $a_f,b_f$ be the signed circulations of $J_C,J_L$ on the outward matching, so $(R^T F)_f=3(xa_f-b_f)$. Exclude settings with every $a_f=b_f=0$, which give a null at all gains. A positive null therefore has $x=p/q$ in lowest terms, with $(a_f,b_f)=k_f(q,p)$ for integers $k_f$ of zero sum. At least two faces are active. Each active face needs at least $p+q$ incident matched seams because $|a_f+b_f|\ge p+q$ and $|\Delta(C+L)|\le1$ per seam. This upper bound includes swaps between two occupied stocks.

[The exact checker](field.mjs) branches on keeping or omitting each nonbridge seam of each face, excluding incident owners when it keeps a seam. The two largest matching capacities are nine on face 11 and seven on face 0. Thus $p+q\le 7$. The certificate in [field.json](field.json) supplies seven simultaneous paths from face 0 to face 11 in the dual graph, with disjoint owner pairs across all seven paths. A positive signed index means the stock arrives at the smaller owner address. Each path contributes a unit signed inventory circulation at the source face and its negative at the sink. Assign $p$ paths to lower weak transfers and $q$ to colours, each into a vacancy. This attains every one of the 17 ratios. Paths organize bookings on independent seams. A separate stock is moved on each seam.

**Exactly one lower transfer.** Its two faces must be distinct in a discriminating setting. Their lower circulations have magnitude one, so $p=1$. For $q+1\ge6$ only faces 0 and 11 have sufficient capacity, and they share no edge. For $q=1,2,3,4$ the following nested paths connect faces 11 and 13.

| Inventory | Signed seam indices |
|---|---|
| Lower | $95$ |
| First colour path | $-40$ |
| Second colour path | $93,-67$ |
| Third colour path | $-36,-3,-43,-74$ |
| Fourth colour path | $-102,89,82,-63$ |

For a lower exchange into a vacancy the colour flow must split into $q$ directed source-to-sink paths plus cycles. Drop cycles and shorten repeated vertices in each path. This cannot create any owner conflict. The checker tries every allowed lower seam and enumerates the simple dual paths in nondecreasing length, retaining disjoint owner pairs throughout. If $r$ paths must fit in $m$ remaining contacts, the shortest has length at most $\lfloor m/r\rfloor$. This pruning excludes no feasible matching. The search fails one contact below each minimum and succeeds at the bound. A colour moving oppositely on the lower seam would require $q+1$ other colour paths. Removing the opposing colour and one of those paths gives a cheaper vacancy witness. Thus such a swap cannot lower these minima.

The source face has returned magnetic flux $H_{ff}\delta b_f=1-qx$ in raw units. At $x=1/q$ the squared electric excursion in weak units for $m$ outgoing stock/vacancy exchanges is $1+(m-1)/q^2$. The minimum counts and the fluxes are in the [table](README.md#one-free-field-step-changes-the-test). This squared norm compares electrical excursions across alternative laws on a zero differential opening. It omits preparation and controller costs. The checked controls also use a gain larger than the matched value by one and omit the field step. The first leaves a nonzero return. Omitting the step restores the field for every gain.

**Removing the matching restriction.** If repeated tours are allowed, move one colour around a simple face $q$ times and a lower weak stock around it $p$ times with the same orientation. Approach and return along the same path through vacancies, keeping the other stock parked off that route. On the [same chart](../README.md#a-route-with-no-self-phase), the paths 8–4–7–5 and 9–6–7–5 reach face 3, with oriented circuit 5–21–62–24–2–5. The stations take turns. The common loop has a nonzero face circulation coefficient. With one step before undoing all tours, the residual magnetic flux is proportional to $qx-p$. Hence every positive rational can be selected in this broader class. No such test independently requires nature to select a particular programme.

## Provenance

The [release](../../../../RUNS.md#local-data-and-collider) is `20261203-electric-seams-v1`. The Level 202 radius-7,904 manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The Level 1 manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The checks use the [Collider material reader](../../../experiments/return_balance/walk.mjs) and the [full enrolled chart](../native.mjs), with 80 owners, 105 seams and 27 faces. The measured columns and chart are release inputs. The routes and controls are commissioned on that geometry. Changed-law tests vary the colour transfer gain while preserving the stock columns. No result identifies which stock is a confined constituent.
