# What does 6 learn from one return?

**2a and 2b · Bounded Level 202 · OW-19, OW-26 and OW-27.** At opening 1524 observer 6 learns whether the original interior journals at depth 3 allow one exterior history or two. The answer arrives on 6’s own book. It gives the change in classical interior entropy for **every** small change of preparation weights at the uniform reference. On three other openings this same detector makes mistakes. A longer reading at observer 1 distinguishes the profiles on all four panels.

An exterior gravity test gives a separate constraint. [Three nested groups](EXTERIOR.md) already distinguish every preparation in the wider archive. With a common entropy per area, reweighting these complete classical records alone cannot give the same nonzero inverse-square response in both exterior bands. The proof gives the minimum additional entropy response a proposed explanation must supply.

## One yes or no at 6

The laboratory chooses a donor at 0 or 3, then independently allows a grant at each of 9, 4 and 6. Each grant is one unit. Record the adjustment after warm settlement. For each original interior record let $d_R$ count its distinct exterior completions among the sixteen settings at this opening. $R=3,4,5$ labels contact depth from 0. Keep the original record fixed when counting, before any probe. [Source preparation and accounting](../../../../parity/fresh/README.md)

On matched preparations reserve two clear payload bits. Mark 42, admit one free unit at 6 and let ordinary service clear it. Only a visit makes 42 issue. Its mark then travels with the unit. The laboratory now marks 17 and admits three units there. Observer 6 scans its own incoming payments from launch up to, but excluding, the first carrying the second mark. Did the first mark arrive before this closing receipt?

On 1524 it did on exactly six settings, twice at receipt 2 and four times at receipt 3. Each hit identifies $d_3=2$. All ten misses identify $d_3=1$. Both larger counts are always one. The hit rule here is **(donor 3 or grant 9) and exactly one of grants 4 and 6**. With donor 0 and grant 9 alone versus donor 3 and grant 4 alone, the original books of 6 and 42 match across the two preparations. The first yields no hit and the second a receipt at 3.

Exchanging the marks preserves all answers. Silencing 42 removes the signal. The reader checks the original partitions with and without bit reservation, the payments through first clearance apart from the reserved bits, and the closing payment from 17. Both native service orders agree on all 64 settings and three mark choices. The flag setters, enrollment and admission after clearance are supplied. A positive receipt closes each reading without assigning a duration to silence.

The [unmarked panel plan](PLAN.md) came first. Forecasts from earlier issue records selected 6, 42, opening 1524 and launch one. The [closing test](CLOSE_PLAN.md) was frozen before running the marked instrument. Applying $1+\text{hit}$ as the estimate of $d_3$ gives **14, 10, 16 and 7** correct out of sixteen on 1520, 1522, 1524 and 1525 respectively.

## The measured entropy implication

Give setting $j$ weight $(1+t\chi_j)/16$, where $\chi_j$ is positive one for even parity of the four switches and negative one otherwise. All three-switch distributions and the total grant histogram stay fixed. With the donor as low bit, then 9, 4 and 6, the only pairs sharing an interior on 1524 are $(5,9),(6,10),(7,11)$. Members of each pair have equal parity. Four even and two odd settings give hits, so $r=\Pr(\text{hit})=(3+t)/8$. For $-1\le t\le1$, writing $h$ for binary entropy in nats,
$$
 S_4=S_5=\ln8+h((1+t)/2),\qquad S_3=S_4-r\ln2.
$$
Each merging pair loses exactly its combined probability times $\ln2$. More generally, at uniform weights the probability of the class containing $j$ is $d_R(j)/16$. Differentiating its Shannon entropy under **any** normalized perturbation gives
$$
 \delta S_R=-\sum_j\delta p_j\ln d_R(j),\qquad
 \delta S_3=-\ln2\,\delta\Pr(\text{hit}),\quad \delta S_4=\delta S_5=0.
$$
For the specified parity direction this gives $-\ln2/8$ at depth 3. On 1525 the hit rate instead changes by $-1/8$ while the interior slope is still negative. Ordinary routing can change the return independently of the entropy.

**What an independent survey would test.** Suppose these are physical entropy slopes $s_R=\eta_R B_R$ under the [weak static spherical shell hypotheses](../../../../../../shell_survey/WINDOWS.md), with $B_R=-\delta A_R+2\delta V_R/R$, independent positive conversions and surveyed radii $0<a<b<c$ for depths 3–5. The parity direction at zero then predicts
$$
 U_{ab}=\frac{c_{\rm light}^2 a\ln2}{32\pi\eta_a(b^2-a^2)}>0,\qquad U_{bc}=0.
$$
$U$ averages $r^2\delta(2g_{\rm lens}-g_{\rm motion})$ over squared radius. This contrast leaves the two effects individually undetermined. If $|s_R-\eta_R B_R|\le\epsilon_R$, the inner sign survives when $a\epsilon_a/\eta_a+b\epsilon_b/\eta_b<a\ln2/(8\eta_a)$, allowing also for survey error in the same units. The outer bound is $c_{\rm light}^2(b\epsilon_b/\eta_b+c\epsilon_c/\eta_c)/(4\pi(c^2-b^2))$. The radii, balance, source identity and absence of ordinary scattering as the cause of a physical angle or delay remain to be established.

## Reading all four panels at 1

**Retrospective calibration.** On separate unmarked continuations, give 1 one unit after each ordinary clearance. From the first launch on, concatenate just the incoming contact slots on 1’s book. Discard issues, payloads, admission boundaries and all other journals. The [lookup table](codebook.json) takes only this string. Its targets $(d_3,d_4,d_5)$, counted separately at each opening, are $(1,1,1)$ on 45 settings, $(2,1,1)$ on 12, $(2,2,1)$ on four and $(3,1,1)$ on three.

| Consecutive receipts at 1 | 24 | 25 | 26 | 27 | 28 |
|---|---:|---:|---:|---:|---:|
| Fewest differing slots between two different answers | 0 | 1 | 2 | 2 | 3 |

At 24 the two donor choices on 1522 still collide for masks 0 and 2. At 25 all 57 distinct prefixes have unique answers. At 28 the 59 words correct one arbitrary substitution. At 27 two different answers can yield the same corrupted word. All 64 runs supplied 28 receipts by admission 17. The [reader](local.py) checks all 3,648 unaltered or singly substituted cases. It assumes alignment, with no insertions or deletions. Of nine enrolled callers, 1 needs the shortest fixed prefix on this menu. The others that suffice need 44, 46 or 47 receipts. This calibration has no held-out opening.

## Registered census

Nine callers on each of 64 settings made 24 free admissions apiece, giving 13,824 clearings and 8,750,899 transfers including absorption. Three settings on 1525 repeat the [earlier panel](../README.md). A caller has two comparison targets at its depth. Each joint reading is the target’s first incoming door and the caller’s receipt count to its first return after the visit. Missing visits and returns count as distinct outcomes at clearance. Each opening gives 432 comparisons, each across all 16 settings. A train combines the 24 readings of one ordered pair.

| Opening | Transfers | Visits / returns out of 6,912 | Parity changes, single / train | Sufficient, single / train | $\exp(16S'_3)$ for parity |
|---|---:|---:|---:|---:|---:|
| 1520 | 2,409,902 | 2,020 / 912 | 228 / 18 | 42 / 18 | 1 |
| 1522 | 2,655,057 | 2,279 / 986 | 212 / 18 | 432 / 18 | 1 |
| 1524 | 1,744,604 | 1,757 / 635 | 151 / 17 | 14 / 17 | 1/4 |
| 1525 | 1,941,336 | 2,140 / 903 | 196 / 18 | 3 / 18 | 3/4 |

Only two single comparisons, both on 1524, have identical prior local books at both ends across **all sixteen** preparations. Neither distribution changes with parity. Among singles on 1524 only the first 6→42 comparison identifies $d_3$ setting by setting.

“Sufficient” asks a weaker question. Can one fixed numerical score per outcome reproduce the entropy derivative for **every** perturbation preserving all two-switch distributions? The five Walsh signs on masks 7, 11, 13, 14 and 15 span those directions. For each outcome sum each sign over its settings. A vector $w$ in the kernel of that matrix leaves the full outcome distribution unchanged. Write $v_j$ for the combination of the five signs with coefficients $w$. A score exists exactly when $\prod_j d_3(j)^{-v_j}=1$ for each integer vector in a rational kernel basis. This is the row-space test for the derivative above, evaluated with exact fractions. On 1522 all five slopes vanish, so a constant score suffices. On 1525 the first 6→42 comparison has invisible direction $(0,-1,1,0,0)$ with product 9. Small opposite perturbations preserve its full reading and give different entropies.

## Replay

Run `python3 -IBS read.py`, `python3 -IBS local.py` and `python3 -IBS exterior.py` here. `python3 -IBS forecast.py` reproduces the frozen uncompressed digests from earlier last issues and the source books. With one free surplus the next issuer is forced. It uses its next cyclic door and carries the accumulated marks. All four native panels match these forecasts. For full native reacquisition use the model environment with NumPy and run `python3 -IB acquire.py` and `python3 -IB mark.py`. Both compare against the archived data by default.
