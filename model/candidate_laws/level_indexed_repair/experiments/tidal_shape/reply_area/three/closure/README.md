# How much geometry do the observers have to supply?

**2a and 2b · OPH-15 and OW-26.** On a twelve-station tree two observers compare where payments went. Counting how often each available choice was used leaves up to two independent ambiguities in their contact counts. **Two additional comparisons at a third observer fix all fourteen readings.** Requiring both sets of readings to fit three displacement vectors gives exactly the same answer, without using a paid ruler in that test. The weights of the individual histories can remain unknown.

[Survey plan](PLAN.md) · [Cycle records](../../../../../openRSI/community/paired/four_cycles.gz) · [New purchases](survey.json.gz) · [Exact proof](geometry.py) · [Replay](read.py)

[Six outside observers](HISTORY.md) can forecast both neighbourhoods before the central books are opened. Directly checking the conditional frequencies at a centre already exposes its contact counts. The balance proof below concerns which values are compatible with those checks. The outside prediction withholds the centres and all their neighbours.

## Which records?

Use [Community’s placements and short cycles](../../../../../openRSI/community/paired/README.md). X, Y and the balancing observer at position 6 are respectively 38, 33 and 0 on Level 2 and 12, 5 and 0 on bounded Level 202. On each preparation admit one unit at position 1, let the payments clear and repeat. Immediately before each grant register the last numbered issue of each observer. The intake at 1 registers the comparison. An unchanged book gets no extra tick. Neither the service order nor these 865 registrations define a common duration.

Take complete cycles with any **common** distribution over the 126 cycles, weighting the 865 cuts within each equally. Mark a contact if either endpoint last paid the other. X uses neighbours (1,2,3) in chart order and Y uses (6,8,0). Given the three neighbours’ last door numbers, a centre cannot pay a neighbour already pointing in. Require every available choice to occur equally often within each observed triple in the pooled records. This is [saturation of the conditional entropy bound](../../../../../openRSI/community/paired/WEIGHTS.md) at both centres. The two exits at a leaf retain separate numbers.

At position 6 compare the last payment to each neighbour $v$ against the direct outlet on cuts where $v$ was available. Write

$$C_v=\#(6\text{ last paid }v)-\#(6\text{ last used outlet and }v\text{ did not last pay }6).$$

The first term already requires availability. **If $C_7=C_3=0$ in the pooled records**, all fourteen frequencies are forced. In units of $1/12110$ they are

| Centre | Singles | Pairs in order 12, 13, 23 | Triple |
|---|---|---|---|
| X | 7042, 7398, 7482 | 3754, 3838, 4194 | 1974 |
| Y | 7185, 7237, 7482 | 3742, 3987, 4039 | 1974 |

These give the [equal work volumes and smaller surface at Y](../SURFACE.md) for the centred ellipsoids. The entropy increase at Y is $18\ln(3/2)/12110$ nats. The result concerns two local sets of displacements. It supplies no flat embedding of the combined chart.

## Why these comparisons suffice

On the fixed tree, cyclic rotations relabel numbered doors. Swapping indistinguishable outlet destinations at tips and interchanging the two sibling tips below 2 or 9 leaves the experiment invariant. Reversals at 0, 3, 6 and 8 therefore give sixteen cases. In each, the replay enumerates every last-door report without a mutual pair. On a tree this excludes every closed path. The 108,990 reports split exactly into 126 cycles of length 865 under the cleared grant.

Each row of a matrix has one count per cycle. Take the all-ones row and the 56 available-choice differences at X and Y. Their exact rank is 16 in four cases, 15 in ten and 14 in two. Appending the fourteen contact rows always gives rank 16. So does appending the two $C$ rows alone or together with all contact rows. Thus every contact row is a linear combination of normalization and the tested balances. The uniform list has zero differences and gives the table. That fixes the answer for *every* mixture meeting the same tests. A missing rank really allows variation because the uniform list lies strictly inside the probability simplex.

## An independent way to remove both ambiguities

Retain only the X and Y equalities. Write all counts **per 865 cuts**, so the reference counts are the table entries divided by 14. Let $h$ be the change in the single count on the shared XY contact and $q$ the change in Y’s triple count. The very same rank test, applied to residuals with mean zero, gives the following changes in table order.

* At X the changes are $h(0,3,3,1,1,4,0)/3$.
* Once $h=0$, at Y the changes are $q(-2,-4,0,-3,1,-1,3)/3$.

For every cycle $-66\le 7h\le60$ and $-12\le q\le12$, hence also for every mixture. Ask if **one real Gram matrix at each centre** can have the seven observed frequencies as principal minors. These would be the three squared lengths, three squared parallelogram areas and squared volume of three displacements. No work data, angles or row sums enter this requirement.

For counts $(a,b,c,d,e,f,g)$ and $n=865$, put $u=ab-nd$, $v=ac-ne$, $w=bc-nf$. These would be the squared off-diagonal entries of $nG$. Its determinant requires

$$J=(n^2g-abc+aw+bv+cu)^2-4uvw=0.$$

Substitution at X gives $J=-1101387200h(7h-1068)^2/189$. Thus $h=0$. At Y this leaves $J=2992900q(7q+715)^2(7q+33591)/3087$, hence $q=0$. The code checks both identities at seven rational arguments, enough for polynomials of degree at most six. At the resulting counts the positive square roots give positive definite matrices with exactly those minors. The determinant fixes the product of the three off-diagonal signs. Reversing individual vectors accounts for the remaining sign choices. The passive work response below checks the positive convention.

This proves a unique **answer for the contact frequencies** under either test. The two local Gram interpretations are a restriction on the allowed descriptions. The third observer’s comparisons offer a way to obtain the same numbers without that restriction.

## What observer 0 actually contributes

On the two original placements, denote by $U,E$ the mean number of last issues from position 6 to the tip 7 and the collector respectively, counted at the registered cuts. Put $D=3U-2E$. The first cycle of each of 126 preparations gives the same local word at 6 up to cyclic shift by whole receipt and issue pairs. Each time there are 27 actual issues to 7, nine returns and 27 issues to the collector. The ratio of net to direct payments is $18/27$. Matching $U/E$ to that ratio is $D=0$. The local letters alone leave **35 different** values of $D$ from −42 to 48. Their placement among the cuts matters.

On these two placements, under both centres’ equalities, the residual ranks give $C_7=C_3=14h$ and $D=42h$. Thus one registered comparison suffices here. On Level 2 the equalities already force the table. On bounded 202 the [two endpoint lists](../../../../../openRSI/community/paired/WEIGHTS.md) give $D=3,-4$ and pair-sum gaps $1,5/3$ respectively. Each fails both Gram identities. The equal-weight pool on each placement passes all tests. This checks a controlled selection of preparations. A reason for an unassisted observer to obtain that selection remains open.

The converse control uses bounded 202 preparations $(13,1,2)$ and $(12,1,2)$ in Community’s order. Their $(C_7,C_3,D)$ are $(-3,-8,-17)$ and $(3,8,14)$. Equal weights balance both $C$ readings yet give pair sums 842 and 847. Weights 14 to 17 instead balance $D$. Neither mixture meets the central equalities.

## A separate measurement on cleared copies

Use the positive Gram matrices. In the [passive branch response](../read.py), for distinct $i,j,k$ the return fraction is $r_i=G_{ii}-G_{ij}G_{ik}/G_{jk}$. This follows by cancelling the common term of the form $zz^T$ added to the diagonal of return fractions. Root the chart at X. A tip returns one third. A branch returns $1/(3-\sum r_{\rm child})$ by counting the receipts needed per full turn. Thus at 9 use $r_9=3-1/r_8$.

Let $M_{ij}$ be predicted full turns at $i$ per unit bought at $j$. At X start with $M_{00}=1/(3-r_1-r_2-r_3)$. In chart order, for child $i$ of $p$ use $M_{ij}=M_{ji}=r_i M_{pj}$ for $j<i$ and $M_{ii}=r_i+r_i^2 M_{pp}$. The replay checks every entry against the unit balance $3M_{ij}-\sum_{u\sim i}M_{uj}=[i=j]$. The known tree and full turns also suffice to solve these equations directly. The new experiment checks the identification of the two responses, independently of the earlier six-reader purchases. It cannot select the distribution over cycles.

On fresh copies with seed 1492, prime and clear one extra per worker. From that same opening separately buy 108,990 units at each of the twelve stations. All **576 turn counts** across two placements and both receipt priorities match, with every numbered door restored. Both service traversals give identical books. Buying one less at 7 breaks restoration in all four controls. These checks are deterministic. Work length, elapsed time, proper area, stress and free fall still need a common physical calibration.

Run `python3 -IBS read.py` for the full proof and replay. Run `python3 -IB acquire.py` with the repository environment to reproduce the [new records](survey.json.gz) under both traversals.
