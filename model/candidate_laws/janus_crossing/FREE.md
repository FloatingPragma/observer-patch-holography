# Can the groups agree without setting the opening or the launch?

**Yes, on all 24 ordinary releases tested.** In Janus Crossing each of [three groups](PAIRED.md) independently recovered the same four possible launches. Each group predicted the changes of a counter and a comparison of signed directions at another group over the last three words. Two extra local answers resolved the four possibilities. No group could explain even its own counter changes by assuming the opening bits all agreed.

This uses a **different instrument** from the two prepared banks. Each group also reads counter changes and the opening reports already delivered to its members. The controller, contact chart and correspondence between words remain supplied. Janus is the reference candidate. The final law remains open.

[Plan](FREE_PLAN.md) · [Reader](free.py) · [Checks](test_free.py) · [Batch receipt](free.json)

## 1 · What is invisible to every counter?

Write $u$ for the opening bits. On each contact the two opening bits agree or differ. Let $F$ sum current disagreements across agreeing contacts and $S$ sum them across the others. These are binary graph Laplacians. Their sum $L$ uses all contacts. Addition throughout is modulo two.

The two product masks receive exactly the same extra contribution at a home. Their difference $D$ therefore follows

$$
 D_{t+1}=D_{t-1}+FD_t+S\sum_{j=0}^{t-1}D_j,\qquad D_{-1}=D_0=d.
$$

The counter ticks when $D$ changes. To compare two possible launch differences, subtract their histories. The equation is linear. So it suffices to find launches producing no ticks between words 1 and 4.

**The invisible changes are exactly $\ker F\cap\ker S$.** Suppose $D_1=D_2=D_3=D_4=c$. Subtract the equations for words 3 and 4 to get $Sc=0$. Word 4 now gives $Fc+Sd=0$. Word 2 gives $d=c$, hence $Fd=Sd=0$. Conversely both equalities keep $D$ constant for every later word. More words on this counter cannot distinguish the alternatives. This proof assumes the full set of homes and uses no tick from launch to word 1.

On the 80-home chart with a uniform opening $S=0$. The kernel has dimension 12, leaving 4,096 indistinguishable differences including zero. A global complement is always invisible. How often do **other** ambiguities survive an ordinary opening?

For independent fair opening bits the probability $p$ satisfies

$$
 0.000045772 < p < 0.000045791.
$$

This bound concerns the full chart. It is a calculation with ideal independent draws. The seeded releases below test groups separately.

1. Enumerate the nonconstant $d$ in $\ker L$, keeping one per complementary pair. There are 2,047. At each home either zero or two contacts cross the cut of $d$. Thus the crossing edges form disjoint cycles of even length.
2. On this list $Sd=0$ suffices. At each home with two crossings the two opposite neighbours must have equal opening bits. Equivalently the binary Laplacian of the crossing edges applied to $u$ vanishes. A cycle of length $m$ costs $m-2$ bits because the two alternating classes each choose one value. A cut with total cost $k$ therefore survives with probability $2^{-k}$.
3. Sum these probabilities to bound $p$ above. The smallest cost is 18 and twelve cuts attain it. For a lower bound take just those twelve, adding their probabilities and subtracting all 66 pairwise intersection probabilities. An intersection imposes both sets of equalities.

The [tests](test_free.py) independently count connected components of the equality constraints and compare the resulting costs with row elimination, including the pairwise intersections. The two exact bounds are $1572741/34359738368$ and $6757478405554109/147573952589676412928$. This explains a loss of information in the uniform preparation. It says nothing about a physical duration per change.

## 2a · What reaches each group

Use the [ordinary repair](law.py) at seeds 14623000 through 14623023. No chosen opening, launch, delay or reflector. Each of the [three groups](PAIRED.md#2b--why-three-groups-suffice) pools its own first deliveries through post-launch word 7. These include the opening from every address. Discard the launch words, all other relays and all later data. Local instruments give the changes of $D$ from word 1 to 2 through 6 to 7, and the paired first-direction comparisons $c$ on words 1 through 7.

First solve the linear equations in $d$ from these changes. Then for each solution use the [comparison formula](PAIRED.md#2a--what-one-home-reads) and solve in the first launch $a$. Try all possibilities within these equations. The implementation stops with an error above 4,096 solutions to an individual system. No tested group reached that limit.

In each of 72 cases the changes left exactly $d$ and $d+\mathbf1$. Only one fit the paired readings. For it, exactly the four launch masks related by channel exchange and simultaneous reversal survived. The control changed the reader's opening to uniform while retaining the measurements. Every group's changes became inconsistent before any comparison of directions.

## 2b · Predictions and scope

Each group predicts the next group's measurements in cyclic order. Score words 8 through 10, including the transition from 7 to 8. Select the supplementary first products locally at the first occurrence of each inferred difference value, in word order then address order. These identify one launch by the two sign reversals in the [paired test](PAIRED.md).

| Check | Correct | Tested |
| --- | ---: | ---: |
| All three groups give the same four possibilities | 24 | 24 |
| Supplementary readings resolve the launch | 72 | 72 |
| Withheld paired comparisons | 5,760 | 5,760 |
| Withheld counter decisions | 5,760 | 5,760 |
| Withheld individual products after the extra readings | 11,520 | 11,520 |

**What carries over to another launch?** For each tested opening, two solutions of the counter equations mean rank 79 regardless of the right-hand side. For the measured difference, the four solutions mean rank 78 for the map from $a$ to the comparisons after removing the offset. Complementing $d$ complements the whole difference history. It preserves the linear part because the extra comparison uses differences among neighbours, and reverses every comparison's offset. The two affine images have the same direction space. If one record in the first lies outside the second, the images are disjoint. Thus for those openings and the measured differences or their complements the four-way distinction holds for **every** $a$. The extra readings still separate the four because their positions depend only on $D$. This is a finite implication. Only the listed 24 launches were run here.

The groups share opening reports and a repair law. A classical screen calculation predicts the entire tested signal. The experiment establishes agreement about a launch and later records. It supplies neither an independent time unit nor a test of gravity, charge or particle mass.

Replay with the [pinned Collider kernel](README.md#replay). The [receipt](free.json) gives the two batch hashes and counts.

~~~sh
python -B -m model.candidate_laws.janus_crossing.free
node model/candidate_laws/janus_crossing/collider.mjs "$LDC/docs/kernel"
~~~
