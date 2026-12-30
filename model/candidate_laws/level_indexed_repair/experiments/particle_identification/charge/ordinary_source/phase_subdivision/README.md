# What should a third of the source-phase exposure read?

**At observer 2 the original conserved ternary source reads zero. If it is a composable phase on the same stocks and doors, one third of the exposure must read a third of a turn there.** Only one relative orientation of the two register lanes admits this subdivision. It assigns opposite coarse phases to grants at 0 and 1. On that orientation there are nine possible fine calibrations, all with the same prediction at 2. Reversing the overall orientation reverses its sign. A further subdivision into three equal parts is impossible for every one of these meters on the complete Level 5 chart. [Calibrated ternary source and native books](../README.md) · [Exact checker](read.py)

### Compare the named sources (2a, 2b)

The five single-grant trials start from the same cleared seed-87491, stock-four, placement-one sphere. The blank makes no payment. Each payer compares its ready door at clearance before and after this grant. Its local issue book determines how much the paid directions changed that door’s calibrated phase. A full turn contributes zero. All working holdings return to the baseline. The observers can therefore pool these door differences after the last issue without being given the grant address. The calculation uses the local order of receipts and issues. The arms are separate preparations.

| Donor | Coarse reading in thirds of a turn | Fine reading in ninths, one choice | What all nine fine calibrations predict |
|---:|---:|---:|---|
| 0 | +1 | +1 | Its reading $b$ is 1, 4 or 7 ninths. |
| 10 | +1 | +1 | The same $b$ as donor 0. |
| 4 | −1 | −1 | The opposite of $b$. |
| 2 | 0 | +3 | **Exactly +3 ninths**, independently of $b$. |
| 1 | −1 | −1 | 2, 5 or 8 ninths, independently of $b$. |

The checker reads all five closing books under every fine calibration. Donor 2 requires no fitted fine gain. With only the coarse reading, both a genuine zero source and a nonzero multiple of three could have given its answer. An independent electrical probe could now distinguish zero from a third turn. Fix the coarse orientation at 0, compare it with a disjoint reference at the same settings, check three identical exposures compose to the coarse result, then read donor 2 against the common collector reference. If orientation is unqualified, either sign of one third is allowed and both differ from zero. Total angular errors below one sixth of a turn give disjoint bands around zero and either prediction. This is a held **calibration prediction**. No interferometer measured these angles here.

### Why only the lane difference divides, and only once (1)

The [classification](../../CLASSIFICATION.md) covers additive conserved readings built from a working site’s stock and ready door on every allowed ordinary payment. At each exposure take phases relative to a common grounded collector. For a sharp phase with coarse order three, every cube root has order dividing nine. In units of a ninth turn let $e,o$ be the fine weights on the even and odd lanes. Let $A$ be the symmetric adjacency matrix of the working homes with collector neighbours omitted. Conservation around every worker’s three doors gives $3e=Ao$ and $3o=Ae$ modulo nine. Congruences at one exposure alone need no continuity or global clock.

Modulo three, the existing chart certificate gives $\ker A=\langle q\rangle$, normalized by $q_0=1$. Use representatives 0, 1, 2 for $q$. Write $e=aq+3x$, $o=bq+3y$. Divide the two balance equations by three and take the inner product with $q$ modulo three. Since $Aq=0$ modulo three, both corrections drop out. With $S=q^Tq=33749$ and $C=q^TAq/3=20182$ this gives $Sa=Cb$ and $Sb=Ca$ modulo three. Hence $b=-a$. The same-sign lane calibration, which matches donor 0 just as well, fails this first subdivision. Ordinary reversal of the common orientation gives the conjugate of every prediction.

For $(a,b)=(1,-1)$ the [certificate](ninths.gz) gives 20,400 home digits $t$ with $t_0=1$, $t=q$ modulo three and $(3I+A)t=0$ modulo nine. Thus $(t,-t)$ is one solution. Any other lift differs by $3(cq,dq)$ for independent $c,d$ modulo three, by the same one-dimensional kernel on each lane. At donor 2, $q_1=0$ and $t_1=3$, proving the branch-independent prediction.

If a ninth subexposure existed, its weights in units of a twenty-seventh turn would solve the same two conservation equations modulo 27. Take their antisymmetric part $(e-o)/2$, permitted because 2 is invertible modulo 27. Its value at home 0 is a unit. Multiply by the inverse of that value to normalize it to 1. Its reduction modulo nine must then equal $t$: any difference is $3cq$ and the value at 0 fixes $c=0$. A further lift $t+9s$ would require $As=-(3I+A)t/9$ modulo three. The left side pairs to zero with $q$. The right side pairs to **one**, by the visible digits. This rules out the ninth subexposure, including corrections that treat the two lanes differently.

The test assumes sharp additive phases, the same working products at each setting, the same zero for collector-relative weights, conservation on all ordinary payments and multiplicative composition of repeated identical exposures. One observed coarse reading at donor 2 does not establish those premises experimentally. If all sites including the collector receive a common ungrounded phase, dividing that uniform phase any number of times is possible. Differently calibrated collectors, other detector degrees of freedom or a phase that need not be conserved on these stocks and doors can give different predictions. The [matter-code theorem](../../../../../openwave/ChargeSpectrum.lean) excludes sharp electric halves on its code. This test qualifies or falsifies a candidate phase family and leaves its identification with electricity, the electron unit and the scope over separately isolatable products open.

On [eight masked chamber standards](chamber/README.md), two independently decoded books already resolve the third turn at fixed gain. A connection to the arrested product is still required.

[Two nine-donor comparisons](common_catch/README.md) recover every ninth from the surrounding observers. The nine answers exclude an elementary electric phase as the universal source reading. A [finite hypercharge action](common_catch/PHASES.md) admits them under a stated coarse calibration.

Run `python3 -IBS read.py` for the exact certificate, physical book readings and both obstruction tests. Run `python3 -IBS build.py` to reconstruct every compressed digit from the complete contact chart by finite elimination.

**Can a nonlinear detector on future records recover the missing subexposure?** Two prepared packets read opposite thirds on every eligible fine calibration. Observer 2330’s query buys 81 payments versus one. After tripling the two inputs, their fresh compact answers agree for every such interrogation. Their genuine relative one-third contrast therefore cannot survive another subdivision with both exposure and preparation composition on that domain. An independent reading of earlier clock and collection counts reproduces all four original angles and gives a different answer at one-third scale. [Four native comparisons and the sharp 27,034-worker bound](packets/README.md)
