# What two paid apertures remember about an icosahedral turn

On a complete Level 3 sphere, four of six releases from pole 1 passed the first aperture at pole 0. **None of those four reached observer 2181 when the second aperture pointed opposite the preparation.** With the second aperture at pole 3, three reached 2181. Starting a fresh six-release pole-0 preparation sent two through the same opposite-pole aperture. Thus reaching the first open aperture retains information about how the release was prepared. The two nonparallel qubit frames that fit every earlier single-aperture count predict an opposite-pole arrival fraction of **1/5** on the original preparation. [One-aperture calibration](../../../../experiments/particle_identification/matter/spin/turn_aperture/README.md) · [Registered test](PLAN.md) · [Bilateral books](books.json.gz)

### What the observers record

A pole preparation enrolls the six sharp input directions in its icosahedral star once each. A funded release pays freely along the mounted guide. At each output direction its last inlet and the adjacent gate are now two independently set apertures. An occupied station can forward its receipt. A vacant station catches it. Both ends write each payment. On a pass through both apertures, 2181 receives from 1826 on credit 1 and sees the closing payment from 2182 on credit 2. On a stopped flight its first receipt is the closing payment. The first filter's successful payments are counted even on trials that stop at the second. The guide runs once from source to catcher with no intervening reset, grant or measurement instruction.

| Preparation | First aperture | Second aperture | First payments / six | Arrivals at 2181 / six |
| --- | --- | --- | ---: | ---: |
| Pole 1 | 0 | 10, opposite 1 | 4 | 0 |
| Pole 1 | 0 | 3 | 4 | 3 |
| Pole 0 | 0 | 10 | 6 | 2 |
| Pole 0 | 0 | 0 | 6 | 6 |

The first row repeats for the five neighbours of pole 0, each followed by its own opposite aperture. With the first bank completely open, all compact words match the original one-aperture experiments. The two-stage archive has **936 one-grant trials and 78 source-off controls**, split between the direct guide and a mounted 72° proper turn. These are exact fractions on the enrolled settings. The pooled pole menus reuse sharp-sector trials.

### A prediction from single-aperture counts

Let $G_{AC}=2p(C\mid A)-1$ be the measured contrast for direct preparation A and analyzer C. Think of an antipodal pair of input directions as two possible signs of one label. Every pole star accepts exactly one sign of each pair. If the passing flight retains that sign, the indicators that it passes filters B and C are $(1+s_A s_B)/2$ and $(1+s_A s_C)/2$. Their product gives

$$p(B\text{ then }C\mid A)=\frac{1+G_{AB}+G_{AC}+G_{BC}}4.$$

After the turn, replace A by its measured image. This predicts **576 of 576** pooled two-filter counts using direct one-filter contrasts, the turn calibration and no new fitted values. The control with two identical apertures tests repeatability. The initially vacant first or second station localizes where a rejected release ended. [Ticket reader and finite checks](read.py)

### Which quantum description could give these readings?

Consider a single transmitted qubit with a classical choice of frame shared by preparation and analyzers. The frame distribution is independent of the selected poles. The two aperture operations are fixed at their respective stations, and the second receives the surviving qubit. The inference treats the full registered finite enrollment as the probability table to be reproduced exactly. A stochastic alternative tested with six random draws could also produce a sample with zero arrivals. An additional record of the input pole delivered to the second apparatus would enlarge this model.

The perfect positive and antipodal standards force the two preparations to be opposite pure states and the analyzing effect to be a rank-one projector in each contributing frame. This holds almost surely because the observed probabilities are exactly zero or one. For aperture B the first bank independently passes all six B preparations, rejects all six opposite ones, and the second B passes every repeated success. A quantum instrument with a rank-one success effect has Kraus operators of the form $|v_j\rangle\langle B|$. Its successful output is independent of the incident qubit; the repeat test fixes that output to B. In a given frame put $x=|\langle B|A\rangle|^2$. The joint probability of passing B and opposite A is then $x(1-x)$. In either of the earlier icosahedral qubit frames, the squared Bloch-axis dot product is $1/5$ on each of the five tests, giving $x(1-x)=1/5$. For an exact zero in a general mixture, each nonnegative contribution must vanish. Hence every A axis is parallel or antiparallel to B in each contributing frame. A measured upper bound $L$ on the joint arrival fraction would bound the share of either previous ideal frame type together by $5L$ under these same calibration assumptions.

**The six effective labels and their weights are forced in this model class.** Choose one pole from each antipodal pair, using pole 0 and its five neighbours. The six signs of their now collinear axes form a string $s$. Overall reversal has no effect, so set $s_0=+1$. The measured contrast matrix obeys $G=\mathbb E[ss^T]=I+S/3$, where $S$ has zero diagonal, off-diagonal entries ±1 and $S^2=5I$. Its entries give $\mathbb E[s^TSs]=10$. Among the 32 strings, exactly six achieve 10, ten achieve 6, ten achieve −6 and six achieve −10. Only the maximizing six can occur. The reader extracts them from $S$ and then compares them with the six physical antipodal direction pairs. Giving each weight $1/6$ reproduces $G$. Since $(I+S/3)(I-S/3)=(4/9)I$, the six signature columns span six dimensions. Inverting their matrix on both sides of the mixture identity proves the weights are unique. Frames with identical binary signatures can still have different unmeasured properties.

**What moved under the turn?** After 72°, each prepared pole has a unique certain analyzer. These readings determine the twelve-image permutation. Within each qubit frame, six pole preparations give the very same input sign. A common gate acting on that input must meet all six corresponding output certainties. Exactly one oriented output signature satisfies them. Thus a shared-frame description allowing the apparatus to transport its labels must reproduce the measured permutation on their signatures: **one of six antipodal pairs stays in place, five move**. A gate acting solely on the binary state within each fixed frame cannot do this. Iterating the inferred one-turn permutation predicts **all 432 pooled single-aperture counts** on the previously archived second, third and fourth power guides. The guides were mounted separately. Their agreement tests composition at the level of the observer's counts.

### OpenWave interpretation

This is a test of a spatial orientation standard and binary selection in the same paid flights. Twelve orbital directions, the three-dimensional proper-turn geometry and their mounting are supplied. The readings diagnose the extra directional information that a qubit account would have to transmit. A charge retest of the same released target, a calibrated spin projection and interference between two lifts of a full turn remain independent measurements for OW-05, OW-06 and OW-07. [Spatial-versus-weak charge test](../README.md) · [Angular-momentum and ordered-turn tests](../../README.md)

Run `python3 -IBS read.py` to verify the paired tickets and all numerical claims with the standard library. Run `python -IB acquire.py` in the reference simulator environment to reacquire the complete-sphere books.

A single released payment can now encounter successive 72° orbital advances on one fixed guide. [Continuing experiment](orbit/README.md)
