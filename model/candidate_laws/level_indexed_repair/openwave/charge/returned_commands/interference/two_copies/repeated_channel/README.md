# Can a repeated command establish its own relative half-turn?

Two counting rates can test whether a command acts reversibly on the two order records of a retained product. The experiment needs a detector that distinguishes an independently prepared pair from the corresponding incoherent mixture. Observer 1301’s archived fair independent marks give exactly the mixture rate, ¼. They cannot identify a phase. The result here is a finite implication for a detector with measured contrast. [Native counting records and calibration](../README.md) · [Verifier](check.py)

## An independent reading on the existing grants

On each opening with both sources set to mark 1, read how many times the opposite station **1311** paid collector 1306. In opening order 42, 2, 15 and 0 those numbers were **0, 2, 1, 1**. On the changed door they were **0, 1, 1, 1**. For each of the remaining 24 archived trials read only the **first issue at 1676**, where both source marks have already arrived. Predict a hit at 1301 precisely when the corresponding 1311 calibration made one payment and 1676 issued the joint mark 3. This predicts **24 of 24** locally closed 1301 readings, including the change in opening 2. The two prediction inputs come from other notebooks. This is a retrospective check on the complete archive.

If the four openings are equally enrolled independently of the mark pair, the primary hit rate is exactly half the fraction of trials where 1676 reads two different marks. The changed door gives three quarters of that fraction. With the same single-source population $p$ at both inputs, let $C$ be the covariance of their binary marks. The primary rate is $V-C$, so **every** apparent deficit $G$ obtainable by reweighting these preparations is exactly the source covariance. At any bias, independent classical sources give zero deficit. An eventual coherent instrument has to distinguish the preparations that this joint-source comparison fully accounts for. [Deposited observer books](../books.json.gz)

## What to measure

Use independently made, identically prepared copies of the same qualified two-dimensional product. On a common, inclusive detector calibrate the four ordered basis pairs to rates 0, ½, ½ and 0. Measure the one-copy population $p$, set $V=p(1-p)$, and measure the undriven pair rate $q_0$. Require a resolved deficit $G=V-q_0>0$.

1. On each sharp basis input separately, check that a single use returns the same basis reading with certainty. Include losses, transfers out of the tested mode and wrong outcomes in this check. The two sharp sectors on the tested mode must each be one-dimensional.
2. Apply the command once to one retained copy and leave the partner alone. In a second arm drive the other port. Average their two rates to obtain $q_1$. Repeat with two successive uses on one retained copy to obtain $q_2$. Keep the source, opening distribution and detector fixed.
3. Set $a=(V-q_1)/G$ and $b=(V-q_2)/G$. A fixed physical quantum channel on this mode requires $2a^2-1\le b\le a^2$. Its squared coherence retention is $2a^2-b$. If $q_2=q_0$ and $q_1\ne q_0$, the command is precisely a relative half-turn on this mode. It predicts $q_1=V+G$. A one-use reading of $V+G$ also suffices on its own.
4. Reserve a third application. Its inclusive rate must be $V-G(3ab-2a^3)$. At a half-turn the fourth rate must return to $q_0$. A sequence of distinct operations can pass the first two settings and fail on the third.

The command must implement the same channel on each use, including the return of any controller memory relevant to the next use. The two copies must be independent conditional on the fixed preparation. The enrolled pair must also be independent of the detector opening. The native second pass at catcher 33363974 distinguishes orders 012 and 021. A transfer of those product records to a phase-sensitive two-copy detector is still required. [Retained product](../../../../../../experiments/particle_identification/families/chiral_count/flavour/product_command/shutter/second_pass/README.md)

## Why the readings determine reversibility

Let $K_j$ be the single-use Kraus operators. A zero probability of changing input 0 gives $\sum_j|\langle1|K_j|0\rangle|^2=0$. Testing input 1 gives the other off-diagonal zero. Thus $K_j=\mathrm{diag}(u_j,v_j)$. Trace preservation gives $\sum|u_j|^2=\sum|v_j|^2=1$. An off-diagonal input entry $c$ becomes $\lambda c$ with $\lambda=\sum_j u_j\bar v_j$ and $|\lambda|\le1$. This allows real loss of coherence. Every point of the disk is achievable by a phase rotation followed by a mixture of identity and phase reversal with probabilities $(1+|\lambda|)/2$ and $(1-|\lambda|)/2$.

The calibrated detector has a single unknown off-diagonal entry $z$ between 01 and 10. Its undriven rate is $V+2\operatorname{Re}(z)|c|^2$. Interchanging the driven port conjugates the rotating factor. The averaged rate after $n$ uses is therefore $q_n=V-G\operatorname{Re}(\lambda^n)$. Consequently

$$
(\operatorname{Im}\lambda)^2=a^2-b,\qquad |\lambda|^2=2a^2-b.
$$

Every allowed pair $(a,b)$ occurs. In particular $b=1$ forces $a=\pm1$, and a changed one-use reading selects $-1$. For arbitrary $n$, the normalized contrast $s_n=(V-q_n)/G$ obeys $s_{n+2}=2a s_{n+1}-(2a^2-b)s_n$, with $s_0=1,s_1=a$. Complex conjugates remain indistinguishable. A common scalar phase cannot be observed by this measurement.

**Where it enters OW-01.** If the tested mode is the physical weak doublet and an independent determinant-electron comparison on the same command gives $d=-1$, the inferred channel identifies the doublet half-turn. Indeed any doublet matrix $A$ inducing this channel must have $A=e^{i\theta}\operatorname{diag}(1,-1)$, and $\det A=-1$ gives $e^{2i\theta}=1$. Its eigenvalues are $+1,-1$. The competing $A=iI$ has the same determinant and predicts an unchanged first reading. The separate odd closed winding and coverage of isolatable products remain premises of the half-charge exclusion. [Weak reversal criterion](../../../../determinant_sweep/adjoint/README.md) · [Sweep and product proof](../../../../determinant_sweep/README.md)

**Resolution.** If the data bound $b\ge1-\eta$, $0\le\eta<1$, and select the negative branch (for example $a<0$), then $|1+\lambda|^2\le2(1-\sqrt{1-\eta})$. This follows from $a^2\ge b$ and $|\lambda|\le1$. For a one-use bound $a\le-1+\eta$, the corresponding bound is $|1+\lambda|^2\le2\eta$. These bounds use exact basis preservation. Propagate the joint uncertainty in $p,q_0,q_1,q_2$ when bounding the normalized contrasts. A sample of sharp basis returns also needs an error allowance.

For a trace-preserving qubit instrument with basis-error probability at most $\epsilon_i<1$ on input $i$, let $d^2=2\sum_{i=0,1}(1-\sqrt{1-\epsilon_i})$. In a Stinespring implementation, replace each output column by its normalized projection onto its correct basis outcome. The two replacement columns are orthonormal. The squared length of each correction is at most $2(1-\sqrt{1-\epsilon_i})$, so the operator norm of the change is at most $d$. For an input with a reference, its output trace distance from this exactly basis-preserving channel is at most $d$ by purification and trace-distance contraction. Telescoping bounds the change in each enrolled $n$-use probability by $\min(1,nd)$. Enlarge the probability intervals before applying the branch test. Additional source, detector and leakage errors require their own bounds. [Detector calibration and input errors](../README.md#unresolved-modes-contamination-and-resolution)

## An unfitted comparison and a changing-command control

The table gives exact paired rates for a balanced pure source and the antisymmetric detector.

| Qualified channel or control | Idle | One use | Two uses | Third, held | Fourth, held |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixed rotation, $\lambda=(-3+4i)/5$ | 0 | 2/5 | 8/25 | 2/125 | 288/625 |
| Fixed damped response, $\lambda=-3/5$ | 0 | 2/5 | 4/25 | 38/125 | 136/625 |
| Half-turn, half-turn, then identity | 0 | 1/2 | 0 | 0 | — |

The first two models have identical one-use readings. Their second-use rates predict different held outcomes. A quarter-turn followed by its inverse gives 0, ¼, 0 and violates the fixed-channel inequality. The third arm matches even the first two half-turn readings and fails the third. These are exactly evaluated alternatives. They describe proposed readings on the native catcher.

A further control tests why the two sharp basis exposures matter. Measure the sign in the coherent $+$ and $-$ basis and prepare the opposite sign. This fixed physical channel reproduces the entire ideal half-turn sequence on an initial $+$ preparation. Either sharp order input returns the wrong order half the time. Those two independently measured retentions distinguish the channels even when the echo alone is perfect.

Run `python3 -IBS check.py`. It rereads all 32 native detector books, recovers the zero contrast in the primary mounting, and checks the predictions by direct two-copy matrix traces on 1,902 source, meter and channel combinations. Identifying electric charge also requires a common independently calibrated electric reference, its action on these same isolatable products and coverage of the allowed product sectors. [Electric identification](../../../../determinant_sweep/README.md)
