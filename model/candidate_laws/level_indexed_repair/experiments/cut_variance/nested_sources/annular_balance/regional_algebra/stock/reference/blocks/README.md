# Three controlled exposures of the same sixteen histories

On bounded Level 202 opening 1525, can three independently prepared exposure patterns all be equilibria for the same area and volume readers? The cut-3 observer journals give a decisive test of that claim. All three preparations deliver every funding setting. Every pairwise funding distribution, and the full distribution of the optional grants at 9, 4 and 6, stay fixed during the comparison. [Registered schedule](PLAN.md)

Each trial starts at the same settled native opening. One unit is delivered to 0 or 3, with optional units at 9, 4 and 6. The withdrawals and receipts in the new local journals recover the grants at clearance, and both endpoints record each ordinary interior payment's payload. We retained 72 baseline slots and 864 control slots. Each slot points to its full fresh record. Identical journal bytes are stored once. Reading the journals without the controller label recovers each enrolled setting and matches its [original 1525 history](../../parity/fresh/README.md).

## What changed for the observers?

Write the four funding bits as the integer $i=2m+d$, where $m$ records the options at 9, 4 and 6 and $d=1$ means donor 3. For $w=7,13,15$, define $s_w(i)=(-1)^{\operatorname{popcount}(i\mathbin{\&}w)}$. Each 24-trial baseline has one occurrence of every setting and a second occurrence of each setting with positive sign. For each of the three directions $v$, maintain full support while shifting probability by $t\,s_v(i)/24$. Two further 48-trial blocks physically realize $t=-1/2,+1/2$. The joint optional-grant distribution remains uniform in every block. The probability of one, two, three or four total grants remains $1/8,3/8,3/8,1/8$. This controls supplied work at these homes. The local stress-energy and the proper volume still require independent measurements.

Pool the original journals of observers inside cut 3. They distinguish twelve classes among the sixteen distinct joint histories. If class $C$ occurs $n_C$ times in a baseline, its probability is $n_C/24$. The signed difference of the two control probabilities gives its exposure derivative $p'_C$. The Shannon slope is $S'=-\sum_C p'_C\ln n_C$. Both controls have strictly positive probabilities on the same support. The exact readings below are $\exp(24S')$.

| Baseline | Direction 7 | Direction 13 | Direction 15 | Deficit below original cut-3 counting ceiling (nats) |
|---|---:|---:|---:|---:|
| 7 | 1/80 | 20/9 | 5/9 | 0.033372234 |
| 13 | 1 | 1/64 | 1 | 0.039738633 |
| 15 | 1/4 | 1 | 1/64 | 0.039738633 |

The original counting stock has one copy of each **distinct** full record. An interior class with $d_C$ distinct completions has counted reference probability $d_C/16$. Repeating a trial changes its exposure, while $d_C$ stays fixed. The last column computes $\ln16-(S+E[\ln d_C])=\sum_C p_C\ln(p_C/(d_C/16))$. Each baseline lies strictly below that ceiling. The finite counting theorem selects no one of these three as an equilibrium. [Counted reference](../../README.md) · [Three measured responses at the uniform reference](FULL.md)

## What the test excludes

Suppose a common apparatus gives a fixed area and volume value to each of the sixteen histories and reports their ensemble means. Its three directional derivatives form the same two vectors across these baselines. Suppose further that at *each* baseline the measured interior entropy is the physical entropy of a ball at equilibrium, and that fixed volume is the only active constraint on these directions. Include the regularity that every direction tangent to the volume constraint is admissible to first order. For an independent linear mean volume these directions lie on exact constant-volume paths here. Stationarity of $S+\eta A$ then puts each entropy-gradient row in the span of the same two vectors. The conversion and volume multiplier may differ across baselines. Constraints on the counted funding marginals contribute zero in these directions.

The measured matrix has rank three. For its logarithms before division by 24, the diagonal absolute value minus the sum of the other absolute entries is $\ln20,\ln64,\ln16$ by row. If each derivative were within $\epsilon<\ln16/72$ of a rank-two account, a nonzero vector in its kernel, normalized to have maximum absolute coordinate one, gives incompatible bounds at that coordinate. The measured product has magnitude at least $\ln16/24$, but its error is at most $3\epsilon$. Thus at least one slope misses by **0.038508177 nats per unit exposure** or more. [Finite-error proof](Blocks.lean) · [Two-reader stationarity theorem](../Reference.lean)

This is compatible with a law selecting a single physical reference. Other surviving accounts include preparation-dependent geometry, nonlinear ensemble reconstruction, an additional varying physical constraint or a physical entropy with more distinctions. The source books alone cannot choose between them. To test which equilibrium occurs, establish the unconditioned physical selection of preparations, a complete calibrated ball and the independently measured area and volume. [Physical comparison](../SPLIT.md)

Run `python3 -ISB read.py` to reconstruct all slot grants, the class slopes and the residual bound. Run `python3 -IB acquire.py` with NumPy to remount every slot on the native law and compare against the [saved journals](books.json.gz). Acquisition checks the [warm opening](../../parity/fresh/warm-manifest.json) before and after the run.
