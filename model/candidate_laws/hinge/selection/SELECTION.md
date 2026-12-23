# Conditional maximum randomness on the signed menu

[Hinge](../README.md) · [Scorecard](../SCORECARD.md) · [Order equations](PROOF.md) · [Exact calculation](certificate.py) · [Book checks](test_selection.py)

**The two central observers prefer the same reply rule on the balanced menu.** The sum of local entropies selects the means $c=3/5$ and $s=4/5$ from the common response functions allowed by the [order tests](PROOF.md). The values give the probabilities in [the signed update](../memory.py) for every request on the menu. The conclusion depends on which parts of the earlier record the answering device may use. A device with access to one more part of that record can give a larger entropy.

## Premises

1. Use [the schedule](../signed_service.py) with fixed settings, copies and resets. One panel asks the nine terminal pairs on T, U and D and the additional YZ pair on F. The service includes both terminal orders and the registered D delays. Compare the joint distributions after matching all sign occurrences. Each trial starts from the blank five-cell instrument.
2. Give each cell's book weight one. Use a raw reference with an independent uniform sign in every scheduled sign slot, including relay slots. Two authors of a shared post see the same raw sign. The reference has constant mass on each book of that shape. The feasible laws require faithful copies. Thus minimizing the sum of local divergences is equivalent to maximizing the sum of local entropies. This calculation holds the earlier, unsigned part fixed.
3. For an individual trial impose the sharp and weak **common names** of [the finite proof](PROOF.md). For the extension to mixtures below, a single component governs a whole trial and the mixing weights are common across settings, orders, delays and trials. Permit arbitrary correlations between trials preserving those marginal laws.

The ideal probability model allows fresh draws. The two seeded records test its implications on issued comparisons. They cannot establish independence of ideal random inputs.

## What enters each entropy

Use the screen labels 0, 1, 2, 3 and 5 of the service. Hubs 0 and 1 each see every sign directly or through the shared copy. Deterministic duplicates add no entropy. Helpers 2 and 3 see fair preparatory signs. For a delayed helper, matching the full joint law preserves this marginal. Helper 5 sees its own initial Y sign, its contact with 0 and both F answers. **Sum out the unobserved earlier signs before taking this helper's entropy.**

In one terminal order subtract the common fair preparation terms, 190 bits at each hub and two bits at helper 5. The other helpers' contributions are common to all alternatives. The 190 are six per T or U trial, eight per D and ten on F. Each hub retains 56 terminal signs and ten potentially biased preparatory contacts. The table shows the variable contributions in bits per panel. All schedules give these contributions after matching signs.

| Sharp contrasts | Hub 0 | Hub 1 | Helper 5 | Total |
|---|---:|---:|---:|---:|
| $3/5,4/5$ | 50.487553 | 50.487553 | 1.468996 | 102.444102 |
| $-1,0$ | 47 | 47 | 2 | 96 |
| $c=0$ | at most 49 | at most 49 | at most 2 | at most 100 |

**Why the third row is bounded.** With $c=0$, the [helper identity](HingeAccess.lean) gives $s=\pm1$ and $w=s^3$. Given earlier signs, all ten active contacts are determined. On U, the three settings with $X_0$ and the three with $Z_1$ each lose that terminal bit. On T.ZX one fair reply fixes the other up to the known polarity. Thus at most $66-10-6-1=49$ bits per hub survive. This argument requires no equations on an inaccessible D branch.

[The certificate](certificate.py) evaluates the actual `memory.check` at 70,906 distinct requests on 80 schedules and compares 111,616 complete sign assignments, including zero-weight cells. These are exact branch calculations. No simulated frequencies enter the ranking. It represents a probability by a fraction, reduces its logarithm to arguments $1/2\le p\le1$ by powers of two, and sets $z=(1-p)/(1+p)$. The sum $2\sum_{k=1,3,\dots,31}z^k/k$ underestimates $-\log p$ by at most $2z^{33}/(33(1-z^2))$. The same bounds on $\log 2$ give rational bit intervals. The reported totals have interval widths below $10^{-8}$ bit. The displayed values are rounded.

## When a hidden choice can change the answer

Suppose the trial law is a mixture as specified above. Let $r_1,\ldots,r_6$ denote the preparatory signs, with contacts included. Each row gives two oriented replies $U,V$. The earlier report sets the convention for reading the second.

| Trial and order | $U$ | $V$ | Common mean within a component |
|---|---|---|---|
| T.ZY, Y first | $r_5Y_1$ | $U r_1 Z_0$ | $c$ |
| U.XZ, Z first | $r_2r_3r_4r_5Z_1$ | $r_6Z_1X_0$ | $s$ |

In a component with mean $x$, the first request and both conditional second requests have the same oriented name. This holds for all 64 preparatory words on each row. For example, dividing out the common factor of two from each sharp update gives $15/25$, $24/40$ and $6/10$ for the oriented T requests. They reduce to $3/5$. The two questions have different prefixes. Equality of these ratios does not force equality of the full histories.

Require that swapping second answers between two independent repetitions with the same oriented request preserves the paired probability. For probabilities $a,b,c',d$ of $++,+-,-+,--$ this gives $ad=bc'$. Within component $i$, both means equal $x_i$ and the product mean equals $x_i^2$. With positive weights $\lambda_i$ summing to one,

$$
0=4(ad-bc')=E(UV)-E(U)E(V)=\sum_i\lambda_i(x_i-\bar x)^2.
$$

[Cut.splice and Cut.no_switch](Cut.lean) prove the covariance and variance steps. Applying them to both rows fixes $c$ and $s$ across components. The order equations then fix every reachable table if $c\ne0$. When $c=0$, the same sign of $s$ across components preserves the deterministic losses of the third row above.

**A different route using actual replies.** In [the issued T record](../records/t_questions.json), take ZX with cell 1 first and the seven-sign prefix $+,+,+,-,+,+,-$. The last sign at 0 is positive three times and negative twice in opening 321, positive once and negative twice in 881. These are counts of shared trials, each counted once. The [test](test_selection.py) reads them from the two authors' shared sequence. Under the stated reset, common names and reliable reporting, both answers require positive probability. [Support.two_replies](Support.lean) then fixes the branch for a single meter. For mixtures the first exchange suffices to make $c$ common before applying that support test. The T.ZY oriented counts over both orders are $(986,248,240,62)$. A finite sample cannot establish the exact zero covariance used in the mixture theorem.

## The information projection

For fixed trial marginals the independent product maximizes the sum of the local entropies by subadditivity. Equality at either hub forces the joint law of the public signed trials to factor, since each hub recovers all trial reports. The two hubs use a fixed menu and trial boundaries. A seed or private random tape is outside the public sample space.

[Projection.Cover](Projection.lean) states the general hypotheses. Write $P_h$ for the selected marginal, $Q_h$ for a feasible alternative and $T_h$ for the raw reference. Require support containment $Q_h\ll P_h\ll T_h$ and equality of the two expectations of $\log(P_h/T_h)$ under $P_h$ and $Q_h$. Here the raw log mass is constant and the product log mass sums the individual projected trial log masses. Their expectations are fixed by the trial marginals. Therefore

$$
D(Q_h\Vert T_h)-D(P_h\Vert T_h)=D(Q_h\Vert P_h).
$$

[Projection.gap, strict and spec](Projection.lean) give the local identity, strict weighted minimum for a determining cover and an [InfoProjectionSpec](../../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L163-L188). Within this fixed-marginal class any positive weights work. The comparison between competing meters used the balanced exposures and unit weights. The Lean construction requires the cover hypotheses. It does not infer them from the code.

## Three controls

* **Change the exposures.** Three extra U.XZ trials per order leave a preference of 0.072049 bits per panel. Four give the rival a 2.051969-bit advantage. Optimizing separately after a future choice could change earlier odds.
* **Choose a private meter per trial.** A fair mixture of the two full solution laws gives 116.381847 bits. It keeps the order comparisons but violates the exchanges. For instance the T row has variance $16/25$ across the two component means.
* **Use more of the public history.** On T.YY orient the terminal signs as $A=-r_1r_2r_3r_4Y_0$, $B=r_5Y_1$. Their means are $a=12/25,b=3/5$. Change only the product mean from $4/5$ to $84/125$. Use $(1+ia+jb+ijr)/4$ for the joint cell with replies $i,j$ and product mean $r$. The first report uses the same marginal. The last reporter knows the earlier sign and uses the corresponding conditional probability. Both orders preserve the new joint law. This keeps support and both exchange tests above, while raising the balanced sum by 0.327489 bits. It violates another common-name condition.

The last control isolates the unresolved premise. Which part of the earlier public record can the physical device use when it answers a repeated request? Settlement and agreement on copies alone leave this choice open.

## Reproduce

From the repository root run the direct checks and the exhaustive finite comparison.

```sh
python -m pytest -q model/candidate_laws/hinge/selection
python -m model.candidate_laws.hinge.selection.certificate
```

For the scalar, memory and projection proofs use the repository's Lean environment. The checker builds temporary local modules for [Support](Support.lean) and deletes them on exit.

```sh
cd Lean
lake build ObserverPatchHolography.CoreAxioms InformationProjection.GlobalObjective
lake env python3 ../model/candidate_laws/hinge/selection/check_lean.py
```
