# Unequal probabilities on the last sign order

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Integer reader](unequal_flags.py) · [1,276 transports](unequal_flags.json.gz)**

Every allowed test on at most three copies in the two-index perfect-word experiment has an ordinary Bell model through
$$
 8P(3-2P+2P^2)=39/4,\qquad 0.4874384688<P<0.4874384689.
$$
This removes the [last exception](ORDER_CASES.md) to that guarantee. A [paired violation](PAIRED_SCORE.md) above $0.4937344942$ still leaves a gap. The result concerns the supplied experimental probabilities. It leaves both larger copy budgets at this rate and a microscopic realization open.

The new step is to give different probabilities to success sets of the same size on a given class of masks. For example, $AB$ may be much more likely than $AC$ before averaging over masks. Bob's full sign and flag record has the required product law after the average.

## What remains to check

Apply the [preparation and scalar reduction](COMPRESSED.md) and [call-order proof](ORDER_CASES.md). For each external setting and fixed pre-setting history and coins consider the resulting deterministic Bob policy. After padding, name the three copies in word order on $ABC$, the path of three successes. On the exceptional order all words precede any successful sign on every path. The sign orders on $AB,AC,BC$ are respectively $A,B$ and $A,C$ and $C,B$. On $ABC$ the sign at $B$ comes first.

Use the same independent Alice table signs as in [the parity proof](WORD_PARITY.md). Alice answers $V_{hi}U_h(D_{hi}R_h)^d$ for copy $h$, index $i$ and bit $d$. At each successful query $j$ with submitted word $y$ the scalar demand is $m_h=D_{hj}y_j$, and the physical sign is $V_{hj}u_h$ for compressed sign $u_h$. The transport requires $U_h=u_h$ and $R_h=m_h$ at each success. Conditional on each full record, any one of $U_h,U_hR_h$ per failed copy must give independent fair signs.

As before, align the mask at $A$ with its fixed word to get the half-success law H on four of eight equally likely class triples. Fix the other class at $A$. Write $+$ for alignment at $B$ or $C$ with its word on $ABC$ and $-$ for the other class. The [word and index conditions](ORDER_CASES.md#first-sign-at-b-in-the-remaining-order) force the forms below. All singleton demands have been normalized to zero by flipping $R$ coordinates. Write $a,b,c$ for compressed sign bits after any global flips of $U$ per copy.

| Classes | $AB$ | $AC$ | $BC$ | $ABC$ |
|---|---|---|---|---|
| $++$ | $(1,B_+)$ | $(1,a)$ | $(c,E_+)$ | $(f(b,c),B_+,C_+)$ |
| $-+$ | $(1,a)$ | $(1,a\oplus t)$ | $(d,E_+)$ | $(f(b,c),B_-,C_+)$ |
| $+-$ | $(1,B_+)$ | $(1,C_-)$ | $(c,E_-)$ | $(f(b,c),B_+,g(b,a))$ |
| $--$ | $(1,a)$ | $(1,C_-)$ | $(d,E_-)$ | $(f(b,c),B_-,g(b,a))$ |

Here $B_\pm$ are the two normalized demands at $B$ on $ABC$. The $B$ word is identical on $AB,ABC$, so alignment makes the demand the same on both. The opposite parity on $BC$ gives a constant $d$ in the minus class. Likewise $C_+$ is the constant at $C$ on $ABC$ and $C_-$ the constant on $AC$ in the opposite class. The constants $E_\pm$ are the demands at $C$ on $BC$. All constants use the indicated copy's own class, independently of other masks.

Orient $a$ by the varying demand on $AB$ whenever present, and otherwise by the varying demand on $AC$ if present. The one relative flip $t$ occurs on $-+$. The $A$ index is identical on $AB,AC$, so both use the very same sign mask at that question. Their relative flip is independent of $V$. Orient $c$ on $BC$ when the demand there varies.

In this notation $f$ and $g$ express the demands on $ABC$ in the unaligned classes at $A,C$. Both are nonconstant since both indices vary there. For each fixed $b$ at most one of $f(b,\cdot),g(b,\cdot)$ varies. The second caller makes its choice before learning the last sign. The truth tables can change with $V$ or sign orientation. We use only the following two tests when selecting laws.

1. **Variation.** For some $b$, $f(b,\cdot)$ varies.
2. **Switch with zeros.** On one branch of $b$, $f$ varies and $g$ is identically zero. On the other, $g$ varies and $f$ is identically zero.

These tests can be read directly at fixed **physical** first sign on $ABC$. They are independent of $V$. A sign flip merely exchanges branches or reverses the two possibilities at a later question. They also agree across the four class rows by always evaluating $f$ at unaligned $A$ and $g$ at unaligned $C$, including when only $f$ occurs in the row.

## Getting a sixth H or choosing unequal probabilities

The first 1,166 H transports in the [reader](unequal_flags.py) prove the following sufficient tests. A row gives H **unless** the displayed exception holds.

| Row | Exception to this test |
|---|---|
| $++$ | $B_+=0$ and $C_+=E_+=1$ |
| $-+$ | $B_-=C_+=t=1$, $dE_+=0$, and variation |
| $+-$ | $B_+=E_-=1$ and switch with zeros |

For $++$ and $-+$ the reader loops over all nonconstant $f$ and all constants in that row. For $+-$ it loops over all nonconstant $f,g$ subject only to the condition on the two branches. In each case it verifies every list outside the exception. In particular one of $++,+-$ always supplies H. If two or more rows do, take six classes in total and use [the mixture at mass $3/4$](WORD_PARITY.md#recover-the-product-distribution). All selection is independent of $V$.

Two possibilities remain. For both, orient $b$ so $f(0,\cdot)$ varies.

* **Case 0.** $B_+=0$. Use H on $+-$. Both $++$ and $-+$ meet their exceptions, so $C_+=E_+=B_-=t=1$ and $d=0$. On $--$ the orientation of $c$ is free, so set $f(0,0)=0$.
* **Case 1.** $B_+=1$. Use H on $++$. Both $+-$ and $-+$ meet their exceptions, so $C_+=E_-=B_-=t=1$ and $dE_+=0$. Now $f=(i,1-i,0,0)$ and $g=(0,0,j,1-j)$ in truth-table order for some bits $i,j$.

Give the other three rows the following weights per success set, in units of $1/64000$. The empty weight is the remainder. Use uniform sign strings on each set.

| Case | Row | $C$ | $B$ | $BC$ | $A$ | $AC$ | $AB$ | $ABC$ | Lists checked |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | $-+$ | 15559 | 9559 | 13961 | 4359 | 6361 | 6361 | 3319 | 8 |
| 0 | $++$ | 2400 | 15600 | 400 | 13200 | 8000 | 8000 | 8000 | 8 |
| 0 | $--$ | 7600 | 400 | 8000 | 8000 | 8000 | 8000 | 8000 | 64 |
| 1 | $-+$ | 8599 | 4279 | 9401 | 5719 | 7001 | 6841 | 6999 | 6 |
| 1 | $+-$ | 10400 | 11520 | 4000 | 10880 | 7680 | 9760 | 5760 | 8 |
| 1 | $--$ | 6560 | 9760 | 8960 | 8960 | 7680 | 5760 | 6560 | 16 |

The remaining 110 certificates cover all the indicated possibilities. In case 0 the $--$ row allows either bit for $C_-,E_-$, and all nonconstant $g$ such that only one demand varies on each branch. In case 1 the $-+$ row allows each pair $d,E_+$ except $(1,1)$. The other two rows allow all $i,j,C_-$, as well as both $d$ on $--$. No consistency constraints between truth tables on distinct rows are required beyond the displayed tests.

For each case, adding the three rows and five copies of H gives integer weight $39^s41^{3-s}$ on each subset of size $s$, including the empty set. Division by $8\cdot64000=80^3$ gives the product law at $39/80>P$.

Conditional on a fixed physical path and $D$, its mass is independent of $V$ because it depends only on the selected row and success set. Thus the sign masks remain uniform. They supply independent fair Alice answers on successful mismatches. The transport already gave the failed answers and every successful match. This proves the joint law on all Alice paths, including adaptive ones. Use [independent activation](WORD_PARITY.md#recover-the-product-distribution) to lower $39/80$ to $P$ for these policies. On proper active subsets force the other failures and apply the two-copy rule. The same Alice table prior works for every policy, including those treated directly at $P$. This proves the asserted guarantee.

## Replay

Run `python3 -IBS unequal_flags.py`. The reader uses [the scalar table conventions](compressed.py). Each certificate supplies an integer multiplier $L$ followed by 152 nonnegative allocations. The capacity of each scalar table is $8000L$. A signed record with $r$ failures has mass $2^r L$ times its indicated integer weight, including weight 8000 for H. Residual entries give the empty record. The reader checks every table, record and failed-slot product exactly. The [optional search](find_unequal_flags.py) regenerates the allocations using NumPy and SciPy. Run [order_cases.py](order_cases.py), [word_parity.py](word_parity.py), [switches.py](switches.py) and [flag_laws.py](flag_laws.py) for the earlier checks used in this argument.
