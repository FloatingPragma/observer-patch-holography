# Can an auxiliary observer supply a missing charge transition and come back unchanged?

**A finite bank of stocks must show a change, even when observers keep only successful returns.** If the proposed transition takes one count bin from a bank with bins 0, 1 and 2, and succeeds half the time, some set of count readings changes probability by at least **1/6**. This holds even for a coherent initial reference. The result limits one way of inferring the charge assignment independently of the programmed electric writes.

[Design and earlier evidence](DESIGN.md) · [Exact enumeration](measure.py) · [Receipt](receipt.json) · [Producer comparison and optimization](test_charge.py)

## What the observers need

Station A prepares a specified material inventory. B identifies a proposed output and records success or refusal. R accounts for all auxiliary stocks, including any apparatus that can supply one. On separate, identically prepared copies R measures a count at preparation or after B's success. B keeps the success fraction over **all** attempts. Each station orders these events on its own records. Sampling the initial count on the trial used for the transition could erase coherence.

For a charge inference, an observer would first have to establish a nonzero transition with no net electric supply, for example through a separately established charge symmetry of the complete comparison. A selected neutral preparation or a programmed electric pulse cannot establish that premise. The calculation asks which such comparisons could determine the assignment and whether the registered material operations supply them.

## How much information a transition gives

Write the additive charge relative to vacancy in units of a nonzero parent. Use the sign convention in which a double has charge −1. Let C count colour singles and U and V count the two weak labels. A double contains one of each weak label. Assume the three colour responses agree. Formation fixes the sum of the weak responses, leaving

$$
Q=cC-xU+(x-1)V.
$$

A neutral transition with sharp count change $(a,b,d)=(\Delta C,\Delta U,\Delta V)$ therefore gives

$$
a c + (d-b)x=d.
$$

Two independent equations determine the two real parameters. At the known assignment $c=1/3,x=0$, every neutral change has $a=3d$. If $a\ne0$, orient the change so $a>0$. The final word then needs at least three colour singles and one stock carrying V. A colour single cannot carry V. Thus **four material slots are necessary** to supply a colour-sensitive equation. The census of all pairs of inventories on one through four slots gives ranks 1, 1, 1 and 2 for the compatible equations.

Four slots suffice for the **algebraic test**. Consider one change from vacancy to U and another from four vacancies to three distinct colours and V. Their net charges would be

| Candidate $(c,x)$ | One U | Three colours and V |
|---|---:|---:|
| $(1/3,0)$ | 0 | 0 |
| $(37/147,0)$ | 0 | −12/49 |
| $(181/723,0)$ | 0 | −60/241 |
| $(1/3,1/2)$ | −1/2 | 1/2 |
| $(1/6,1/2)$ | −1/2 | 0 |

Neither equation alone distinguishes all alternatives. Exchanging the two weak names exchanges the role of the two products. The two [lifted generators](../../row_12/response_selection/lift/README.md) agree on the signed material pulse menu. The second also agrees on separately selectable fifth turns. The table tests their inferred charge assignments using the stated common-current interpretation. These are planted changes chosen with the answer known. There is no claim of a corresponding transition in the law, a singlet amplitude, or an independent derivation of that interpretation.

## What the native operations allow

The 49 inputs each to repair, full exchange and withholding give 153 nonzero terms including both strict coins. Every term preserves C, U and V separately. An exchange moves whole stocks. A strict repair replaces a double and a vacancy by U and V in either order. All other completed repairs preserve the labels. This gives rank zero on a closed comparison. Adjoint operations, sums of paths and conditioning on records preserve the same selection rule when every retained operation respects it. The source-free face step changes no stock.

Grant even arbitrary rotations within each of the two material blocks. They preserve C and $W=U+V$. A net flip of U to V is itself electrically neutral only for $x=1/2$. A driven transition needs the compensating apparatus counted. For a change neutral at the registered assignment, $\Delta C=\Delta W=0$ implies $a=b=d=0$. No such closed comparison selects either parameter.

## A lower bound for a returned reference

Could observers borrow the missing material from a finite coherent reference and pass the return test anyway? Take a sharp nonzero change in a conserved count. Orient the auxiliary counter from the appropriate end so it decreases on success. If the change has magnitude $h$, bin the count by integer division by $h$. Let the possible bins range from 0 through $K$. With $K=0$ the proposed change is impossible.

Let $s>0$ be the success probability. Write $P_i$ for the input probability of at least $i$ bins and $Q_i$ for that tail on the successfully returned copies. Every successful branch shifts the bin down by exactly one, so

$$
s Q_i\le P_{i+1}.
$$

This inequality also holds without an initial count measurement. Projecting any successful branch onto final bins at least $i$ kills every initial bin below $i+1$. On the remaining input the sum of successful probabilities is at most its squared norm by completeness. Mixtures and retained auxiliary registers obey the same inequality. This argument requires a definite change on every successful branch, including any conditioning and reset.

Let $\tau$ be the total variation distance between the two count distributions, equivalently the largest change in probability of an event. From $P_i\le Q_i+\tau$ and $P_{K+1}=0$,

$$
s\le P_1\le \tau\sum_{j=0}^{K-1}s^{-j},
\qquad
\tau\ge\frac{s^K}{1+s+\cdots+s^{K-1}}.
$$

The same bound applies to the largest absolute tail difference, since only tails were used. For $s=1$ it is $1/K$. It is sharp for histograms obeying this shift rule. Put $Z=1+s+\cdots+s^{K-1}$, $p_0=1-s$ and $p_i=s^i/Z$ for $1\le i\le K$. Succeed on every nonzero input bin and shift down once. At $K=2,s=1/2$ the input is $(1/2,1/3,1/6)$ and the return is $(2/3,1/3,0)$. An idle comparison gives zero variation. Rare success can make the guaranteed difference arbitrarily small. Finite samples require simultaneous tail errors below the bound evaluated at a lower confidence limit for $s$.

For $M$ auxiliary stock slots, a colour-sensitive neutral comparison takes at least three colours, so $K\le\lfloor M/3\rfloor$. Without driven weak turns, $C+V$ is also conserved and each slot contributes at most one. Its change is at least four, improving this to $\lfloor M/4\rfloor$. For a change of U alone, use W with capacity $2M$, or U with capacity $M$ on the undriven operations. The bound concerns one signed change per test. Pooling opposite changes, omitting auxiliary owners, or using an unbounded reservoir defeats these premises.

## Scope and replay

For OW-01 and OW-12 this rules out selection by the specified closed material transitions, including an exactly restored finite stock reference. A changed reference could still contribute if observers independently determine its electric response. A collective excitation without sharp material changes needs its own argument. OW-09 still needs a lightness comparison. OW-08 still needs a physical conjugate pair, joint loss and outgoing radiation. The result changes no grade.

From the RER root run

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/experiments/charge_identifiability
python3 -B "$p/measure.py"
python3 -B -m unittest model.candidate_laws.reciprocal_seam.openwave.experiments.charge_identifiability.test_charge
~~~

The first command uses only the Python standard library. It checks the saved receipt and source digests. The second imports the repository's strict and electric routines to compare the material supports. It also checks alternative assignments directly and minimizes the distance over independent histograms for 21 cases using SciPy. The numerical optimizations check the exact proof above. No simulation archive or time series enters this calculation.
