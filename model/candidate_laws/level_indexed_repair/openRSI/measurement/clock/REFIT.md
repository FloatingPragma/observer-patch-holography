# How much can a new calibration hide?

**2a and 2b · two questions · direct Z with V's first receipt, and N separately.** Allow **every** preparation and detector to change in the fit. Keep only positive matrices, affine probabilities and one constraint. The two equal mixtures of opposite poles which give identical public answers must have the same density. The least possible worst error in a whole answer distribution, in total variation, is

$$
 \epsilon_*=\frac{4-\sqrt{14}}{16}=0.0161464133266\ldots
$$

in any finite dimension allowing the four-dimensional construction below. With unrestricted finite classical memory and the same equality of mixtures it is **$1/16$**. These are sharp tolerances for the [specified disclosure](DISCLOSURE.md), not estimates of physical noise.

## The four preparations

Use the same J, U and V on the complete Level 4 and both bounded Level 202 placements. J reads its first three incoming masks as signs $a,b,u$ on direct Z. Pool these with $v$ from V's first receipt. Report $z=abu$ and $m=abv$ along with $a,b$. The value $m$ predicts a matched answer. No M detector was required on that release. On separately prepared copies use the ordinary N product, setting 7. The private report and frequencies of the writer instructions are supplied.

Pick an axis Z or M and a sign $s=\pm1$. For turned order use the original L enrollment for the output M axis. On **each** such pole, on each placement and in each order, [the replay](refit.py) counts

| Preparation | 8 of 32 joint answers | 24 of 32 joint answers | N answers |
|---|---|---|---|
| Z with sign $s$ | $(s,s)$ | $(s,-s)$ | 24 of 32 give $-s$ |
| M with sign $s$ | $(s,s)$ | $(-s,s)$ | 24 of 32 give $-s$ |

The pair $a,b$ is uniform inside either nonempty cell. The two balanced pools give the same law on both questions. Either fit below can append a fair pair and reconstruct $u,v$ from it. Conversely discarding $a,b$ cannot increase an error.

## A bound allowing arbitrary effects

Average uniformly over the four inputs. Let $p$ be the chance that $z=m$. On the event $z\ne m$, let $b$ now denote the **unconditional** probability that the requested sign is correct ($z=s$ on Z, $m=s$ on M) and $e$ the unconditional probability of a wrong sign. Thus $p+b+e=1$. Write $\nu=-\mathbb E[s N]$. These are predictions of a candidate model.

Write its four densities as $\sqrt\Omega(I+sA)\sqrt\Omega$ or $\sqrt\Omega(I+sB)\sqrt\Omega$. This follows by dividing the half differences by the common mean density $\Omega$ on its support. Positivity gives Hermitian contractions $A,B$. Put $C=(A+B)/2$, $D=(A-B)/2$, so $C^2+D^2\le I$. For each joint outcome $o$ write $\tau_o=\sqrt\Omega E_o\sqrt\Omega$ for its positive weighted effect. Their sum is $\Omega$. Sum those with $z\ne m$ into $\tau$.

The N question is a signed contraction. Splitting $C$ into its positive and negative parts therefore gives
$$
 \nu\le\operatorname{tr}\Omega |C|\le p+\operatorname{tr}\tau |C|.
$$
On split answers $m=-z$, so
$$
 b-e=\sum_{z\ne m} z\,\operatorname{tr}\tau_o D
 \le\operatorname{tr}\tau |D|.
$$
The same bound holds with the sign reversed. Cauchy–Schwarz and $C^2+D^2\le I$ give
$$
 (\operatorname{tr}\tau |C|)^2+(\operatorname{tr}\tau |D|)^2
 \le(\operatorname{tr}\tau)^2=(b+e)^2.
$$
It follows that
$$
 \nu\le p+2\sqrt{be}=1-(\sqrt b-\sqrt e)^2.
$$

If each question on each pole has error at most $\epsilon$, then $b\ge3/4-\epsilon$, $e\le\epsilon$, $\nu\ge1/2-2\epsilon$. Near zero these inequalities require
$$
 1/2-2\epsilon\le1/4+2\sqrt{\epsilon(3/4-\epsilon)} .
$$
The first crossing solves $128\epsilon^2-64\epsilon+1=0$ and is the stated $\epsilon_*$. In a classical model $|C|+|D|\le1$ pointwise, giving $\nu\le1-|b-e|\le1/4+2\epsilon$ and hence $\epsilon\ge1/16$.

## Constructions attaining both bounds

Use two flagged qubit sectors with weights $1/4,3/4$, both maximally mixed in $\Omega$. Write $X,Z'$ for anticommuting Pauli matrices. In the first take $A=B=X$ and read $X$ to return $(z,z)$. In the second take
$$
 A=qX+tZ',\quad B=qX-tZ',\qquad
 q=\frac{1/4-2\epsilon_*}{3/4},\quad t=1-\frac{2\epsilon_*}{3/4}.
$$
The polynomial says $q^2+t^2=1$. Read $Z'$ to return $(z,-z)$. On either sector the N question reads $-X$. Each pole loses exactly $\epsilon_*$ of its correct split answers to the opposite split. Its N correlation magnitude becomes $1/2-2\epsilon_*$. Both total variation errors are $\epsilon_*$.

For the classical fit let $d=1/16$. Draw a fair sign $x$ under the common mean. With weight $1/4$ set $A=B=x$, report $(x,x)$ and $N=-x$. With weight $3/4-2d$ set $A=x,B=-x$, report $(x,-x)$ and a fair N sign. In the remaining weight $2d$ set $A=B=x$, report a fair split and $N=-x$. On an input pole condition on the requested variable $A$ or $B$ equalling $s$. Every error is $d$.

The two earlier mixture means remain identical in both fits. A classical model retaining the writer labels can abandon this equality and reproduce the data exactly. Distinguishing the pools by another available comparison changes the premise. An observer with only U's sign has the [ordinary exact trine fit](DISCLOSURE.md#the-surviving-equality-tests-the-calibration). The change here is which information accompanies the same J record. Whether a native report to J implements that disclosure remains open.

Run `python3 -IBS refit.py` in this directory. It checks the archived table on all six panels, brackets the root by rational signs and verifies both constructions.
