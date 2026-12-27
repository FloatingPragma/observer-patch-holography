# Can the pair calibration hold on all three contacts?

**A single retained direction per home cannot supply the proposed joint reference.** Opposite ends of a uniformly chosen contact would agree, after accounting for its sign, with a mean product greater than .33857 on 20 homes and .35406 on 80. The largest mean product from the proposed private inputs is one third. Even allowing the homes to share arbitrary random data before the questions cannot close this gap.

[Bound](trivalent.py) · [Independent checks](test_trivalent.py) · [Pair calibration](RING.md) · [Four-home comparison](FOUR.md)

This is a calculation on extensions of experimental Janus Balance. Janus is the reference candidate and the final law is unknown. The result restricts one approach to OPH-04, OPH-05 and OPH-09. It assigns no new readings to a sphere.

## 1 · What is being tested

Fix any public history up to a fresh comparison. On a simple connected graph of $N=2n$ trivalent homes with no four-cycle, choose three orthogonal response axes at each home, one per contact. They can differ between homes. They are axes in the local response table, with no spatial interpretation. Write $\sigma_{i,e}$ for the Pauli matrix on the chosen axis at end $i$ of contact $e$. Fix a sign $s_e$ from the history and put

$$
P_e=s_e\,\sigma_{i,e}\sigma_{j,e},\qquad K=\sum_e P_e .
$$

Test a particular proposal on the full product of two-dimensional factors. The log of the joint reference has only these contact terms, all of the same magnitude,

$$
\rho_h=\exp(hK)/\mathrm{Tr}\exp(hK),\qquad
h=\operatorname{atanh}(1/\sqrt5).
$$

This is the coefficient of the signed product in the log of the [matched pair](CONTACT.md) with one acceptance sign. We are testing whether that **coefficient** can transfer. We do not set the mean product on each contact to its old value. The terms now fail to commute at every home. The [four-home path](FOUR_PROOF.md) had unequal strengths and unused contacts. Its result stands.

## 2a · A comparison from local sign reports

After preparation pick a contact uniformly, independently of the inputs. Compare sharp replies at both ends, scoring their product times $s_e$. For an axis between ports, use the [six native axes](DERIVATION.md) at each end. If $U$ has those unit rows and $a$ is the desired axis, the weights $Ua/2$ reconstruct it since $U^\top U=2I$. Apply the two sets of weights to the table of measured product means. This uses fresh preparations for incompatible choices. It requires the same conditional input distribution across choices.

A bounded version picks each native axis with probability proportional to the absolute weight. Multiply the two replies' contrasts by their weight signs, $s_e$ and the two sums of absolute weights. Each sum is at most $\sqrt3$ by Cauchy–Schwarz. Thus a single score is in $[-3,3]$. With $M$ independent repeats a two-sided 95 percent Hoeffding radius for the mean is $3\sqrt{2\log(40)/M}$. The bound below concerns the ideal mean. No finite sample was used to decide it.

Suppose that given the entire shared preparation each home has one response vector $v_i$ of length at most one. A fresh sharp comparison has mean the projection of $v_i$ on its axis. Require independent local replies given the preparation and settings. The input may be any mixture of local spin states with arbitrary shared randomness, including any joint distribution of native signed ports. Write $x_{i,e}$ for the projection on the contact axis. For every preparation,

$$
\sum_{e=ij}s_e x_{i,e}x_{j,e}
\ \le\ \tfrac12\sum_{e=ij}(x_{i,e}^2+x_{j,e}^2)
\ =\ \tfrac12\sum_i |v_i|^2\ \le\ n.
$$

There are $3n$ contacts, giving a mean at most $1/3$. In the unit ball this is sharp. Give each component magnitude $1/\sqrt3$ with signs chosen to agree across the contact after scoring. The bound also holds after averaging over histories when the axes and signs are fixed before the probes. It is not a Bell inequality for arbitrary response functions.

## 2b · What the same comparisons would give under the proposal

We need a lower bound for $\mathrm{Tr}(\rho_h K)/(3n)$ that works for every sign choice. The use of auxiliary anticommuting matrices follows [Kitaev's spin calculation](https://arxiv.org/abs/cond-mat/0506438). The [projection issue](https://arxiv.org/abs/1105.4573) matters at finite size. Here is the full trace argument for these graphs. It assumes neither a honeycomb lattice nor a ground state.

### Which traces count

Fix an order on the contacts. Adjacent terms anticommute, disjoint terms commute and each squares to identity. Thus any word reduces up to sign to an ordered subset. Its normalized spin trace vanishes for every nonempty proper subset. There must be a home of degree one or two in that subset by connectedness. Its local matrix has zero trace. The product of all contacts is $\chi I$ for a sign $\chi$, since each home contributes $\pm i I$ and $N$ is even.

Take $N$ auxiliary Hermitian matrices $\gamma_i$ squaring to identity and anticommuting in pairs. For example take $X,Y$ on each of $n$ factors with $Z$ on all preceding factors. For each independent choice of signs $\epsilon_e$ replace the contact by

$$
R_e=i\epsilon_e\gamma_i\gamma_j,\qquad i<j.
$$

These have the same commutation rules. The ordered product $R_*$ of all contacts is, up to sign, $i^n\gamma_1\cdots\gamma_N$. It commutes with the contacts and has equal positive and negative multiplicities. Write $\tau$ for normalized auxiliary trace. Use the trace on the sector $R_*=\chi I$, namely $\tau((I+\chi R_*)\,\cdot\,)$. Average it uniformly over sign choices. On each nonempty proper subset the first term averages to zero by the subset signs and the second by the complement signs. The empty and full products give $1$ and $\chi$. This proves equality with the spin trace for every word, hence for the exponential and its derivative.

### Cost of the sector restriction

Let $S$ be the skew matrix with entries $\epsilon_e$ above the diagonal on contacts, zero elsewhere above it. Orthogonal reduction to two by two blocks of strengths $\lambda_k\ge0$ writes the auxiliary sum as $\sum_k\lambda_k z_k$. Here the $z_k$ are commuting products of two new generators times $i$. They are independent fair signs in full trace since all nonempty products are traceless. The restriction fixes $\prod z_k=p$ for some sign $p$. Thus the normalized exponential trace on this sector is

$$
Z_p=\prod_k\cosh(h\lambda_k)(1+p Q),\qquad
Q=\prod_k\tanh(h\lambda_k).
$$

The spin score is a positive weighted average of $(\log Z_p)'/(3n)$ over signings, with weights proportional to $Z_p$. For $h>0$,

$$
(\log Z_p)'\ge\sum_k\lambda_k\tanh(h\lambda_k)-\frac{Q'}{1-Q},
\qquad 0\le Q'\le nQ/h .
$$

For positive rates the last inequality follows by summing $2\lambda_k/\sinh(2h\lambda_k)\le 1/h$. A zero rate gives $Q=Q'=0$. Concavity of $\log\tanh(h\sqrt x)$ for $x>0$ gives $Q\le q=\tanh(h\sqrt3)^n$ by the second moment below.

### Two moments suffice

The diagonal of $-S^2$ is three. Each row has six off-diagonal entries of magnitude one because the two-step paths without immediate return have distinct ends. Thus $\mathrm{Tr}(-S^2)=3N$ and $\mathrm{Tr}(S^4)=15N$. Each squared rate occurs twice, giving $\sum\lambda_k^2=3n$ and $\sum\lambda_k^4=15n$.

The function $f(x)=\tanh(h\sqrt x)/\sqrt x$, extended by $f(0)=h$, is convex. Integrate $\operatorname{sech}^2(t\sqrt x)$ from $0$ to $h$. For $x,t>0$ its integrand's second derivative in $x$ has the sign of
$\tanh y-y\operatorname{sech}^2 y+2y\tanh^2 y$ with $y=t\sqrt x$. The first two terms together start at zero and increase. Jensen's inequality for $f$ with weights $\lambda_k^2/(3n)$ therefore gives the lower bound

$$
\frac{\mathrm{Tr}(\rho_h K)}{3n}
\ \ge\ \frac{\tanh(h\sqrt5)}{\sqrt5}-\frac{q}{3h(1-q)} .
$$

| Homes | Contacts | Lower bound, rounded down | A smaller coefficient already excluded |
| ---: | ---: | ---: | ---: |
| 20 | 30 | .33857342 | .47 |
| 80 | 120 | .35406751 | .44 |

The last column follows by evaluating the same bound there. The exact mean increases with $h$ since its derivative is the variance of $K$ divided by $3n$. At the pair calibration the exclusion holds for every graph satisfying the hypotheses with at least 20 homes, since $q$ decreases with $n$.

### Independent checks and limits

The [checks](test_trivalent.py) enclose the lower bounds by interval arithmetic and independently sum all $2^{11}$ signings left after fixing a spanning tree on 20 homes. For the latter calculation order local axes as $X,Y,Z$ by contact order, and let $b$ be the product of spin contact signs. Thus $\chi=(-1)^n b$. If $d$ counts inversions in the concatenated endpoint list, sorting the auxiliary product gives $R_*=(-1)^{n+d}(\prod\epsilon_e)i^n\gamma_1\cdots\gamma_N$. Changing to positive blocks contributes the sign of the Pfaffian of $S$. Hence $p=b(-1)^d(\prod\epsilon_e)\operatorname{sgn}\mathrm{Pf}(S)$ when nonsingular. Switching all signs incident at a vertex reverses both sign factors involving $S$, leaving the answer fixed. At a zero rate the parity correction vanishes. The check computes the Pfaffian by signed pairings and compares the resulting trace and derivative against direct spin matrices on three small graphs, including graphs where the two orientations differ.

On 20 homes the numerical mean is .358878 for either orientation at the quoted precision. At $h=.25$ it is .227222. Passing this one inequality at weaker strength does not establish a preparation.

This rules out keeping all of the proposed log, the one-vector reset and independent local probes. It leaves unequal couplings, a different factorization, changing references and joint instruments open. A different score requires an explicit preparation and compatible comparisons. This calculation supplies no clock rate, propagation, gravity or particle mass.

~~~sh
python -B -m model.candidate_laws.janus_balance.trivalent
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_trivalent.py
~~~
