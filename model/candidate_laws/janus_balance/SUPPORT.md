# Can the same two eigenvalues work across a whole chart?

**No, for a fixed generator with genuine two-home terms on every contact.** The 20-home chart requires at least 8 distinct eigenvalues and the 80-home chart at least 35. These are lower bounds on a proposed generator. They are neither observed spectral lines nor counts of particle species.

[Chart calculation](support.py) · [Independent checks](test_support.py) · [Three-home construction](PATH.md)

This is a calculation for extensions of experimental Janus Balance. Janus is the reference candidate and the final law is unknown. The result restricts one approach to OPH-04 and OPH-09. It assigns no readings to a larger sphere.

## 1 · What the bound assumes

Give each home a finite matrix factor and take their full tensor product. Let $H$ be a single self-adjoint generator. For a faithful reference $\rho$ the case of interest is $\log\rho$, up to a constant and a nonzero scale. Assume

$$
H=c I+\sum_i H_i+\sum_{ij} H_{ij}.
$$

Subtract the scalar and one-home parts of each contact so that both partial traces of $H_{ij}$ vanish. Each $H_i$ is traceless. Call a contact active if this remaining $H_{ij}$ is nonzero. The decomposition is unique by orthogonality using the normalized trace. Extra local memory may be part of a home. A factor shared between homes, a restriction to a code subspace, a generator changing with the records and terms supported on three or more homes require separate arguments.

## 2a · A test before building the detector

Choose $2k$ homes whose active graph, keeping all contacts between them, admits exactly one way of pairing every chosen home with a chosen neighbour. Let $M$ be that pairing. There can be additional contacts between the chosen homes.

**Claim.** $H$ has at least $k+1$ distinct eigenvalues.

Project any monic polynomial $p(H)$ of degree $k$ onto the tensor component traceless at each of these $2k$ homes and scalar everywhere else. A product of fewer than $k$ terms cannot touch every chosen home. A product of $k$ terms that does so must use disjoint contacts and no other site. Thus its factors are precisely the members of $M$. They commute with one another because their supports are disjoint, even if other terms of $H$ do not commute. Their partial traces vanish. Hence this component is exactly

$$
k!\prod_{ij\in M} H_{ij}.
$$

It is nonzero since it is a tensor product of nonzero matrices. If $H$ had at most $k$ distinct eigenvalues, a monic polynomial of degree $k$ vanishing on them would give zero by diagonalization. This proves the claim.

The uniqueness condition matters. On a square of commuting signs $a,b,c,d$, the expression $ab+bc+cd-da$ takes only $+2,-2$. In its square two possible pairings cancel. The [checks](test_support.py) include that example and a six-home path with noncommuting neighbours and a nonzero three-contact component in a shifted cubic.

### Finite resolution

Write $\|X\|_2^2=\mathrm{Tr}(X^*X)/\mathrm{Tr}(I)$. Let $\mathcal M$ contain such pairings on different sets of $2k$ homes. Suppose all eigenvalues lie within $\epsilon$ of $k$ proposed real centres and an interval of width $W>0$ contains both the spectrum and the centres. For the monic polynomial with these roots, one factor on each eigenvalue is at most $\epsilon$ in magnitude and the others are at most $W$. Orthogonality of the different components gives

$$
\epsilon W^{k-1}\ \ge\ \|p(H)\|_2\ \ge\
k!\left(\sum_{M\in\mathcal M}\prod_{ij\in M}\|H_{ij}\|_2^2\right)^{1/2}.
$$

A test at finite precision needs lower bounds on the contact strengths and an upper bound on this width. Merely requiring nonzero strengths does not ensure a resolvable separation.

## 2b · What a more distant reading would require

For a fixed reference and fresh probes, different connected components of the active graph cannot affect each other's questions. If two homes at active graph distance $D$ are connected, any shortest path has no chord between nonconsecutive homes. Take the longest even prefix of its vertices. Its matching is forced, beginning at its first endpoint. Thus a generator with $r$ distinct eigenvalues requires $D\le 2(r-1)$. The distance here counts contacts in the proposed factorization. It is not a physical range.

The [measured two-contact response](PATH.md) attains this distance limit for two eigenvalues. On a three-contact path, even two disjoint end terms force at least three. Noncommuting neighbours alone cannot extend the earlier two-eigenvalue construction. A response reported from a longer chain could instead use a changing reference, a different factorization or a sequence of relays. Its interpretation needs a new check.

The [four-home construction](FOUR.md) uses four distinct eigenvalues and checks the transported question across three contacts.

### Full native charts

The [agreement bound](TRIVALENT.md) tests a uniform proposal on all contacts without a limit on the number of eigenvalues.

Assume every native contact is active and no others are. The [construction](support.py) chooses a remaining vertex of minimum positive degree and a neighbour of maximum remaining degree, breaking ties by address. It saves the pair and removes that vertex and all its neighbours from further choices. Among the selected homes its first vertex must take its saved partner. Induction forces all pairs. The [second check](test_support.py) keeps only the selected homes and deletes each saved edge separately. In every case the maximum matching then misses two homes. No other perfect matching is possible.

| Homes | Contacts | Forced pairs | Minimum number implied | Four-home sets with two disjoint contacts |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 30 | 7 | 8 | 375 |
| 80 | 120 | 34 | 35 | 6,900 |

The last column counts distinct sets. There is no four-cycle, so each such set has just one pairing. With $m$ contacts and $N$ trivalent homes the count is $\binom{m}{2}-3N$. If each active contact has norm at least $h$, the two-centre bound gives $\epsilon W\ge 2\sqrt{375}\,h^2$ or $2\sqrt{6900}\,h^2$ respectively. Even allowing inactive contacts, a generator with two eigenvalues can have no two disjoint active edges on these charts. They have no triangles either, so any nonempty active family must be incident to a common home.

The greedy certificate need not be largest. Having enough eigenvalues is necessary under these assumptions and cannot establish propagation by itself. A modular spectrum on a physical field, proper time, gravity and mass remain open.

~~~sh
python -B -m model.candidate_laws.janus_balance.support
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_support.py
~~~
