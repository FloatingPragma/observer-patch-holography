# Can the original probability choices give the same log?

**Equal contact strengths fail an exact arithmetic test at every nonzero strength.** This applies to the [open path](MEMORY.md) from four homes onwards and to the [trivalent proposal](TRIVALENT.md) on both native charts. It assumes algebraic probabilities and a finite preparation as specified below. No independence of the private resets is required.

A change of strengths works on five homes. An [explicit preparation](rates.py) uses a uniform choice among 94 tickets, fair signs and the existing private pole comparison. Access to that private choice matters. The same construction cannot be supplied by a finite procedure limited to fresh sharp sign products and native resets.

This is a calculation for experimental Janus Balance. Janus is the reference candidate and the final law is unknown. The [checks](test_rates.py) concern the preparation and ideal response. They add no new sphere readings.

## 1 · What is finite

Fix a public history of positive probability before the probes. Take a finite probability tree with algebraic branch probabilities, or a finite Markov chain with algebraic transitions and almost sure absorption from its reachable states. The latter covers retrying a draw. Solve the transient linear equations to obtain the absorption probabilities. These operations and conditioning on the history preserve algebraicity. The same holds over any fixed subfield instead of all algebraic numbers.

Use fresh local probes whose joint products determine the full spin response. The six native axes suffice. Their entries are algebraic, so linear reconstruction gives an algebraic matrix and all its eigenvalues are algebraic. The hypothesis concerns the exact probabilities in the ideal protocol. A specified empirical tolerance, an approximate log, unbounded computation of real probabilities and a different response algebra require separate tests.

### An obstruction independent of the overall strength

Suppose the log is $cI+hK$, with $h\ne0$, for a sum $K$ of signed Pauli contact terms of unit magnitude as on the path or the trivalent chart. Any two nonzero spectral gaps of $K$ have algebraic ratio. This follows by choosing local coordinates for its orthogonal axes. Their exponentials after multiplying by $h$ are ratios of positive eigenvalues of the reference. By the [Gelfond–Schneider theorem](https://arxiv.org/abs/2603.24823) the ratio of the two gaps must be rational. Indeed the second exponential raised to that ratio gives the first.

On the unit path the positive rates $\lambda_j$ in the [skew reduction](MEMORY.md) are half-gaps by changing a single sign. On a trivalent chart **all signings** in the [sector calculation](TRIVALENT.md) must be included. Its equality of traces holds for all polynomials. Thus the spin spectrum contains every restricted spectrum, since the averaging weights are positive. With $n\ge3$ signs per sector one can realize both relative signs at positions $i,j$ and flip those two signs together. This gives gaps $2(\lambda_i+\lambda_j)$ and $2(\lambda_i-\lambda_j)$ up to sign, allowing a zero difference. Thus each rate on each signing is a rational multiple of one common nonzero gap.

In both cases the sum of squared rates is a positive integer fixed by the graph. Every squared rate is therefore rational. It is an algebraic integer as an eigenvalue of the integer matrix $-S^2$, hence an integer. All the positive integers so obtained have the same square-free part, since the ratios of rates are rational.

- **Open path.** The positive rates are distinct and below two. For instance the eigenvectors of the phase-adjusted adjacency are the sine waves with angles $j\pi/(N+1)$ and eigenvalues $2\cos(j\pi/(N+1))$. From four homes there are at least two distinct positive rates. No two different integers in $\{1,2,3\}$ have the same square-free part.
- **Simple connected trivalent graph without four-cycles, at least six homes.** All rates are at most three by the row sum bound. The rate-squared weighted mean of the squared rates is five by the second and fourth moments. Hence the only possible common square-free parts are 1, 2 and 5. For 2 the positive squares would be 2 or 8. This would make $-S^2$ nilpotent modulo two by its characteristic polynomial, impossible because the all-ones vector is fixed modulo two. For 1 every signing would need a rate three. An eigenvector of $iS$ of eigenvalue three must have equal magnitude at every vertex by equality in the row bound at a maximum and connectedness. The factors $iS_{ij}$ then have product one around every cycle. Choose a signing violating that condition on one cycle. For 5 all signings would satisfy $S^3+5S=0$. Choose a simple path of length three. In the entry between its ends the product of those three independent edge signs has coefficient of magnitude one. This follows because there is exactly one walk using precisely those three edges from the first end to the last. Averaging the entry times that product isolates the coefficient, a contradiction.

Thus simply weakening all contacts equally cannot remove this obstruction. The [five-home experiment](FIVE.md) did use a real branch probability outside this finite class. Its inner contrast $\tanh(\sqrt3 h)/\sqrt3$ with $h=\operatorname{atanh}(1/\sqrt5)$ would otherwise make $(\exp(2h))^{\sqrt3}$ algebraic. Its refining sampler was designed for this purpose. The finite run and the exact ideal probability are different kinds of evidence.

## 2a · A bound for unequal strengths

Now fix the pair unit $h=\log\phi$ with $\phi=(1+\sqrt5)/2$. On the open chain let each strength be $h$ times a positive algebraic number at most one. Require all native joint probabilities to be in $F=\mathbb Q(\sqrt5)$, the domain of the [original exact choices](exact.py). Write $\lambda$ for any positive rate in units of $h$.

Every odd spin moment vanishes. Simultaneous spin reversal, implemented by complex conjugation followed by a half turn about $Y$ at every home, fixes the two-body log and negates each local spin. Moments of Hermitian products on distinct homes are real. In the [native frame](four.py) each port coordinate belongs to $UF$, where $U^2=s=(1+1/\sqrt5)/2$ and $V/U=(\sqrt5-1)/2$. Reconstruction uses the transpose of the six-axis matrix divided by two at each home. Even moments therefore have Cartesian coordinates in $F$. The density matrix is over $F(i)$, and its characteristic polynomial has coefficients in $F$ by reality.

The positive ratio $\phi^{2\lambda}$ of two eigenvalues is algebraic. The rate is algebraic by diagonalizing the weighted adjacency. Gelfond–Schneider gives $2\lambda\in\mathbb Q$. Moreover every conjugate of the ratio over $F$ is positive real, since it is a ratio of roots of the same characteristic polynomial. Raising it to the denominator of $2\lambda$ gives a fixed positive number in $F$, so there is only one possible positive root. Thus $\phi^{2\lambda}$ belongs to $F$.

It is a unit in the algebraic integers of $F$, since both it and its inverse have integral powers that are units. Every positive unit here is a power of $\phi$. To see this, reduce it to $1\le u<\phi$ by a power of $\phi$. Its trace is $u\pm1/u$, an integer. For $1<u<\phi$ the plus value lies strictly between 2 and 3 and the minus value strictly between 0 and 1. Hence $2\lambda$ is an integer.

The weighted path has simple eigenvalues by the three-term recurrence and spectral radius below two by comparison with the unit path. The only possible positive rates are therefore $1/2,1,3/2$. There are $\lfloor N/2\rfloor$ of them since the path is bipartite with simple spectrum. **At most seven homes** can fit this exact proposal.

### What changes if the home can see only sharp signs?

Suppose the preparation uses only independent fair draws, deterministic operations and sharp product signs on native inputs. Their probabilities are 0, 1 or $(1\pm1/\sqrt5)/2$. Suppose the retained inputs for fresh probes are a mixture of native product resets. Replacing $\sqrt5$ by $-\sqrt5$ gives another valid preparation. Every possible transition stays possible, so absorption and conditioning remain valid. Conjugating the port coordinates, with $U$ replaced by a square root of the conjugate of $s$, still gives real unit vectors. The conjugate characteristic polynomial therefore still has only positive roots by positivity and the nonzero determinant.

But the conjugate of $\phi^{2\lambda}$ is $(-1/\phi)^{2\lambda}$. Hence $2\lambda$ must be even. Only rate one remains, giving at most three homes. This stronger bound assumes the stated access to randomness. Exposing the private event that the pole lies on the requested axis is different. Its probability $(\sqrt5-1)/4$ has a negative conjugate.

The gap argument also restricts an interpretation as a [two-frequency clock](QUADRATURE.md). With algebraic probabilities and algebraic gap ratios, the ratios must be rational. A single such generator cannot supply the irrational frequency ratio in that theorem. The [earlier instrument](ODDS.md) took two different log gaps from its own references and used real detector settings. Its ratio need not be algebraic.

## 2b · An explicit way through the weaker bound

On five homes ask for reflection symmetry. Let the outer strengths in pair units be $x$ and inner ones $y$. The two positive rates are $x$ and $\sqrt{x^2+2y^2}$ by the path recurrence. Choosing the two smallest allowed rates fixes $x=1/2$ and $y=\sqrt6/4$. The new effective log is

$$
h\left[(P+S)/2+\sqrt6(Q+R)/4\right].
$$

Use the [five-home parities](FIVE_PLAN.md) and multiply each product below by its own parity. The endpoints now use $X$. Set

$$
P=X_1X_2,\quad Q=Y_2(\sqrt5 X_3+Y_3)/\sqrt6,\quad
R=(-X_3+\sqrt5 Y_3)Y_4/\sqrt6,\quad S=X_4X_5 .
$$

The tilt makes the required centre coordinates available in the original field. Put $g=1/\sqrt5$, $r=\tanh(h/2)=\sqrt5-2$, $a=(r+g/2)/2$, $b=\sqrt6g/4$, $e=(r-g/2)/2$. The [two-index calculation](MEMORY.md) gives successive entries $a,b,b,a$ and third-neighbour entries $e$. In fact interpolate $\tanh(hT)$ on the two positive rates of the weighted adjacency $T$ by an odd cubic. The resulting reference is

$$
32\rho=I+a(P+S)+b(Q+R)+(rg/2)PS+rb(PR+QS)-e(PQR+QRS).
$$

### A finite selection rule

Use the same masked flag delivery as in the [five-home preparation](FIVE.md). Replace its centre draw by [seven outcomes](rates.py). Draw a fair integer from 0 to 93. Within each consecutive group, accept the first count outright. For the second count accept only if a fresh private Janus pole lies on the requested axis. On failure start again. The two counts per group are

| Group | Plain | Test | Flags | Centre component |
| ---: | ---: | ---: | --- | --- |
| 0 | 14 | 18 | 00 | larger of the two |
| 1 | 5 | 8 | 00 | smaller of the two |
| 2 | 10 | 10 | mixed | larger transverse |
| 3 | 4 | 6 | mixed | smaller transverse |
| 4 | 1 | 4 | mixed | third |
| 5 | 4 | 0 | mixed | neutral |
| 6 | 4 | 6 | 11 | neutral |

Mixed means 01 or 10 by an independent fair sign. For any chosen Cartesian axis, use a fair pair of ports of mean $U$ along the signed axis. For neutral choose equally between opposite ports. Each end uses its signed first axis. At a flank with local opening signs $i,j$ in order from outer to inner, flag 0 gives the signed second axis with sign $j$. Flag 1 gives the native port $(Ui,0,Vij)$.

Here is the calculation of the centre means. Write $p$ for the chance of 00 and $q$ for each mixed chance. From the ticket counts with $\alpha=(\sqrt5-1)/4$, each group has weight $(A+B\alpha)/(42+52\alpha)$ for its displayed counts. This gives

$$
p=(s-r)/(2s^2),\quad q=1-a/s-p,\quad
t=g/2,\quad v=gr/(4s^2q),\quad z=e/(s^2(V/U)q).
$$

For 00, 01, 10 and 11 take $(c,d,f)$ respectively equal to $(t,t,0),(v,0,-z),(0,v,z),0$. With the centre's private signs $i,j$, the conditional mean divided by $U$ is

$$
(\sqrt5 i c-j d,\quad i c+\sqrt5 j d,\quad ij f).
$$

Indeed the two conditional axis probabilities on 00 are $s,1-s$, with the larger component switching sides when $ij$ changes. On a mixed flag they are $\sqrt5 v,v,z$ and the remaining neutral weight. The signs in the [implementation](rates.py) give the displayed vector. All external comparisons can still use the unmodified native sharp law.

### Check the full reference

The opening sign average works as in the earlier [forward check](FIVE.md#forward-check-from-the-native-inputs). It leaves the signed outer mean $s(1-p-q)=a$, inner mean $s\sqrt6(pt+qv)=b$, separated pair coefficients $s^2(1-p-2q)=rg/2$ and $s^2\sqrt6 qv=rb$. The consecutive triples give $-s^2(V/U)qz=-e$. The same disjoint coordinate supports kill every other word. This proves the claimed reference. The [matrix check](test_rates.py) sums over every sign and verifies all 16 parity choices. The two inner cuts again need and have four shared labels.

As a further prediction, the successive transported question components starting at $Z_1$ have coefficients
$\sqrt{\binom4j}\cos^{4-j}(\theta/4)\sin^j(\theta/4)$ for $0\le j\le4$ in the basis obtained by successive left multiplications by $-iP,-iQ,-iR,-iS$. Differentiation gives the adjacent recurrence with the four displayed strengths and $\theta=2h$ times the modular parameter. Five [pair steps](RING.md) give $\theta=2\pi$. The matched pair has returned, while the path question has only its last component. This discriminates two clocks that look identical on a pair. It is an operator prediction, pending a test of what the observers receive.

The selection table is a design input. Its size is minimal only for these seven probabilities with one uniform integer, one optional alignment test per ticket and retry on rejection. For total size $M$ and $B$ tested tickets the normalizer is $M-B+B\alpha$. Multiplying every group probability by this normalizer fixes the two counts uniquely over the rational basis $1,\alpha$. The [integer check](test_rates.py) excludes every smaller positive size. No general minimality is claimed.

The construction uses no fitted clock data. Neither the tilt, the graph, the selection table nor the trigger has been forced by OPH. This leaves an autonomous clock, a field over the full chart and any identification of a particle open.
