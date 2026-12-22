# Can a beat distinguish five separations at fixed total work?

The beat inference is conditional on the [Joint instrument](../README.md) and its supplied Born probabilities and updates.

**Yes, in the Duet Joint experiment at level 0.** The lowest beat rises with separation for both probe payments. The two shifts differ. A calculation using only the weighted contact graph accounts for every recorded sign fraction. These results concern a probe in a medium. The experiment leaves both deposits in place and measures no mutual acceleration. The final law remains open.

[Plan](PLAN.md) · [Rule](../README.md) · [Execution](run.py) · [Records](beats.gz) · [Reader](reader.py) · [Bound](certificate.py) · [Independent prediction](network.py)

## 1 · Substrate

Ten strict repairs settle a complete matching. Place sixteen extra halves at each of 0 and 1. Leave the first deposit alone. Keep the second in place or move it by accepted reserve offers from 1 to 2, 9, 12 or 13. Keep every wait. This gives five separations in the known contact graph. There are always eighteen homes with rate $\exp((\sqrt5-4)/32)$ and two with this rate times $\exp(-1/4)$. Test payments $w=16,32$ from home 5. All prices apply after debit and before credit.

Let $P$ be the diagonal of the twenty rates $p_i$, $L$ the [weighted graph Laplacian](../README.md), $t=(w/64)^2$ and $Z=\sum_i1/p_i$. Use the same rule to prepare every release. Split one amplitude from 5 by successive contacts with weights proportional to $1/p_i$. Turn the resulting amplitude $f_i=1/\sqrt{Zp_i}$ into the paid direction at each home. This uses the local rate calibration as input. The profile $f$ is the zero mode of the unpaid comparison since $\sqrt P f$ is constant. The paid modes are unknown to the apparatus.

## 2a · Observer measurements and effective fields

### What the detector sees

Each recipient reports whether the packet projected onto its local direction. Let $A=\sqrt P L\sqrt P+tP^2$. If $A$ has orthonormal eigenvectors $u_j$ with eigenvalues $4\sin^2(\omega_j/2)$, the recurrence with initial projections $f,(I-A/2)f$ gives the total negative probability at stop $n$,

$$
Q_n=\sum_j |\langle f,u_j\rangle|^2\sin^2(n\omega_j).
$$

All homes publish their positive and negative counts. The reader needs their sum by sign. It uses no source address or calculated frequency. It does use one bound per payment, valid at every tested placement.

### Bounding the other modes

Write $R=f^*Af=t\sum_i p_i/Z$. The lowest eigenvalue is at most $R<2$, so its angle lies in $[0,\pi/2]$. At every placement the [interval calculation](certificate.py) proves $A+ff^*-cI$ positive definite by checking the pivots of symmetric elimination. Use $c=0.244$ for 16 and $0.373$ for 32. Any two-dimensional subspace has a vector perpendicular to $f$, so at most one eigenvalue can lie below $c$. As $R<c$ exactly one does. Expanding the residual in the eigenbasis yields

$$
\sum_{j>0}|\langle f,u_j\rangle|^2
\le \frac{\|(A-RI)f\|^2}{(c-R)^2}.
$$

The upper bounds are below 0.00146 and 0.03309. Use the looser, fixed ceilings $e=0.002,0.034$. For any exact binomial limits $[l,h]$ on $Q_n$ we then have

$$
\max(0,(l-e)/(1-e))\le\sin^2(n\omega_0)
\le\min(1,h/(1-e)).
$$

Take tail $0.01/2000$ on either side for each of the 440 proportions. Intersect all branches at all stops. A single interval remained per case. Conditional on the preparation and law bounds, the intervals below have simultaneous coverage of at least 99%. Their endpoints are rounded outwards.

| Contacts | Second home | Angle at 16 halves | Angle at 32 halves |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 0.2308521–0.2308536 | 0.4620944–0.4620969 |
| 2 | 2 | 0.2309400–0.2309416 | 0.4630414–0.4630441 |
| 3 | 9 | 0.2309892–0.2309905 | 0.4635239–0.4635272 |
| 4 | 12 | 0.2310088–0.2310095 | 0.4637050–0.4637077 |
| 5 | 13 | 0.2310179–0.2310191 | 0.4637926–0.4637946 |

The far to near ratio for the angle lies in 1.00071–1.00073 at 16 and 1.00366–1.00368 at 32. For the difference $2\sin(\omega_0/2)$ it lies in 1.00070–1.00072 and 1.00360–1.00362. A single multiplication cannot describe either pair. The two probes occupy different modes, so this test alone cannot exclude a local geometric clock.

## 2b · Shared readings

### What accounts for the shift?

The same unordered list of local rates fixes the first moment $R$. It also fixes the first negative probability exactly, since $Q_1=R-\|Af\|^2/4$ and $Af=tP^2f$. The distinction appears through propagation.

To isolate it let $C=\sum_i p_i/Z$, $B=I-ff^*$ and $b=BP^2 f$. Split the eigenvalue equation into the line along $f$ and its orthogonal complement. For the lowest eigenvalue $\lambda$ the second block is invertible by the certified bound. Eliminating the complement gives

$$
\lambda=tC-t^2 b^*\big[B(A-\lambda I)B+ff^*\big]^{-1}b .
$$

The first term cannot distinguish the five placements. The second is nonnegative before subtraction and depends on the network. The scalar equation has one root in $[0,tC]$ because its right hand side decreases there and the lowest eigenvalue already lies there. [Bisection](network.py) using this equation predicts all ten observed intervals. A separate diagonalization predicts the 440 sign proportions within their binomial limits. The detector generator uses neither solver.

For intuition take the formal small-payment limit of the coefficient of $t^2$. Put $z_i=p_i-C/p_i$. Then $\sum z_i=0$. Solving $Lr=z$ on the ordinary contact graph gives the limiting coefficient $z^*r/Z$. Indeed $b_i=z_i\sqrt{p_i/Z}$ and adding a constant to $r$ does not change $z^*r$. This continuous limit explains the common leading term. Actual payments are integers. The finite comparison uses the full inverse above.

The shift is a property of the prepared field on a known graph. An interpretation as gravity still needs independent ranging, motion of the sources or another geometric prediction that separates it from this contact response. No exchange index has been identified with proper time.

### Can the beat weigh the packet without the addresses?

This further use of the same counts withholds both the payment and the two deposit addresses. It keeps the rate histogram, the graph and the apparatus. Use the same ceiling 0.034 on every record. It suffices for **all 190 unordered pairs of homes** and every $0\le w\le32$.

Here is the bound. Put $T=1/4$, $M=\max_i p_i^2$ and $V=\|(P^2-CI)f\|^2$. The [certificate](certificate.py) checks the raised matrix at $T$ for every pair with cutoff 0.373. For any smaller $t$, subtracting $(T-t)P^2$ lowers each eigenvalue by at most $(T-t)M$. Thus a lower bound on the separation of the second eigenvalue from the mean is

$$
d(t)=0.373-TM+t(M-C).
$$

The intercept is positive, so $t/d(t)$ increases. The higher weight is at most $t^2 V/d(t)^2$, bounded at $T$. Also the variance $t^2 V$ is at least $(R-\lambda)d(t)$ for the lowest eigenvalue $\lambda$. To see this, average $(x-\lambda)(x-R-d(t))$ over the spectrum with the launch weights. Every term is nonnegative. Expanding proves the inequality.

Consequently $C-TV/d(T)\le\lambda/t\le C$ for $t>0$. Interval arithmetic encloses that range in $[0.830,0.852]$. At zero the lowest eigenvalue is zero. For measured angle bounds $[l,h]$ the payment therefore lies in

$$
[128\sin(l/2)/\sqrt{0.852},\ 128\sin(h/2)/\sqrt{0.830}].
$$

All ten intervals have width below 0.43 halves. Each contains just the actual integer payment. The reader uses only the sign counts and the common calibration. It does not choose between two offered amounts. This identifies the paid quantity in the model. The gap itself changes with placement.

## Replay

The first long run exceeded the short detector's norm tolerance. Across the ten final states the largest drift in squared norm was below $3\,10^{-12}$. The execution checks norm error below $10^{-11}$ and normalizes a copy only at detection. It leaves the continuing evolution untouched. The full spectral prediction provides a separate numerical check.

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). Each of the 44 stops per preparation has 32,768 independent detector draws, with an ordered digest of one-byte indices. All twenty homes received identical reports. Both Windows and Linux gave SHA-256 be9a0bd44234913c9f1463b7222ae4e7a0739cad0d5e3475ad64d8e5f5dea2c2 on the uncompressed records.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_joint.gap.run 4
python -B -m model.candidate_laws.duet.experiments.duet_joint.gap.reader
python -B -m model.candidate_laws.duet.experiments.duet_joint.gap.network
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_joint/gap
~~~
