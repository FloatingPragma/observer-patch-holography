# How many distinguishable states do the three records require?

The [joint experiment](README.md) has an eight-outcome reading on one copy. This makes a stronger comparison possible than the [individual marginals](../../../../../../polarization/flight_analyser/complementary/passive/late_axes/COMPATIBILITY.md). Fix the direct source at 0, opening 232, with settings AB, AC and AD at 1, 3 and 5. No outcome is filled in from a separate launch.

Assign to each prepared mark $S$ the three signs $x_i$ of whether a strict majority of its letters belong to pair $i$. All eight sign words occur once. The three recorded answers distinguish all eight marks, so there is a fixed lookup from each joint answer to $x$. For instance B gives (+,?,?) and its lookup is (+,−,−). Neither unresolved station individually issued a minus.

A pole $(i,s)$ enrolls the four inputs with $x_i=s$ equally. On the matching question the signs have probabilities 1/2 and 0, with 1/2 unresolved. Either other question gives 1/4, 1/4, 1/2. The full six-by-eight table for the joint lookup is
$$
P(x\mid i,s)=\tfrac14 [x_i=s].
$$

## Fitting just this table requires dimension four

Assume one common encoding by density matrices and one common positive operator valued measurement, with no source side channel or free shared random seed. Restrict the rows to +1, +2, +3, −1 (signed axis numbers), and the columns to +++, −++, −−+, −−− in that order. The resulting matrix is lower triangular with positive diagonal. At step $j$ the j-th effect annihilates every earlier state's support by positivity, yet has positive expectation on state $j$. Thus the span of the supports grows at every step. This requires at least four dimensions.

Four suffice. In an orthonormal basis prepare $(e_0+s e_i)/\sqrt2$ and use effects $v_xv_x^\dagger/8$ with $v_x=(1,x_1,x_2,x_3)^T$. The effects sum to the identity and give $(1+s x_i)^2/16$. The [reader](read.py) checks the probabilities, frame sum and zero pattern exactly.

## Preserving the preparation mixtures requires eight

In the experiment the equal mixture of the opposite poles is the same uniform menu of eight preparations for each axis. Require the model to preserve this as the same density matrix $\tau=(\rho_{i,+}+\rho_{i,-})/2$. The four-dimensional construction above fails this condition. Its average is supported on the plane spanned by $e_0,e_i$.

For any proposed model let $E_x$ be its joint effects. On the support of $\tau$ define
$$
F_i=\tfrac12\tau^{-1/2}\rho_{i,+}\tau^{-1/2},\qquad
H_x=8\tau^{1/2}E_x\tau^{1/2}.
$$
Each $F_i$ lies between zero and the identity. Each $H_x$ is positive with trace one because the average distribution is uniform. By the table, $\mathrm{tr}(F_iH_x)=[x_i=+]$. Whenever two words differ, the corresponding supports lie in the mutually orthogonal one and zero eigenspaces of some $F_i$. This needs eight dimensions even using only the pooled rows and the mixture equality. Encoding each mark in a separate basis vector attains eight.

The same minimum follows directly from the recorded deterministic fine responses. Under uniform inputs a single $d$-dimensional encoding with no additional message can recover the whole input with probability at most
$$
\tfrac18\sum_x\mathrm{tr}(E_x\rho_x)\le\tfrac18\sum_x\mathrm{tr}(E_x)=d/8.
$$
The measured lookup is exact. This last bound still applies conditional on a shared random seed independent of the fine input. If a uniformly chosen bit is scored after the detector commits its word, each wrong word costs at least one bit, giving mean bit success at most $2/3+d/24$ for $d\le8$. A bare qubit would permit at most 3/4 by that test. This is a deduction from the joint table.

**Scope.** These statements bound the information required across the preparation and detector cut. The measured record includes three separately interrogated memories. An enlarged system may include the guide or source labels. In this preparation the travelling paid mark already supplies three classical bits. The dimension bound does not count species or assign eight polarization states to a photon.
