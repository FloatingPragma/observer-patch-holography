# Two counts separate the two increments

**In the ideal probability table the steps on ready and wait answers can be distinguished without knowing the port, the initial mixture or the terminal analyser.** The proof needs two distinct approval probabilities, a fixed preparation and readout for each sign, a diagonal delay instrument and visible interference. The [finite sample](README.md) compares more restricted clocks. It runs native Duet. The final law remains open.

[Population inverse](identify.py) · [Native calculation](channel.py) · [Branch checks](test_channel.py) · [Sample fit](infer.py)

## 1 · Substrate

In the guided experiment the moving sign stays in the three lower coordinates through the stop. Each crossing has a sharp reading only on the displaced single. The sign's old link acts on the triplet by a scalar. During the delay the holder has six halves and face 10 is stable. The ready and wait operations are diagonal on the two subspaces of scores zero and one. Their amplitudes are constant within each subspace.

Group all earlier outcomes into a density matrix $\rho$ just before the delay. Include any correlations with the displaced single at 0. Group all later operations, including retries, into the effect $F$ of terminal bit $G=1$. Both groups are independent of the number of inserted questions by the protocol. None of the four other partners on face 10 returns before the terminal measurement. Summing their answers preserves the reduced delay law. The other sign at 1 stays upper and the last strict sign has no effect on this pair of blocks. The last axial turn preserves the triplet ground projection. Summing the work answers and tags 0 and 3 gives precisely that projection.

### Summing the retries

[The native check](channel.py) keeps a three-dimensional traveller and a five-dimensional displaced single in that order even as they trade addresses. At each crossing both purses hold seven halves before the outward move or six before the return. Let $a$ be the diagonal of the joint ready filter and $b_j$ the diagonals for the three failure patterns. Multiply each entry $\rho_{uv}$ by

$$
 \frac{a_u\bar a_v}{1-\sum_j b_{ju}\bar b_{jv}} .
$$

Indeed each failure leaves the same comparison pending. The absolute multiplier for one summed failure is strictly below one by Cauchy–Schwarz and positive approval. Now apply the actual opposed turns and incoming link. Sum the fifteen work and phase branches on the displaced hand. Use these maps forward through three crossings and their adjoints back from the terminal projection through the remaining three. Terminal retries do not affect that projection in mean. [The test](test_channel.py) compares both directions and signs against all successful native work and phase outcomes and checks the retry series separately.

## 2a · Observer measurements and effective fields

Fix one sign. Let $P_i$ be the two block projections on the holder tensored with identity elsewhere. Put $C_{ij}=\mathrm{tr}(F P_j\rho P_i)$ and $W_{ii}=\mathrm{tr}(\rho P_i)$, with $W$ diagonal. For any diagonal operation $D=\sum_i d_iP_i$,

$$
 d^\dagger C d=\mathrm{tr}(F D\rho D^\dagger),\qquad 0\le C\le W .
$$

Write the two approval probabilities $0<p<q<1$, the second weight $w=W_{22}$, the number of approvals $k$ and the number of waits $l=n-k$. Divide both observed probabilities by $\binom{n}{k}$, since the diagonal operations commute. For the count alone one obtains

$$
 (1-w)p^k(1-p)^l+wq^k(1-q)^l.
$$

For the joint event with $G=1$, the result is

$$
 y_{kl}=A p^k(1-p)^l+B q^k(1-q)^l+
 2\Re\left[c\,(\sqrt{pq}e^{-i\omega})^k
              (\sqrt{(1-p)(1-q)}e^{-i\nu})^l\right].
$$

Here $\omega$ and $\nu$ are the relative advances on approval and wait in the chosen convention. All effects of the preparation and later detector enter $A,B,c$. A general classical memory or an apparatus that changes with the selected delay need not have this form.

### The finite inversion

1. At one fixed $n\ge3$ compute $m_j=E[\binom K j]/\binom n j$ for $j=1,2,3$. These are moments of a two-point law. For $m_2>m_1^2$, put $S=(m_3-m_2m_1)/(m_2-m_1^2)$. The roots of $x^2-Sx+Sm_1-m_2$ are $p,q$. This follows by averaging the root equation and its product with $x$.
2. Hold $l$ fixed. Apply the difference operator $(E-p)(E-q)$ where $E$ advances $k$ by one. It annihilates both real population terms. The residual $r$ satisfies
   $$
   r_{k+2}+pq\,r_k=2\sqrt{pq}\cos(\omega)\,r_{k+1}.
   $$
   Six consecutive joint probabilities give two such equations. Unless the inner two residuals both vanish, they determine the cosine.
3. Hold $k$ fixed and advance $l$, replacing $p,q$ by $1-p,1-q$. The same argument gives $\cos(\nu)$. A question clock predicts equal cosines. An approval clock predicts $\cos(\nu)=1$.

The native check uses the count distribution at 20 questions, the six pairs $(20+j,0)$ and the six pairs $(20,j)$ for $0\le j\le5$. For both launch signs the results are $p=0.8290291182$, $q=0.8824969026$, $\cos\omega=0.9980475107$ and $\cos\nu=1$ to the precision shown. A separate test with two different nonzero increments checks that the formula can recover either. If a level is missing, the rates coincide or a residual vanishes, this inversion can fail. The two cosines allow sign and whole-turn ambiguities. Simultaneous conjugation always preserves these readings.

## 2b · Observer comparison

The exact recurrence uses probabilities, including rare count cells. For the archive, maximize the count mixture likelihood numerically from four starts with logits in $[-14,14]$. Use common rates and separate mixture weights by sign. Keep these estimates fixed when comparing phase rules. This fit has no global likelihood certificate.

Let $u$ be the posterior second weight after observing $n,k$. The matrix $W^{-1/2}CW^{-1/2}$ lies between zero and identity. The conditional prediction therefore has the form

$$
 a+b(2u-1)+2\sqrt{u(1-u)}[c_1\cos(t\theta)+c_2\sin(t\theta)],
 \qquad \|(b,c_1,c_2)\|\le\min(a,1-a).
$$

Use $t=k$ or $n$, a common magnitude $\theta$ and a separate effect per sign. The null sets $\theta=0$ and still uses the count information. For each trial frequency minimize the mean squared prediction error by accelerated projected steps, clipping the two effect eigenvalues to $[0,1]$. Search 1,025 frequencies on $[0,\pi]$ and refine the best neighbourhood at 81 points. Only for out-of-fit log scoring mix every probability with 1% fair noise.

[The profile check](profile.py) bounds the numerical search error at the fitted mixture. For each fixed frequency, minimizing the tangent plane over the two effects bounds the optimum below. For fixed effects $|P'|\le t/2$ and $|P''|\le t^2/2$. Therefore the absolute second derivative of mean squared loss is at most $1.5\,\mathrm{mean}(t^2)$. In a cell of width $h$ subtract this bound times $h^2/8$ from the smaller endpoint lower bound. That works even if the minimizing effect changes. Discard cells that cannot improve the best feasible loss and bisect the rest.

On the full panel, the surviving approval minimum lies between 0.06143 and 0.06153. The question minimum lies between 0.05207 and 0.05220. All four training and full searches bound remaining loss improvement below $2\times10^{-6}$ with ordinary floating point arithmetic. These brackets concern optimization at the fitted count law. Use the [resampling results](README.md#scale-and-uncertainty) for sampling sensitivity.
