# Can observer 13 receive the screened tag with no radiation?

**Yes, with a large dependence on the preparation of the three colours.** On fresh Level 1 copies observer 10 heralds the lower weak single and releases it together with its three nearest compensators. After 18 records observer 13 checks for the same pattern with the lower at 13. The observers require the joint radiative vacuum on arrival. The following are calculated probabilities per herald.

| Initial colours | Unit gain | Half gain |
|---|---:|---:|
| Colour singlet | $1.43\times10^{-5}$ to $2.32\times10^{-5}$ | $7.06\times10^{-8}$ to $1.78\times10^{-7}$ |
| Symmetric combination | 0.0357 to 0.0367 | 0.00117 to 0.00120 |

A hit fixes the parked longitudinal energy at **1/12** with no excess photon energy. Both the sending and receiving patterns have this energy. It belongs to the **neutral** preparation. The lower is the unique negative stock on the device. Its individual rest energy is invisible to this comparison at fixed inventory. Switching the exchanges can do work, so an intact hit does not establish a lossless journey.

## Trial and detector

Use the [Level 1 strict preparation](SCREENING.md) on the contacts of **20261203-electric-seams-v1**, seed 2026120113, Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [journal](../../../runs/manifest.json) verifies the birth and contact geometry. Supply the coherent colour preparation, matching coherent field, principal field interpolation, simultaneous Hamiltonian and analyzers on a replica.

* Order the six seats as 10, 13, 11, 36, 15, 33. Prepare the three colours as below in a common supplied frame. The determinant vector is a singlet under the same $SU(3)$ on each colour. No dynamical non-Abelian field enters this comparison.
* Keep both collar records of the lower-at-10 herald, of combined probability $1/2$. The handoff puts the neutral upper at 8, parked thereafter. The input reads $(L,C,C,C,0,0)$ where $C$ means any colour. The other branch fails. Read charge without measuring individual colours on the heralded copies.
* Release the [five exchanges](SCREENING.md#can-this-pattern-move-without-a-prescribed-sequence) together. Use 18 records on 10's continuing clock compared with 13 under c3, giving $\tau=6$. The gain affects all five exchanges with the reference clock fixed. Keep all intermediate contacts unread.
* A hit requires $(C,L,0,0,C,C)$ and zero occupations in all 26 [calibrated modes](ECHO.md) in the receiving sector. The charged contact readings commute with this terminal field measurement. Every other outcome counts as a miss. The operator preserves each prepared colour combination up to an ordering sign. Thus the joint outcome in each sector is a single transition probability even when the colour labels go unread.

With independent trials and a fixed count of accepted heralds, classify unit gain by at least 5 hits in 1,500,000 singlet trials or 10 in 1,000 symmetric trials. Both one-sided binomial errors in each test are below $10^{-4}$ even with absolute shifts of the hit probability up to $10^{-7}$ and $10^{-4}$ respectively. This is a detector requirement. The journals supply no such particle counts or dark-rate qualification.

## Preparing the singlet without writing the permutation to the field

Begin with sharp colours 1, 2, 3 on 13, 8, 36. Keep the double at 10 and vacancy at 11. Supply a coherent six-arm register with equal amplitudes and the words 000, 100, 010, 110, 011, 111. Use five booked rounds with a c4 turn after each.

1. Exchange 10 with 13 and 8 with 11 in parallel.
2. In the next three rounds, apply a controlled exchange from 10 toward 36, 11 and 36 in order. A set bit exchanges the colours and a clear bit holds. Only the six-arm register keeps the choice.
3. Repeat the first round, restoring the double and vacancy.

These six routes produce the six different colour words. The increments on 10 toward 13 and 8 toward 11 are $(4,-1)$ in the first round and $(-4,1)$ in the last. All intermediate increments vanish. Thus even the field phases are common to every arm. To deliver the [prescribed strict input](SCREENING.md#close-screening-and-its-reader), supply a displaced vacuum whose mean is obtained by inverting these five common turns and kicks. The replay checks its divergence and zero magnetic mode and returns to the target by exact rational arithmetic.

Project the register onto the normalized uniform and parity vectors, the latter with sign $(-1)^{\text{number of exchanges in the three controlled rounds}}$. Each gives probability $1/6$ and leaves the matching normalized sum of colour permutations. Keep both records separately. The other outcomes have combined probability $2/3$. With the strict herald, each channel accepts $1/12$ of all attempts. The controller supplies the phase conventions of the full swaps and holds. To check coherence on separate copies, project the register before the last round and compare any colour transposition with a hold. The swap expectation is $-1$ in the singlet and $+1$ in the symmetric channel. Dephasing the route register gives zero in both while preserving the register outcome frequencies.

## How to keep the whole radiation field in the bound

[Calculation](arrival.py) · [Independent checks](test_arrival.py)

There are 60 arrangements of one lower, three colour positions and two vacancies. In the singlet sector exchanging two colours gives a minus sign. Moving one colour past $k$ occupied colour positions in the chosen ordering gives $(-1)^k$. The symmetric vector has positive signs. The tests intertwine both reductions with all 360 labelled words.

Every arrangement $w$ determines a unique flow $E_w$ on the five-edge tree with its required divergence and zero on the exterior. Each swap adds exactly the difference of the two flows. Let $z_w$ be the vector of their real [electric displacements](ECHO.md#from-return-counts-to-one-crossing) in a common oscillator frame, with the longitudinal part projected away. Both endpoint gradients have $z=0$. Since translations along each of these real axes commute, transforming by the word-dependent displacement removes every kick from the exchange terms. In that frame
$$
H=J L + d_w + \sum_j\nu_j a_j^\dagger a_j
+\sum_j g_{wj}(a_j^\dagger+a_j),
\quad
d_w=\|E_w\|^2/36+\sum_j(\nu_j-\Omega_j)z_{wj}^2,\quad g_{wj}=\nu_j z_{wj}.
$$
Here $L=\sum_e(I-S_e)/2$ uses the signed material swaps, $\nu=\theta/h$ rotates the field and $\Omega=\sin\theta/h$ calibrates its quadratic. Completing the square gives the longitudinal minimum. The tests verify it independently with the full graph pseudoinverse.

Two independent centre gradients among five edge directions have zero projection. The drives span three directions. Starting with those directions, append orthogonal blocks obtained by applying $\nu$ once to the last block. Symmetry of $\nu$ makes its matrix block tridiagonal. Give each photon in block $k$, starting at zero, weight $k+1$. Every term of $H$ changes the total weight by at most one. For projection $P$ through weight $G$, the entire residual $R=(I-P)HP$ thus fits in weight $G+1$. At $G=6$ the retained oscillator basis has 415 words. The tests compare the residual to the next enlarged matrix.

Write $u_s(t)=\exp(-itPHP)s$ for the projected evolution from either endpoint. Let $I_{s,j}$ bound the integral of $\|Ru_s(t)\|$ on panel $j$ of twelve equal panels. The error in the vacuum amplitude from $x$ to $y$ obeys
$$
|\langle y|e^{-i\tau H}x-u_x(\tau)\rangle|
\le\int_{s+t\le\tau,\ s,t\ge0}\|Ru_x(s)\|\,\|Ru_y(t)\|\,ds\,dt
\le\sum_{j+k\le13} I_{x,j} I_{y,k}.
$$
For the first inequality expand the input error once by Duhamel. Its residual is orthogonal to the projected reverse evolution. Apply Duhamel to the remaining reverse error too. All matrices and endpoint vectors here are real, so reverse and forward residual norms from the same endpoint agree. Number the panels from one. The triangular sum includes the whole of each intersecting boundary rectangle.

## Numerical error controls

Set $b=\max_w\|g_w\|$. Positivity and the occupation bound give
$$
0\le PHP\le 2a=\pi G+\max d_w+2b\sqrt G+5J,\qquad
\|R\|\le r=\pi G+b\sqrt{G+1}.
$$
Only creation and free propagation can raise weight. Expand the projected evolution about $a$ in Chebyshev polynomials of $PHP/a-I$. The common phase drops out. The coefficients are $(2-\delta_{k0})(-i)^k J_k(at)$ by Fourier expansion at eigenvalue $\cos u$. Omitting orders $k\ge n>a\tau/2$ costs at most
$$
\epsilon=2(a\tau/2)^n/[n!(1-a\tau/(2n+2))].
$$
This uses $|J_k(x)|\le(|x|/2)^k/k!$ from the normalized integral against $(1-u^2)^{k-1/2}$ on $[-1,1]$.

Use 32-node Gauss–Legendre quadrature on each panel of width $w=1/2$ for the mean squared residual. The exact integrand has derivative of order 64 bounded by $r^2(2a)^{64}$ by the product rule after removing the common phase. The midpoint Taylor remainder and exactness through degree 63 bound the mean error by $2r^2(aw)^{64}/64!$. Add this to the computed mean square, take the square root, add $r\epsilon$ for the finite series and multiply by $w$. Cauchy–Schwarz and the triangle inequality give $I_{s,j}$ this way. Add $\epsilon$ to the endpoint amplitude allowance before squaring.

The table rounds the weight-six estimates outwards. The bounds cover the omitted Fock space, series and quadrature errors analytically. Computation uses floating point without interval rounding. Repeating at weight seven gives $[1.741,1.960]\times10^{-5}$ and $[0.03608,0.03632]$ at unit gain. A separate sparse matrix exponential checks the projected amplitude on a smaller basis.

```sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.arrival
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.arrival --grade 7
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_arrival.py
```
