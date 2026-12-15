# A third return fixes the missing block. The fourth rejects the model.

**Eight calibrated flag signals require at least 24 real coordinates in a standing-wave description.** At the reference, a model with sixteen coordinates fits the full symmetrized tables through write 15. It predicts a normalized return sum of −5.39585 at write 20. The actual comparison gives −.05555.

[Late probabilities](late_modes.json) · [Calculation](late_modes.py) · [Checks](test_late_modes.py) · [First two returns](visible_modes.md)

## 2a · Two further terminal marks

Repeat the [nine-holder singlet experiment](nested_screen.md) on Level 202, radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Use the same supplied reference, singleton detector and sweep starting before DG. These are simulated follow-ups. For each ordered pair among A through H, record the first flag at launch and the second at the continuing mark 15 or 20 including waits. Use separate copies at each delay, no intermediate measurements and all outcomes. The ninth centred flag is redundant.

Convert each mismatch m to \(1-9m/4\) and average the two directions. This uses the unprobed singleton probabilities. At n sweeps call the result \(C_n\), with \(G=C_0\). Compare the normalized sums \(\operatorname{tr}(G^{-1}C_n)\), which count eight at zero. This normalization removes the overlaps between probes.

## What a short record leaves free

Test a real standing wave with equal calibrated intervals and fixed probes. Write T for the cosine of the one-interval phase operator. Normalize G to I by a congruence on every table. The corresponding probes U are orthonormal. From the normalized tables \(c_n\) the first four power moments \(U^*T^jU\) are
\[
 A=c_1,\quad J=(I+c_2)/2,\quad K=(3c_1+c_3)/4,\quad M=(3I+4c_2+c_4)/8.
\]
These identities follow by expanding the multiple-angle cosines. At the reference \(Y=(J-A^2)^{1/2}\) is positive definite. In sixteen coordinates the eight vectors \((TU-UA)Y^{-1}\) complete U to an orthonormal basis. The cosine operator therefore takes the form
\[
 T=\begin{pmatrix}A&Y\\Y&B\end{pmatrix}.
\]
The first two returns put no further condition on symmetric B beyond T being a contraction. No extra invisible modes are required.

| Choice of B | Extremes of T | Third normalized sum |
|---|---|---:|
| −.1 I | −.78463, .95738 | .01723 |
| +.1 I | −.69211, .97159 | 2.03067 |
| Inferred from the third table | −.71692, .94899 | .47942 |

Each control realizes a wave with phases arccos of the eigenvalues. Even about the same blank, B = ±t I along a small [source variation](matched_sources.md) gives the same first two tables and opposite contributions ±8 to the derivative of the complete trace of T. Strict contraction at t=0 permits both continuations. These are alternatives given the short symmetrized data alone.

The third table fixes \(YBY=K-AJ-JA+A^3\). Reserve the fourth table. The difference between M and the upper block of the inferred \(T^4\) is positive definite, with least eigenvalue .01974. The corresponding fourth cosine uses \(8M-8J+I\), giving the discrepancy above.

## How many coordinates are needed?

Use the same power combinations **before** normalizing, replacing I by G. The block matrix with entry \(M_{i+j}\) for \(0\le i,j\le2\) is the Gram matrix of the original probes and their first two powers under T. Its least eigenvalue is .0048279. Each entry uses convex averages of returns. An absolute error .00008 per mismatch, including all systematics, changes its operator norm by at most \(24(9/4)(.00008)=.00432\). Even that budget leaves rank 24 at the predicted reference. This is a precision requirement.

The rank holds **exactly throughout the matched family**. As in [the earlier test](visible_modes.md), use the half sum of forward and inverse Heisenberg evolution for T. On the 42 singlet input columns evaluate each flag \(Z=3P-I\), \(TZ\) and \((2T^2-I)Z\) with the full 1,680 output words. The test clears denominators by \(2\cdot16^{2n}\) for n=0,1,2 and checks a nonzero integer Gram determinant modulo 101 after separating real and imaginary parts. Full support on those input columns means the same linear independence holds in every prepared inner product.

**2b · Limit.** This is a lower bound on the dimension of a response model. Equal proper intervals, the [complete spatial wave trace](proper_trace.md), wall conditions and their correspondence to the entropy regions remain independent requirements. Counting more flag modes alone gives no physical area response.

Replay with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.late_modes` from the repository root.
