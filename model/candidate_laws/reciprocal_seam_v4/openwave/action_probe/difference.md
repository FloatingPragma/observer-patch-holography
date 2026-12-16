# Two separate teams recover the same three moments

**The D team alone recovers the price, its clock-weighted energy and its second moment.** The other path stays live and unobserved. On six simulated settings and two preassigned appointments the result agrees with the [joint scores](README.md) and an independent scan of [signed coincidences](../row_26/mark_limit.md). Their agreement is conditional on the two coupled launch profiles. A control below changes one of them.

[Terminal scores](difference.json) · [Replay](difference.py) · [Checks](test_difference.py)

## 2a · What the D team does

Keep the [same preparation and appointments](README.md#2a--what-c-and-d-compare). The 404 D holders alone use the eleven settings there, reporting counts or pairs of terminal X,Y signs. Sum their scores for three Hermitian matrices. All trials count. The D blank rate p suffices, since the two paths are always blank together. The other team can independently read E-path records on the same copies. Neither shares outcomes until comparison.

Here is the weighting rule. Index A cells by j from the first tap cell, zero at that cell. For the two sites separately use the real matrix
\[
 B_{jk}=\sqrt{2}\,[1_{k\le j}-1_{0\le j}].
\]
For each matrix O below, score \(B^* O B\) on **D**. This is classical weighting of the sign products. No operation integrating a wave is needed. The D launch is the difference of the even-cell tap and its one-cell translate divided by \(\sqrt2\). Translation commutes with a full sweep in the bulk. Thus every occupied D column sums to zero over cells for each site type and B takes that column to the evolved even-cell tap. Its output still has a blank collar. This identity holds term by term even for overlapping coherent launches.

Use the [joint calculation's](README.md) single-path notation \(F,R,S,L=L(X),T_0=T(X)\). In this calculation the spectator still carries its original E tap. Set
\[
 K=2I-2R-4S^2,\qquad W=K/S,\qquad H=(LW+WL)/4,
\]
\[
 T=(T_0W+WT_0)/2-K-R-(R-I)/(2S^2).
\]
For measured means k,h,t of the three pulled-back scores K,H,T at local label \(m_n=1/8+n/N\), report
\[
 M=-Nk/p,\quad E=m_n M+h/p,\quad
 P=(m_n^2+N^{-2})M+2m_n h/p-t/(Np).
\]
For example the D team reads \(M=27.62439\), \(E=13.81219\) both for the centred pulse and a split into earlier and later components. P rises from 6.907216 to 6.934193, whether those components have the same or opposite signs. On the overlapping negative arm it reads \((39.76143,19.96720,10.02883)\).

## Why it works

Write \(A_j=\langle e_0,F^j e_0\rangle\) for the [single E return](../row_28/guide_current.md). After the B weighting the *real* lag coefficient for K with the spectator included is
\[
 \operatorname{Re} A_j (A_{j+2}+A_{j-2}-A_{j+1}-A_{j-1}),
\]
where the real part applies to the whole product. This follows from \(K=F^2+F^{-2}-F-F^{-1}\). Since \(A_0=1\), \(A_{-j}=A_j^*\) and \(A_j=(1-i){2l\choose l}/(2\cdot4^l)\) for \(j>0,\ l=\lfloor j/2\rfloor\), it is \(-1/2\) at zero, \(1/4\) at ±2 and zero elsewhere. This is precisely the polarized sine price divided by \(-N\) for every **real** primitive, including all interference terms.

Use symmetric Green kernels for compact matrix elements. At cell separation l the kernels of \(1/S,1/S^2\) are \(2|l|,\ 4(|l|^3-|l|)/3\). Their second differences follow from \(4S\) being the unit second difference. Equivalently average the Laurent expansions at zero and infinity. This prescription commutes with differentiation and multiplication by Laurent polynomials. Singular series never need multiplying together. In particular \(W=-2(I+4C)-4S\) with C from the [joint test](README.md).

Now \(\Delta O=F^\dagger O F-O\) gives \(\Delta K=0,\ \Delta H=K,\ \Delta T=2H+K\) by the two local drift identities. The last three terms of T cancel its response on the seed. With \(X=-z\partial_z\), the [symbol check](test_difference.py) gives
\[
 T_0 W e_0/2=[K+R+(R-I)/(2S^2)]e_0,\qquad T_0 e_0=0.
\]
These identities apply to compact columns as forms. The finite implementation pads before multiplying and crops before scoring. Reversal fixes W and negates L. Hence, between histories of indices j,k, the [same drift argument](README.md#the-prediction) multiplies the K matrix element by \(-(j+k)/2\) for H and by \(jk\) for T. This proves all three decodings.

## Why no uniformly bounded D score works

**Even for M alone, no family of one-copy D scores of uniformly bounded operator norm recovers \(-pM/N\) for every real compact launch as the allowable horizon grows.** Here the score is averaged before dividing by the measured p. Settings and weights may depend on horizon and appointment but must work for the whole family at that appointment. The horizon includes every fixed integer lag and finite set of translations eventually, with an untouched collar. This result allows the finite scores above. It says nothing against nonlinear decoding, a restricted set of shapes or an E-path score.

1. **Reduce to a conserved score.** A real weighted mean of D outcomes gives a Hermitian effect with weights of either sign. The D marginal has no coherence between blank and occupied sectors. The zero launch fixes its blank mean to zero. Divide out p and the common \(\pi\) in occupied expectations. Embed each one-mark score by zero extension on the infinite line, aligning tap origins. If their norms were bounded, a diagonal subsequence on matrix entries would converge to a bounded form of the same norm bound on finitely supported vectors, hence a bounded operator. The launched columns for every fixed finite list of lags are compact and independent of the distant walls. Thus all their real quadratic tests pass in the limit. Pointwise errors tending to zero on these normalized tests would suffice.

   Conjugate this operator by integer powers of F on D. This translates all its history indices equally, while the unmeasured E factor depends only on the lag. Every translate therefore passes the same tests, which depend only on the lag for M. Take arithmetic means of the first L translates. Their commutation error in norm is at most twice the norm bound divided by L. A further subsequence as above gives a bounded commuting score G. Neither spatial homogeneity nor conservation was assumed.

2. **The signed measure is unique even with real launches.** Write \(F=e^{-i\theta}\) spectrally. The sign is fixed by \(S=(\cos k-1)/2=-\sin\theta\le0\) at cell momentum k. Both branches lie in \(0\le\theta\le\pi\). Let \(\nu_E,\nu_D\) be the spectral probability measures of the two seeds. G gives a real signed measure \(\nu_G(B)=\langle D,G\,1_B(F)D\rangle\) bounded in absolute value by \(\|G\|\nu_D(B)\). The K calculation gives another solution \(K(\theta)\nu_E\). Their difference \(\mu\) has mass zero by the single-tap test. For every positive integer n, polarization of two real taps and the spectator return \(A_n\) give
   \[
   \int(\cos n\theta-\sin n\theta)\,d\mu=0.
   \]
   In fact \(A_n\) is a positive multiple of \(1-i\). Thus the square of each Fourier coefficient of \(\mu\) is purely imaginary. The ordinary convolution \(\mu*\mu\) on \([0,2\pi]\) has **every cosine moment zero**, including the constant. Cosines span a dense subspace of continuous functions symmetric about \(\pi\), by polynomial approximation in \(\cos\theta\). Test \(e^{t\theta}+e^{t(2\pi-\theta)}\) for real t. With \(L(t)=\int e^{t\theta}d\mu\), this yields
   \[
   L(t)^2+e^{2\pi t}L(-t)^2=0 .
   \]
   Both terms are real and nonnegative. All moments of \(\mu\) vanish by differentiating at zero, so \(\mu=0\).

3. **The D tap loses weight on one branch.** Its spatial difference contributes \(1-\cos k=-2S\), so \(d\nu_D=2\sin\theta\,d\nu_E\). Yet \(K(\theta)=2-2\cos\theta-4\sin^2\theta\) tends to 4 at \(\pi\). Every left neighbourhood of \(\pi\) has positive E weight. Indeed the negative-R branch near nonzero small k has even-cell probability \([1-(1+S)/\sqrt{1-S^2}]/2>0\), since the even cell has mean R equal to \(1+S\). Thus the required measure cannot satisfy the bound in step 2.

This also rules out a uniformly bounded raw output per trial in this class. It gives no optimal rate of divergence or lower bound on the variance of every protocol.

**Controls and precision.** Moving the prefix subtraction anchor by one cell changes nothing on the prepared family. Replacing the D tap by a single even cell at the appointment instead gives M equal to zero or N under those two choices at unit occupied-to-blank weight. For an even tap on each path, the joint price is then \(-N\operatorname{Im}(A_1^2)=N/2\). This falsifies unrestricted agreement. Moreover large cancellations make this D decoder expensive. In the 404-site implementation the sums of absolute coefficients on individual count and pair means are below \(5.6\,10^6,\ 8.6\,10^9,\ 10^{14}\) respectively. Multiply each by a uniform error bound to bound the corresponding raw score error before blank division. No physical counting precision is claimed.

**2b · Scope.** This is agreement of measured source moments under common calibration. It predicts the same scalar aperture response conditional on the field identification. Neither proper area nor a gravitational coefficient follows from agreement alone.

Run the module model.candidate_laws.reciprocal_seam_v4.openwave.action_probe.difference under the repository Python to reproduce the scores.
