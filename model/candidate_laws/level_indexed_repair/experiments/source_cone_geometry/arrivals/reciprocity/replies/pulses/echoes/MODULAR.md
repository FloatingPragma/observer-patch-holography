# Can the same supplied dial run with the two recorded rhythms?

**At the sampled marks, yes. Between marks there are different predictions.** Give 197 a sharp reading of its position in the 168-gap rhythm and ask again halfway through one gap. Two possible modular clocks predict probabilities 0.810593 and 0.000071 for finding it in either the starting or the next position. Both reproduce every recorded advance. This is a calculation on the [measured cycles](WINDING.md) of level-indexed repair v0.1. The final law remains open.

The construction uses the paper's [three-sector reference](../../../../../../../../../../paper/executable_observer_construction.tex). It adds a memory of the joint rhythm, with a choice of quantum reference on it. The law supplies neither that reference nor an independently timed intermediate measurement. The construction concerns the marks at a single observer. It does not repair the [common credit scale](WINDING.md) or specify a time for every individual credit.

The [individual receipt test](CREDITS.md) derives the exact memory cost of advancing at each credit and asks when a second frequency is possible.

## 2a · The sampled clock

Use \(n=168,C=433\) at 197 or \(n=165,C=431\) at 774. During the measured periodic window, let \(j\) be the position read from the two input words and \(s\) the current sector. A gap with \(c_j\) receipts gives the permutation
\[
  (j,s)\longmapsto(j+1,s+c_j)
\]
with indices taken modulo \(n\) and three. Since \(C=\sum c_j\) is coprime to three, this is one cycle on \(3n\) labels. Predicting those labels requires no quantum assumption. We ask whether there exists a finite modular description of the same shift.

Keep the paper's reference \(\sigma_3=\mathrm{diag}(1,3,9)/13\). Let \(D^x\) have diagonal entries \(e^{2\pi i k x/3}\) for \(k=0,1,2\). The three Fourier positions \(f_s\) obey \(D f_s=f_{s+1}\). With \(S|j\rangle=|j+1\rangle\), define
\[
 V(|j\rangle\otimes v)=|j+1\rangle\otimes D^{c_j}v,\qquad
 G=\sum_j |j\rangle\langle j|\otimes D^{h_j/n},
 \qquad h_{j+1}-h_j=C-nc_j,\quad h_0=0.
\]
The same periodic correction that spreads the credits over the gaps gives
\(GVG^\dagger=S\otimes D^{C/n}\). A product reference in the original coordinates cannot do this shift. Its action on the dial would be independent of \(j\), whereas the advances vary.

Set the parameter of one complete gap to the mean number of receipts times the supplied increment,
\[
 \tau=\frac Cn\frac{2\pi}{3\log 3},\qquad r=\exp(2\pi/(n\tau))=3^{3/C}.
\]
In the Fourier basis where \(S\) has eigenvalues \(e^{2\pi i a/n}\), give the memory weights proportional to \(r^a\), \(0\le a<n\). Call the normalized density \(\rho\). Then
\[
 \sigma=G^\dagger(\rho\otimes\sigma_3)G,\qquad
 \sigma^{i\tau}=V
\]
up to a common phase in the second equation. Indeed \(r^{i\tau}=e^{2\pi i/n}\) and \(3^{i\tau}=e^{2\pi i C/(3n)}\). Tracing out the memory leaves exactly \(\sigma_3\) since every \(D^x\) commutes with it. These are sufficient choices for a mathematical realization.

## How much coherence would the clock require?

Consider any finite faithful reference \(\sigma\) whose modular unitary \(U=\sigma^{i\tau}\) carries each sharp phase projector \(P_j\) to \(P_{j+1}\) on the full support. The projectors sum to identity. Their ranks can exceed three. Let \(\eta\) be any reference block diagonal in those phases. This includes every mixture of preparations whose phase can be predicted with certainty. With trace distance \(T=\|\sigma-\eta\|_1/2\),
\[
 T\ \ge\ \max_{0\le k\le n}
 \left(\frac{1-r^{-k}}{1-r^{-n}}-\frac{k}{n}\right).
\]
The lower bound is at least **0.156340** at 197 and **0.154349** at 774. The corresponding maximizing tail sizes are 75 and 74. Trace distance uses all mathematical effects. A particular observer may have access to fewer.

Here is the proof. It extends the [marked preparation argument](../../../../../../interval_clock/reference/BOUND.md) to distance from every phase mixture.

1. Put \(Z=\sum_j e^{2\pi i j/n}P_j\). Then \(ZU=e^{2\pi i/n}UZ\). Thus the eigenspaces of \(U\) come in orbits of length \(n\) and equal dimension. Compress both references onto these eigenspaces and discard off-diagonal blocks. This cannot increase trace distance, since the operation averages conjugations by independent block signs. The blocks of \(\eta\) within an orbit have the same eigenvalues since \(Z\) commutes with \(\eta\).
2. In each block, comparing eigenvalues in descending order gives a lower bound on trace norm distance. Indeed for Hermitian \(A,B\), the common upper bound \(M=B+(A-B)_+\) has each ordered eigenvalue at least the corresponding one of both. Summing the two excesses gives \(\mathrm{tr}(2M-A-B)=\|A-B\|_1\).
3. At a fixed rank across the orbit, sort the \(n\) eigenvalues of \(\sigma\) in increasing order. Consecutive ratios are at least \(r\), since their phases under \(x\mapsto x^{i\tau}\) are distinct points of one equally spaced orbit. Thus the largest \(k\) carry at least the displayed geometric tail fraction of their sum. To see this, divide each entry by the corresponding geometric weight. The quotients are nondecreasing, so their weighted average on the upper tail is at least their overall weighted average.
4. For \(\eta\) the same selection carries exactly \(k/n\) of each rank's sum. Add over ranks and orbits. Both full lists sum to one. The excess on the selected entries is at most half their total absolute difference, proving the bound.

Equality is possible with the constructed \(\sigma\) and \(\eta=I_n/n\otimes\sigma_3\). Conjugating both by \(G\) reduces their distance to that between normalized geometric weights and uniform weights. The argument requires a shift of the entire sharp measurement. The sampled record alone gives no such operator identity on unobserved levels.

## What could distinguish two continuous clocks?

Replace the exponent \(a\) in the memory weight by \(a+n\) for every odd \(a\), and normalize. This is another possible reference. It changes no integer step, the dial marginal or the probabilities for a position measurement of the memory reference. The latter are uniform in both cases. The half-step amplitudes of the odd modes change sign.

Prepare a sharp joint position at mark zero. Ignore the dial on readout. The two predicted probabilities for a memory displacement \(j\) at half a step are
\[
 p_b(j)=\left|\frac1n\sum_{a=0}^{n-1}
       e^{\pi i a(1-2j)/n}(-1)^{ba}\right|^2,\qquad b=0,1 .
\]
The controlled dial rotations at either end do not change these memory probabilities. For even \(n\) the probabilities of zero or one combined are \(2/[n\sin(\pi/(2n))]^2\) and \(2/[n\cos(\pi/(2n))]^2\). For odd \(n=165\), position 83 has probability \(1/165^2\) in the first case and one in the second.

One half-step prediction survives any branch choice under a specified preparation. Write \(K=\sigma^{i\tau/2}\) and prepare the uniform mixture on \(P_0\). The probability of \(j\) is proportional to \(\|P_j K P_0\|_2^2\), with the Hilbert–Schmidt norm. Taking adjoints, using \(K^\dagger=K U^\dagger\) and shifting both indices by \(1-j\) preserves the norm and gives \(\|P_{1-j} K P_0\|_2^2\). Thus for even \(n\) the two parities have equal probability. No midpoint was identified in the archive. Splitting a scheduled service in half would supply the missing time by hand.

Run `python -IBS modular.py` for the [arithmetic check](modular.py). It uses the actual advances from the four longer clock comparisons, brackets the geometric tails using integers and computes the half-step probabilities in the joint basis. No spectrum in energy units follows from the construction.

[Keeping every second or fourth mark](STRIDE.md) makes some intermediate positions observable and tests which logarithms can preserve them.
