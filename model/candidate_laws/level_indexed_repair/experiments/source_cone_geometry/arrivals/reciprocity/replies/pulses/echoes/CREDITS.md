# Can the clock advance at every receipt?

**A reversible predictor of the next payer and the three-position dial needs at least 1,299 dimensions at 197 and 1,293 at 774.** These bounds are attained. Any such autonomous clock with less than twice the minimum has an exact period on the prepared orbit, even between receipts. It cannot provide two observable frequencies of irrational ratio on that orbit.

The books come from level-indexed repair v0.1. The dimension statement concerns an effective representation with specified timing and readout hypotheses. Neither a quantum register of that size nor an elapsed time is measured here. The final law remains open.

## 1 · Opening and 2a · What the receivers can predict

Use the [complete Level 3 runs](TRAINS.md#1--replay) with placement one, seed 59183, both priorities and five opening tags. The two traversals of each opening agreed. [Preserved books](trains.json.gz) SHA-256 `81aa242315a96d1125d853d569f3ecadb51f4e073ce2e83b1a1d131f4c07f700`.

Take the final 2,620 incoming payments in each saved prefix. This common window is retrospective. Each end reads just its ordered payer identities. Discard every issue and the dispatch boundaries. Choose the shortest repeating word with at least two copies in the first 900 receipts. From this word form a table from a trailing window of payers to the next payer and its position in the cycle. Use no position counter for this lookup.

| Receiver | Period \(C\) in receipts | Shortest window | Correct later positions and payers per priority | Period \(d\) with the dial |
| --- | ---: | ---: | ---: | ---: |
| 197 | 433 | 53 | 1,720 of 1,720 | 1,299 |
| 774 | 431 | 124 | 1,720 of 1,720 | 1,293 |

One fewer payer leaves two identical windows with different next payers. The scores overlap. The original [dispatch calibration](WINDING.md) on other seeds predicts these cycle lengths without the payer lookup. At 197 the 168 gaps of a cycle contain 433 receipts. At 774 the 165 gaps contain 431. Each \(C\) is coprime to three. Appending the receipt number modulo three gives joint period \(d=3C\). The sector is a count, with an arbitrary starting position. A coherent implementation of the sector is a separate premise.

A [separate preparation](BRANCHES.md) uses three receivers to distinguish intervals by four phases. The [real-duration bound](SENSITIVITY.md) quantifies the calibration it would require.

## 2a · A sharp lower bound without observing the hidden motion

Ask for a single finite clock that gives the reported payer and sector with certainty at each credit. Use an arbitrary preparation, one fixed readout, and one fixed unitary advance per credit, with no reset, fresh input, feedback or count argument to the readout. A readout can be tested on a separate copy at each elapsed step. This hypothesis asks the clock to predict the record. A device driven by the payer on every use is outside the test.

For each lag \(1\le h<2d\) except \(h=d\), the [reader](credits.py) exhibits at least one pair of different outputs \(h\) receipts apart. A sector difference decides every lag coprime to three. Direct comparisons of payer identities decide the other required lags. At \(d\) all the paired outputs agree. The same test with the payer alone holds with \(d=C\).

1. Write \(S\) for the support of the initial state and \(U\) for the advance. Distinct certain outcomes of a fixed measurement have orthogonal supports. The effect for one outcome is identity on one support and zero on the other. Pulling back the witness at positions \(i,i+h\) by \(U^{-i}\) therefore gives \(S\perp U^h S\).
2. The first \(d\) translates are mutually orthogonal. Their direct sum requires at least \(d\) dimensions. Furthermore the \(d\) spaces \(U^j(S+U^d S)\), \(0\le j<d\), are mutually orthogonal by the same witnesses. Thus below \(2d\) dimensions, \(S\) is a line and \(U^d S=S\).
3. Suppose the advance belongs to a continuous unitary group \(U(t)\), with \(U=U(\delta)\) for some \(\delta>0\). Then \(U^d\) commutes with every \(U(t)\). The occupied density repeats at **every** elapsed time with period \(d\delta\). All nonconstant frequencies in its fixed readouts are integer multiples of \(2\pi/(d\delta)\). This conclusion concerns this preparation. Other preparations may reach extra levels.

The earlier [joint shift](MODULAR.md) on 504 or 495 labels can describe dispatches yet cannot predict these receipt readings with one fixed operation per credit. The distinction does not depend on choosing a logarithm branch.

### What changes with errors?

For a pure preparation let \(g_h=\langle\psi,U^h\psi\rangle\). If the two different reports at a witness are each predicted with probability at least \(1-\epsilon\), \(0\le\epsilon\le1/2\), then \(|g_h|\le 2\sqrt{\epsilon(1-\epsilon)}\). Split the inner product using the effect for the first report and its complement. Cauchy–Schwarz bounds the sum by \(\sqrt{pq}+\sqrt{(1-p)(1-q)}\) with \(p\ge1-\epsilon,q\le\epsilon\), largest at the two limits.

The Gram matrix of the first \(2d\) vectors has trace \(2d\). Sum squared entries, keeping the \(2d\) off-diagonal entries at lag \(d\) separate. Cauchy–Schwarz on the eigenvalues gives the dimension bound
\[
 D\ge \frac{2d}{1+|g_d|^2+8(d-1)\epsilon(1-\epsilon)}.
\]
At \(D=d\), \(1-|g_d|^2\le8(d-1)\epsilon(1-\epsilon)\). An observed sequence alone supplies no bound on a hypothetical quantum detector's error.

## 2a · Exact construction and what it costs

A classical cycle of \(C\) payer positions and the dial attain the bound. There is also a modular realization. Choose the [paper's supplied dial](../../../../../../../../../../paper/executable_observer_construction.tex) with reference \(\sigma_3=\mathrm{diag}(1,3,9)/13\) and increment \(\delta=2\pi/(3\log 3)\). In a Fourier basis for the \(C\) positions give the memory reference \(\rho\) weights proportional to \(3^{3a/C}\), \(0\le a<C\). The product reference
\[
 \sigma=\rho\otimes\sigma_3,\qquad
 \sigma^{i\delta}\ \sim\ S_C\otimes S_3
\]
implements the two cyclic shifts in their position bases, up to a common phase. Indeed the eigenphases are \(2\pi(3a+Ck)/(3C)\), for \(0\le k<3\). All \(3C\) residues occur. Read the corresponding letter in the learned word and the dial position. A dispatch with \(c_j\) receipts advances by \(c_j\) applications. This representation preserves the full turns counted by each observer. The [incompatible common dating](WINDING.md) therefore persists.

There is a separate cost to using this precise increment. In a minimal realization the orbit is an orthonormal cycle with one possible overall phase on return. The unitary has \(d\) distinct equally spaced eigenphases. Adjacent phases force a ratio of eigenvalues of any implementing reference equal to
\[
 3^{1/C+3m},\qquad m\in\mathbb Z .
\]
This excludes any reference with a rational spectrum, including a direct histogram of a finite uniformly weighted preparation in the energy basis. Raising the ratio to \(C\) would give a power of three whose exponent is one modulo \(C\), impossible for a rational base. This does not exclude irrational spectra obtained by a further operation. It identifies exactly where a reference was supplied.

## 2a · What would a second frequency add?

The [two-frequency theorem](../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean) uses two phases of a common elapsed time with irrational frequency ratio. The dimension threshold for allowing such a pair in this model is sharp. The following control exactly doubles the dimension and leaves every payer and sector report unchanged.

As a design choice, give a separate two-level register weights \(1:r\), where \(r\) is the ratio of appearances to omissions of the second most frequent payer. Count one opportunity per payment from the regular payer over the learned cycle. The measured counts give \(r=20\) at 197 and \(52/3\) at 774. Use a product reference and prepare the equal superposition of the two new energy levels. The original dial supplies a line at \(\log 3\) and the additional probe a line at \(\log r\). Their ratio is irrational since a positive power of \(r\) cannot be a power of three. An off-diagonal comparison of adjacent dial levels isolates its line.

After \(d\) credits the original preparation returns exactly. Testing the extra register against its initial superposition instead predicts
\[
 \cos^2(\pi C\log r/\log 3)
 =\begin{cases}
 0.402304\ldots & (197),\\
 0.854223\ldots & (774).
 \end{cases}
\]
The register, its coupling to the counts, coherence and readout are supplied. No native observation of those probabilities or of a common elapsed-time distribution is claimed.

### A recorded difference at the return

There is real information beyond the payer and sector. Compare the incoming five-bit tags a full \(d\) receipts apart. They differ in 497 pairs at 197 and 490 at 774, under either priority. In the later member of **every** pair all five bits are set. Once the incoming records have stabilized on that value, the difference vanishes.

Even a single bit saying whether a full tag has ever arrived since registration changes exactly once on this window. A pair straddles the change at every lag from 1 through 2,619. The same orthogonality argument would require at least 2,620 dimensions to encode that entire transient autonomously. A one-bit memory updated by the incoming payments suffices in the actual open system. That observation separates a change in delivered information from a second recurring phase.

Run `python -IBS credits.py` for the payer forecasts, lag witnesses, reference residues, tag control and proposed readout probabilities.
