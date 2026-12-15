# One reference test of an independently shared area reading

**Three answers suffice for the source.** GHI and the other six observers can independently obtain the same answer on every copy, even without agreeing on the three colour names. The same construction works at BFA. If the two sides also have independent, perfectly agreeing local measurements of the physical area corrected for volume, just two conditional differences on the reference decide the full entropy slope at that cut.

[Shared readings](common_area.json) · [Calculation](common_area.py) · [All 42 columns and binary bound](test_common_area.py) · [Two independent drives](two_units.md) · [Contrasts and variance in Lean](CommonArea.lean) · [Geometric implication](RimShift.lean)

## 2a · The observation

Use the [same nine observers](nested_screen.md) at the blank after a complete five-write sweep, waits included. This is a simulated terminal comparison on Level 202, radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. No side reads the other during the measurement. Each group needs a supplied **joint** measurement of the sum of the transpositions within its own group. Separate measurements of individual, noncommuting swaps do not implement that instrument.

The two sums act identically on the whole singlet support. Both preserve it. The code checks this on a basis, then checks \(J^3=9J\) for the common restriction. Consequently the two spectral answers agree, including on coherent mixtures of sectors. The ranks within the singlet space are 5, 32, 5. The uniform local blank has different probabilities, shown below.

| Shared answer J | Sector | Blank probability | Required conditional mean above the last group, in nats |
|---|---|---:|---:|
| +3 | Symmetric | 10/27 | \(\ln2+3\ln3/10=1.022731\) |
| 0 | Mixed | 16/27 | \((\ln2)/2+3\ln3/8=.758553\) |
| −3 | Alternating | 1/27 | 0 |

**How to use the table.** First test agreement of the two proposed survey readings on the blank. On other copies, one side records the proposed survey and the other records J. Sort by J and compare conditional means. This avoids resolving differences near .0001 between nearby preparations. The two differences are of order one. The table presumes independently fixed units, a common register, an entropy-neutral volume correction and measurements on opposite sides of this cut. Coverage of the physical boundary, locality of each readout, and a common geometric calibration have yet to be established.

## 2b · Why these means are necessary and sufficient

Let B be a scalar reading whose mean derivative is the independently measured \(\eta(dA-H\,dV)\), where H is the area change per unit volume on the [rim control](two_units.md). Hold its calibration fixed. A differentiable fit to frequencies can use the linear score from its differential at the blank, if that score itself satisfies the stated agreement assumptions. Require fixed local instruments with finite answers, one copy at a time, no communication until recording, no shared auxiliaries or random settings, and no discarded outcomes. Perfect agreement is a strong condition. Ordinary consensus after communication need not satisfy it.

1. A mismatch has a positive measurement effect. Its zero expectation on the [faithful reference](nested_screen.py) makes it zero throughout the singlet support. In each [sector](singlet_modes.md) consider arbitrary product vectors of the two multiplicity spaces, tensored with the fixed maximally entangled pair of dimensions \(d=10,8,1\) respectively. The local answer law cannot depend on the opposite multiplicity and must equal the other group's law. Varying the two independently makes it constant. Polarization removes the local multiplicity dependence. Different sectors have orthogonal exterior representations. Thus **every** such common mean is \(s p_s+m p_m+a p_a\) on every singlet preparation.
2. For the [two drives at this end](two_units.md), divide the derivatives by \(1/6000\). The required equations are
\[
 (5s-4m-a)/3=\ln 2,\qquad(-20s+40m-20a)/9=\ln 3 .
\]
Their solution gives precisely the two differences in the table. Conversely those means recover \(dZ\) for **every** singlet tangent at the uniform triple. The [class entropy identity](ClassArea.lean) then gives \(dS_{\rm logical}+d\langle B\rangle=0\). If B has the stated physical calibration, this establishes fixed-volume stationarity on the identified directions. The Lean calculation checks the linear equations and variance. The measurement assumptions and the sector argument above are separate.
3. Conditional variance is nonnegative. For \(x=s-a,\ y=m-a\) the blank variance is at least
\[
 [160(x-y)^2+10x^2+16y^2]/729=.0422943841\ldots \ \mathrm{nats}^2 .
\]
Assigning the table's scores to J attains this minimum **as an entropy measurement**. Assigning those scores to define physical area would build in the desired response.

A simpler supplied detector has both sides count the three names in one frame. The outside infers inside counts by subtraction from three of each. For all equal, one equal pair, or all different, use \(2\ln2,\ (2/3)\ln2+(\ln3)/2,\ 0\). The tests give the same conditional means and larger blank variance .209409. This is a comparison of aligned names.

## When the two surveys agree only within errors

Let \(\delta\) bound the **mean absolute difference** between their scores on the blank. Use all paired readings, including any assigned score for a failed survey. Tag the inside score by the outside sector on fresh copies. Each of its four predicted derivatives then carries at most \(.66\delta\) additional error from imperfect agreement.

To see this, compress the fixed inside score to the singlets. In each sector it acts on the inside multiplicity alone. The symmetric and alternating multiplicities are one. In the mixed sector let its two eigenvalues be \(l,h\), each repeated 16 times. Since the blank triple is uniform, the conditional mean there is exactly \((l+h)/2\). The trace norm lost on replacing the score by its three conditional means is \(16|l-h|\). For each outside multiplicity vector the other side has the same mean f on both inside eigenvectors. Its two expected absolute disagreements sum to at least \(|l-f|+|h-f|\ge |l-h|\). Sum over an exterior basis. The blank lower bound \(I/252\) implies \(16|l-h|\le252\delta\). Each actual drive has operator norm below \(2(.055)/42\), giving the stated error.

If the two **differences** in the table agree to within b nats each, the total error on either local drive is therefore at most
\[
 .66\delta+\frac{20b}{3\cdot6000}.
\]
The other end's two drives cost at most \(.66\delta\) here. Include errors in the physical calibration separately. For example \(\delta\le10^{-5}\) and \(b\le.01\) give an error below .000018 nats, smaller than both positive targets. These are required tolerances, with no measured physical precision implied.

## Can the same two slopes fit into one shared bit?

For a binary answer, fix multiplicity vectors as above. With local yes effects M and N on the paired factors, the disagreement probability is
\[
 \mathrm{tr}[M(I-N^T)+(I-M)N^T]/d .
\]
Zero forces the two positive trace terms to vanish. Their products vanish too, so \(M=N^T\) is a projection. Thus the three yes probabilities are \(i/10,j/8,k\) with integer ranks. There are 198 choices. For responses u,v on the left of the two equations, even the best common gain has maximum error at least
\[
 |v\ln2-u\ln3|/(|u|+|v|)
\]
when the denominator is positive. Two zero responses also fail. Exact rational log enclosures check every case. The best ranks include (5,3,0) with gain \(9\ln6/8\). The least worst error per actual drive is \(\ln(32/27)/48000=3.53956\times10^{-6}\) nats. Three answers are minimal in this class.

For blank disagreement probability \(e<1/5040\), subtract at most \(.66 |g|e\) from this error floor for a bounded payoff gap g. Indeed the blank exceeds \(I/252\) on the support. The mismatch on every product of multiplicity vectors is at most \(252e<1/(2d)\). Diagonalizing M bounds the mismatch below by \(\sum_i\min(\lambda_i,1-\lambda_i)/d\) for its eigenvalues. The nearest rank is unique and constant by continuity. Diagonalize the inside yes effect compressed to each multiplicity space after tracing out the paired factor with normalized trace. Sum the probability errors over that basis and a complete exterior multiplicity basis. Their sum, the trace norm of the difference from the rank prediction, is bounded by the trace of the mismatch effect on the support, at most \(252e\). Each of the four source derivatives has operator norm below \(2(.055)/42\). Multiplying gives the bound.

**Control.** With an additional shared random number the sides could threshold the sector score against that number and agree on a single bit with the correct mean after rescaling. The minimum does not cover such an instrument, multiple copies per answer, crossing interactions during the survey or later agreement of averages.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.common_area` from the repository root.
