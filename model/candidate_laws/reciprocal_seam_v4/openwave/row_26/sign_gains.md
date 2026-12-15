# Keeping the initial GH sign

**2a · Observer comparison.** Suppose G and H record [the initial exchange parity](source_sign.md) at cut 1 and disclose it after the nine holders report the terminal marker position at cut 12. The sign instrument resolves only the two exchange sectors and preserves the specified uniform colour distribution within each sector. Does the extra information from this fixed sign supply a common ruler across preparations?

Each panel gives a positive definite metric at the reference launch. No pair has the same first response to the source after fixed changes of frame, even allowing independent drift in isotropic units and smooth local rescaling or reversal of the source dial. The same test separates these four responses from [the eight position and small-separation label responses](matched_gains.md).

| Marker | Initial GH flux | Trace of the fractional metric change | Smaller gap / total span |
|---|---:|---:|---:|
| 4 | 0 | (8.603, 8.604) | (.13763, .13800) |
| 4 | 6 | (8.435, 8.436) | (.2510, .2515) |
| 5 | 0 | (9.014, 9.016) | (.2983, .2990) |
| 5 | 3 | (8.914, 8.916) | (.2445, .2451) |

## A calculation from terminal probabilities

Write \(P\) for one terminal probability, \(t=s-1/3\), and \(p=1/3+2t\) for the initial odd probability. Keep the two conditional preparations fixed. The even and odd terminal probabilities \(E,O\) obey \(P=(1-p)E+pO\). At the reference, \(O=P+\dot P/3\) and \(E=P-\dot P/6\) where a dot differentiates in \(t\). The posterior odd probability is

\[
 f=pO/P=p+p(1-p)u/2,\qquad u=\dot P/P .
\]

For spatial launch differential \(a=du\), the extra information given by the sign is
\[
 g=\sum P\,\frac{df\,df^T}{f(1-f)}=\sum w aa^T,
 \qquad w=\frac{p(1-p)P^3}{4EO}.
\]
Since \(\dot a=-2ua\) and \(\dot w/w=3+3u\) at the reference, \(\dot g-3g=-\sum u w aa^T\). A fixed overall normalization leaves the table unchanged. Dividing by the varying \(p(1-p)/4\) subtracts nine from the trace and leaves the gap ratio unchanged.

The [interval calculation](sign_gains.py) checks positivity of the reconstructed conditional probabilities. It brackets all three generalized eigenvalues of \((\dot g-3g,g)\) by opposite determinant signs. An affine transformation of the three eigenvalues preserves the last column. All twelve enclosures are disjoint. The closest pair has the small-separation reader below .13760 and this sign reader above .13763.

The [independent check](test_sign_gains.py) computes the same metric as \((1-p)g_E+p g_O-g_P\), the difference between the Fisher information with the sign revealed and hidden. Setting \(O=E\) removes the entire signal. Both comparisons use [the same fourteen-setting data](source_metric.json), including the calibration of parity from the two source settings. The [bounds](sign_gains.json) allow simultaneous absolute errors of 2 × 10⁻¹⁰ per terminal probability and 10⁻⁸ per squared launch norm. They require the specified affine mixture and sign-preserving readout. They make no claim about precision achieved by finite sampling.

**2b · Scope.** The responses distinguish the observer questions and preparations. An anisotropic instrument response that changes with the source can still alter the result. Ordinary spatial geometry and its physical calibration remain separate premises.
