# Can the same source change a separately read waiting phase?

**2a · Probe and source.** A booked phase scan separates a change in the overlap of two returning paths from a change in their electric phase. The overlap predicts a separate [first arrival](beam_rate.md) on the held preparations. On the matched source the phase stays fixed even when the trial weights on the three colour sectors are independently changed.

**2b · Clock comparison.** V, H and G can compare the quadratures of their recorded returns. A control that changes the price of waiting on GH is resolved. Identifying that price with proper time would require an independent frequency standard and a link between its evolution and this electric phase. Neither this identification nor an area response follows from arriving earlier. No substrate persistence test is made.

[Return counts](beam_geometry_fringes.json) · [Inference](beam_geometry.py) · [Result](beam_geometry.json) · [Independent two-path expansion](test_beam_geometry.py)

## Same preparation, separate copies

Use the [four holders](beam_field.md) in **20261203-electric-seams-v1**, level202-r3000, seed 2026120202. Manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The archive supplies the contacts. Every scan below is a simulated follow-up. Start V (1549354372) empty. G, H, I (1549354373, 1549354375, 1549354418) each have a colour of unit positive charge. Internal link readings start at zero, exterior held fixed. As in the [passage trial](beam_rate.md), transfer the GHI preparation alone. This excludes any continuing interaction with its previous exterior. Compare the [parity groups](../../openwave/row_26/blank_capacity.md), the unprobed [held variations](../../openwave/row_26/matched_sources.md) and separately supplied uniform symmetric, mixed and alternating launches S, M, A.

Repeat GI, GH, VH. Use each observer's continuing writes, including waits, from the agreed release. The numbers below index these records under the supplied appointment schedule. The pulse at the opening is a supplied operation with no intervening free contact.

| Link | Near observer | Require vacancy | Opening contact | Count near vacancy |
| --- | --- | ---: | ---: | ---: |
| VH | V | 0 | 3 | 6 |
| GH | H | 3 | 5 | 8 |
| GI | G | 5 | 7 | 10 |
| Immediate VH | V | 0 | 3 | next VH without intervening contacts |

At the required mark only the unique earliest outward path qualifies. Count rejected launches as misses. Immediately after the opening apply port zero with angle \(j\pi/2\) at the near end. It multiplies one colour by \(i^j\) and leaves the vacancy unchanged. Make no intermediate inspection of the paths. Use fresh launches for each setting. Record the four joint frequencies \(p_j\) and the single VH transfer probability \(p\) on its own copies. Form
\[
 Z=(p_0-p_2+i(p_3-p_1))/4,\qquad
 R=Z_{VH} Z_{GI}/(p Z_{GH} Z_0)
\]
where \(Z_0\) denotes the immediate calibration. This requires stable pulse phases across observers and settings. Positive common gain within a scan preserves its argument.

## Two returning paths

Use the [one-contact derivation](beam_probe.md). After removing common phases the contact matrix with the vacancy near or far is
\[
 \begin{pmatrix}a&t\\t&b\end{pmatrix}
 =\exp\left[-i\begin{pmatrix}g&-g\\-g&g+e\end{pmatrix}\right],
 \qquad g=\pi/4,\quad e=1/108,\quad p=|t|^2.
\]
Put \(d=\bar b\exp(-ie)\). The idle link cost per unit flux square is \(e_k=e\) in the native experiment. Write \(\zeta_k=\exp(-2ie_k)\). Two waits intervene. Every other edge occurs only once between openings and returns. The vacancy must stay twice or cross twice, since an excursion onto another edge could not get back.

For swaps \(X=GH,Y=GI\) put \(A=(I+iX)/(1+i),B=(I+iY)/(1+i), W=BAB\). Before the alternatives separate, the first three occupied-pair contacts are GI, GH, GI with the last GI occurring after the first VH visit. For VH this last GI commutes past the scan on V and acts the same on both returning alternatives since G and I remain occupied. For the other two trials G and I interact before opening GH. Contract the staying arm against the crossing arm. The occupied turns after W give the following overlaps in the original colour order
\[
 (f_{VH},f_{GH},f_{GI})
 =\left\langle W^\dagger
 \big(A^\dagger,\ B^\dagger A,\ A^\dagger B A\big)W\right\rangle .
\]
Here the displayed conjugation acts on each entry. In the cross term the single scanned projector has weight \(1/3\) by common colour rotation invariance, so the pulse contributes \((2+i^j)/3\). The individual arm norms are unaffected since all surviving turns are unitary up to scalars. In the table \(q\) is the prefix probability, \(L,H'\) are the two further squared stay factors and \(K\) is their relative amplitude including the colour overlap.

| Return | \(q\) | \(L\) | \(H'\) | \(K\) |
| --- | ---: | ---: | ---: | --- |
| Immediate | 1 | 1 | 1 | 1 |
| VH | 1 | 1 | \(1-p\) | \(a f_{VH}\zeta_{VH}\) |
| GH | \(p\) | \(1-p\) | \(1-p\) | \(a d f_{GH}\zeta_{GH}\) |
| GI | \(p^2\) | \(1-p\) | 1 | \(d f_{GI}\zeta_{GI}\) |

Thus
\[
 3Z_0=\bar a^2t^2,\quad
 p_j=q\left((1-p)^2L+p^2 H'+2\Re(Z_0 K(2+i^j))\right),
 \qquad Z=qZ_0 K .
\]
On any central mixture of S, M, A write \(r=\langle A\rangle\) and \(c=(1+\langle XY\rangle)/2\). Cyclicity gives \(f=(\bar r,c,r)\). Hence
\[
 R=\frac{|r|^2}{c}\exp[-2i(e_{VH}+e_{GI}-e_{GH})].
\]
The two active stay phases cancel. The three pairs \((r,c)\) are \((1,1),((1-i)/2,1/4),(-i,1)\). Thus every mixture has positive \(c\) and nonzero \(r\), so the argument survives arbitrary reweighting. This cancellation assumes matched active contact matrices and a common pulse calibration, and tests the stated combination modulo \(2\pi\). A compensating pair of local changes could escape it.

On switch excess \(z\) above \(4/9\), the [branch calculation](../../openwave/row_26/blank_capacity.md) gives weights
\[
 (10/27-2z/3,\ 16/27+4z/3,\ 1/27-2z/3).
\]
All probabilities for a fixed instrument on one transferred triple are the same weighted sum of its three sector probabilities. This holds even for adaptive protocols with source-independent auxiliaries by linearity of each joint effect. On any common sector the conditional launch is identical. A sector absent on one arm cannot be matched there. Separate S, M, A trials are auxiliary preparations. The result imposes no such restriction on additional accessible exterior records. For this line of launches \(r=(2-i)/3\), \(c=5/9-z\). The selected and remaining groups have \(z=1/18,-1/9\), so the exact moduli are \(10/9,5/6\), both with phase \(-1/54\).

## Measurements that can fail

* Selected and remaining phases were \(-.01852684\pm.00031374\) and \(-.01851546\pm.00027980\) radians. S, M, A separately agree with the same phase. On the matched line, holding active contacts fixed, minus half the change in argument of \(Z_k/Z_0\) isolates each idle cost change modulo \(\pi\). These estimates in VH, GH, GI order are \(-.00000089\pm.00004918,-.00000478\pm.00013577,+.00000181\pm.00014577\). In changed-generator controls adding \(\pm1/216\) only to the inactive GH price the GH spread was \(+.00926176\pm.00013916\), with both neighbours consistent with zero.
* From S alone and the native common-price premise, minus half the argument gives \(e=.00926017\pm.00010243\) on the small positive branch. The resulting active transfer prediction \(g^2\sin^2(s)/s^2\), \(s^2=g^2+e^2/4\), lies between .49999618 and .49999636 against .49999611 ± .00000201 on the blank. The sinc factor decreases across this interval, so the two endpoints suffice. This prediction has weak price sensitivity near zero. The signed idle control above checks the phase sensitivity directly.
* From GH alone \(c=|Z_{GH}/Z_0|/[p(1-p)]\). Combine the two inferred switch excesses with the [separate G passage slope](beam_rate.json) of about −3.00073 writes per unit excess. The held GHI-only change is predicted as \(-.00380231\pm.0004640\) writes against −.00380145. The BFA-only control predicts \(+.00000529\pm.0004640\) against zero. The other two held signs are in the [result](beam_geometry.json). This is a cross-check on pre-existing targets.
* Centrality matters. The [signed launches](beam_probe.md) with \(\chi=\pm1/24\) agree on all initial pair readings but give ideal arguments +.04784255 and −.08330310 at unchanged price. Divide \(R\) by \(f_{VH}f_{GI}/f_{GH}\) for nonzero overlaps. The signed comparison from [H's two matches](../../openwave/row_26/signed_reply.json), or D's separate delayed contrasts, fixes the missing sign. Multiplying the swap matrices gives the linear forms in the function **colour**, checked as operator identities in the test. With exact signed inputs the corrected arguments are −.01851734 and −.01852143. Uncertainty in new signed inputs would have to propagate through that division.

Each of 440 probabilities uses \(2^{42}\) independent simulated attempts, drawn as a binomial count after rounding to thirteen decimals. With \(\epsilon=.0000020000001\) a union bound gives failure below \(5\,10^{-13}\). The complex error per coefficient is at most \(\epsilon/\sqrt2\). Sum \(\arcsin(\epsilon/(\sqrt2 |Z|))\) across the measured coefficients for each argument. The modulus ratios use endpoint bounds. The receipt conditions on the stated preparation, ideal pulse and independent passage calibration. The expansion test reproduces all 440 ideal entries to \(7\,10^{-14}\).

The next distinguishing comparison is an independent frequency reference on the same waits or a pair of timed paths for which a shared lapse predicts both records with the measured colour factors removed. The native test excludes a shift of this electric phase as the explanation of the arrival change on this launch. It does not identify a geometric lapse or exclude other geometrical readers.

## Replay from reverse-engineering-reality

~~~sh
.venv/bin/python -B ../large-defect-collider/science/paired_space/beam_geometry_fringes.py --rer . --verify
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m "$m.beam_geometry" | cmp - "$k/beam_geometry.json"
.venv/bin/python -B -m pytest -q -p no:cacheprovider "$k/test_beam_geometry.py"
~~~
