# A signed source changes D's second pulse

**D can read the signed exchange response of three other holders from two echoes.** At fixed launch, clock and detector, opposite sources shift the delay of the returning colour signal by \(5/3\) of D's continuing writes. The earliest echo and the integrated delayed contrast agree. This tests a material transmission on the same contacts. Inferring a change in the geometry of light still requires a comparison with an independent probe.

[Source record](../../openwave/row_26/signed_reply.json) · [Probe records](beam_probe_rates.json) · [Calculation](beam_probe.py) · [Results](beam_probe.json) · [Independent effect identities](test_beam_probe.py) · [Finite elimination](BeamProbe.lean)

## 2a · An independent source measurement

Use [these nine holders](ruler_source.json), release **20261203-electric-seams-v1**, seed 2026120202, run **level202-r3000**, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The archive supplies the contacts. The rates are exact simulated follow-ups. Reuse the equal-charge exterior and [sequence of appointments](../../openwave/row_27/live_tags.md). D, G, H and I are 1549354381, 1549354373, 1549354375 and 1549354418. Count local continuing writes including waits from the agreed release just before DG. Repeat DG, GH, GI with BC, CD with BF, DE with AB. Keep the preparation, timetable, bases and detector fixed across the independent source and probe copies. The planned replacements differ between the two tests.

At mark two, immediately after GH, record the excess odd probabilities \(u,v,w\) over \(1/3\) on GH, GI, HI. Each needs just the proportion of equal names in a randomly chosen [common basis](../../openwave/row_26/relay_entropy.md) on separate copies. For a fourth comparison use [H's two match rates](../../openwave/row_26/signed_reply.md). H compares names at two and seven, replacing its colour after the first reading. Return a fresh uniform D before the next DG. Keep I untouched for \(m\) and replace I by a uniform colour before GI for \(r\). Then with \(X,Y\) the GH, GI swaps,

\[
 \chi=-i\langle [X,Y]\rangle/4=-8(m-r)-w/2.
\]

This is the derivative of GH odd per radian of the GI odd phase. The exchange action derivative is \(\pi\chi/2\). The registered turns suffice to measure it. No pulse at D or geometric survey enters that estimate.

Use the [hidden product lotteries](../../openwave/row_26/temporal_edge.md). Prepare GI with odd rate \(p_*\) two times in three, otherwise HI with odd rate \(2/3-p_*\), and discard the choice. Use uniform independent spectators. With \(p_*=5/24,11/24\) the three excesses at two vanish, yet \(m=65/192,63/192\) and \(r=1/3\). The signed sources are \(-1/24,+1/24\).

## 2a · D sends the second pulse

On fresh matched copies leave H and I alone. At five D privately chooses a tag or a uniform blank. Sample the reference ray uniformly among the twelve rays of the four common bases. At each later DG supply a fresh uniform D before the turn. Let \(D_j\) be the difference of D's match rates between tag and blank, with every trial retained. Read at a chosen stop using the original reference ray. The first stop at six measures the retained signal. Read H at seven on separate copies. These are comparisons with the same labelled pulse. No route through C or E can re-enter G since D is replaced before its next DG.

| Source | H at 7 | D at 11 | D at 16 | Delay from D5 in D writes |
| --- | ---: | ---: | ---: | ---: |
| Hidden − | 5/32 | 3/64 | 29/512 | 181/6 |
| Hidden + | 17/96 | 7/192 | 89/1536 | 191/6 |
| Either, replace I at two | 1/6 | 1/24 | 11/192 | 31 |
| Ordinary GH odd 1/6 | 5/32 | 17/384 | 167/3072 | 31 − 5/384 |
| Ordinary GH odd 1/2 | 17/96 | 5/128 | 185/3072 | 31 + 5/384 |

The ordinary controls match both \(m\) and the first H transmission, yet have \(\chi=0\). On **any** triple at two, set \(b=u+2v-w\). The turns give

\[
 D_6=1/3,\quad D_{11}=1/24-b/32-\chi/8,\quad
 D_{16}=11/192+9b/256+\chi/64.
\]
Thus **\(\chi=5/6-9D_{11}-8D_{16}\)**. With a common positive reporting gain divide the returned contrasts by three times the observed prompt contrast. This works even if that gain changes between source settings. Changes of gain with the stop still need control. Neither delayed reading alone suffices for arbitrary sources, since \(b\) and \(\chi\) vary independently near the uniform launch. The [first four delayed rows](beam_probe.json) in \(u,v,w,\chi\) have determinant \(-25/8388608\). D can reconstruct all four comparisons and predict the later returns.

An absolute error at most \(\epsilon\) on each calibrated contrast costs at most \(17\epsilon\) on D's estimate of \(\chi\). H's error is at most \(16e+f/2\) for errors \(e\) on the matches and \(f\) on HI odd. Include calibration, replacement and frame errors separately. No finite trial count is assumed.

## Why the complete delay is fixed

Let \(a_n=D_{6+5n}\) for \(n=1,2,\ldots\). The elapsed count from D's send is \(1+5n\). Exclude the prompt contrast. The exact moments are

\[
 \sum a_n=1/3,\qquad
 \sum n a_n=2+(u-10v+19w)/96+4\chi/3 .
\]
Consequently the negative phase slope at zero of \(\sum a_n e^{-i\omega(1+5n)}\) is

\[
 L=31+5(u-10v+19w)/32+20\chi .
\]

The same delay follows from four readings. Subtract the blank row at each stop. The weights on these differences at 11, 16, 21, 26 are \((-948,-950,-112,512)/5\) and the intercept is 31. Their absolute sum is 504.4. This gives an independent error bound without estimating a late tail.

* **Source basis.** The common electric phase cancels. Conjugate by \((I+iS)/(1+i)\) at each swap \(S\). The tag second moment is \((I+S)/12\). All pulled-back effects are combinations of permutations on G,H,I, since tracing a wire closes loops of weight three. The Collider calculation tests the identity, three swaps and real and imaginary three-cycles divided by 27. Their trace pairings determine each such effect. A swap column changes its own centred odd reading by \(-4/9\) and the other two by zero. The imaginary column \(i[X,Y]/54\) has \(\chi=-2/9\). The symmetric column adds no new component. The independent matrix checks pull back the matched effects using all twelve rays. A single fixed ray fails the arbitrary-input check.
* **All later stops.** After tracing D, G,H,I and one ray contraction index require at most \(4!\) permutation coefficients. Between successive returns the same linear map acts on these coefficients. The [receipt](beam_probe_rates.json) gives 32 delayed outputs per column. The degree-eight recurrence with coefficients \(256,-480,432,-264,135,-81,42,-24,8\), newest first, has 24 consecutive zero residuals on every column. Cayley–Hamilton on the transfer map keeps them zero. The infinity norm of the recurrence companion to power 24 is below .359, so the series and derivative converge at one. The [recorded numerators](beam_probe.json) for \(\sum a_n z^{n-1}\) are obtained by multiplying by this polynomial in ascending powers. Value and derivative at one give the two moments. Lean checks the algebraic elimination from those moments and the four rows.

## 2b · What changes for D?

The sign controls change a temporal comparison on a single receiver's clock with a fresh independent message. H and D agree on the same earlier source derivative. The first tested return is still at eleven. The signed contrasts measure a transfer response, with no assumption that they are arrival probabilities. The fixed contacts and colour memory already explain this shift. The result supplies neither an optical travel time nor an area response. A test of shared geometry would need a second independently calibrated propagation law on those same contacts and source trials. The [six cones](beam_link.md) use another preparation and a different clock.

## 2a and 2b · Does a charge move on the shared VH link?

The [charged tree through X](compass_source.json) includes H and V (1549354372). G and I lie outside it. With only H in common the two signs give identical readings on the isolated X apparatus. Tracing out G and I leaves H uniform. This remains true for any operations on X alone with the same local preparation.

Open the smallest connected path using GI, GH and VH. Prepare the same three-colour input as at source mark two and a vacancy at V. Hold the exterior fixed with one positive charge unit each at G,H,I and zero at V. The three initial electric readings vanish. This is a separate release on the enrolled path. The priority ranks are 9, 11 and 35. Repeat GI, GH, VH twice. H and V compare their charges after the first or second VH on fresh copies. For the later comparison leave the first result unread. Retain the outcomes with two charges. The [full sector calculation](beam_probe_contact.json) gives the following probabilities.

| Answer | Negative sign | Blank | Positive sign |
| --- | ---: | ---: | ---: |
| V occupied, first VH | .499996271665 | .499996271665 | .499996271665 |
| V occupied, second VH | .872019077143 | .872472808260 | .872926539376 |
| Both occupied, second VH | .249996271679 | .249996271679 | .249996271679 |

The VH electric square agrees with V presence on each outcome. The two signs separate by .000907462233, resolvable at absolute error below .000453 per probability. A count of the scheduled contacts is insufficient to distinguish them.

**Independent calculation.** Let \(g=\pi/4,\ e=1/108\) and
\[
 \begin{pmatrix}a&t\\t&b\end{pmatrix}
 = \exp[-i\begin{pmatrix}g&-g\\-g&g+e\end{pmatrix}].
\]
The first VH transfers with probability \(|t|^2\). The two-charge answer requires this transfer followed by a second one from G to H. It has probability \(|t|^4\). For a charge at V alone, compare the late transfer \(taU\) with the early transfer \(tba\exp(-2ie)I\). Here \(U=(I+iX)/(1+i)\). After early transfer the empty H requires the stay amplitude \(a\) at GH. The occupied V pays the additional VH electric cost on both intervening visits. The common colour history before the second GH has turns GI, GH, GI, with GH odd \(s=1/3+3\chi/4\) on the hidden family. Thus
\[
 P(V\text{ alone})=|t|^2\left[|a|^2+|ab|^2+
 2\operatorname{Re}\left(|a|^2\bar b\,e^{2ie}(1-(1+i)s)\right)\right].
\]
The [matrix tests](test_beam_probe_contact.py) verify the colour history and all six stops. Reading the first VH on the late trial destroys the interference. The control setting the electric price to zero leaves transfer but also removes the sign difference.

**One projection in two frames.** On the single-charge answers the mean position shifts by \(.00120994363(x_V-x_H)\) from the negative to positive source. This comparison borrows the [station positions of the two X surveys](compass_forecast.json) unchanged. The computed vectors at P and T agree within \(5\,10^{-10}\) after the registered rotation. This is numerical agreement conditional on the supplied frames. The survey's squared-length allowance is .00012 on this link. The observation is of charge at the two ends. No individual colour has been tracked, and no change of the length of the link is needed. The rest of X is held throughout the four-holder experiment.

From the repository root run the following commands.

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
python -B ../large-defect-collider/science/paired_space/beam_probe_rates.py --rer . --verify
python -B ../large-defect-collider/science/paired_space/beam_probe_contact.py --rer . --verify
python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.beam_probe | cmp - "$k/beam_probe.json"
python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$k"/test_beam_probe*.py
(cd Lean && lake env lean -DwarningAsError=true "../$k/BeamProbe.lean")
~~~
