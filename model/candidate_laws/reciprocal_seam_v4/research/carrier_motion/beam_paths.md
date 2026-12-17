# A charge pulse measures three face areas

[Spacetime paper, Proposition N.110](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=304)

**2b · What observers can agree on.** Four links, two stops and a matched hold suffice on the native stopped release. The signed electric means recover the three incident face areas of GHI in units of the square of the field step. With exchange occurring during the first field step, a fifth link separates the unknown transfer history from the areas. The latter protocol uses a supplied joint action. Independent gains and offsets at the receivers cancel. Neither reconstruction needs a fitted source strength, a colour overlap or a magnetic kick. Additional magnetic pulses at the same release give a more precise check.

**2a · What changes with the source.** On the two [entropy groups](../../openwave/row_26/blank_capacity.md) the changing charge gives different ratios of endpoint transfer to integrated transfer under the joint action. P predicts that ratio at W and T. The reconstructed areas agree between groups. The charge therefore changes the received profile on fixed faces. No substrate persistence claim is made.

| Quantity | Selected | Remaining |
| --- | ---: | ---: |
| Native stopped release, sum from four links, step \(1/3\) | 18.99929 to 19.00071 | 18.99932 to 19.00068 |
| Joint release, sum from five links, same step | 18.99455 to 19.00546 | 18.99490 to 19.00511 |
| Joint release, sum from reversed pulses | 18.99997 to 19.00003 | 18.99997 to 19.00003 |
| Joint release, endpoint divided by integral, five links | 2.08207 to 2.08225 | 2.05139 to 2.05156 |
| Same ratio from P, W and T separately, each within .000006 | 2.0821602 | 2.0514722 |

The intervals allow an absolute \(10^{-9}\) error on each reported mean. This is a sensitivity calculation for the new follow-ups. The [raw records](beam_paths_returns.json) give simulated expectations. There is no finite sample claim for these means.

[Inversion](beam_paths.py) · [Results](beam_paths.json) · [Checked algebra](BeamPaths.lean) · [Independent calculations](test_beam_paths.py)

## The shortest check uses two earlier receivers

With electric units already calibrated the [previous eight-visit records](beam_parity.json) alone suffice. These are simulated follow-ups, separate from all new launches. Take A at 1549354394 port 10 and C at 1549365838 port 3. The incidence rows are the face differences \(6-0\) and \(14-4\). In the stopped experiment the signals are sharp conditional on the vacancy. Retain all records of each group at eight. Use only the reported bins, without the pilot table. Let \(r_i=h^2/A_i>0\).

* At A the first two writes, in millionths, are \((0,0),(0,10417),(6944,37809),(13889,65201)\). These identify V, H, G, I in that order. V gives no charge change, H reaches A only on its second write, and the G and I changes add one and two equal contributions on the first. The first two zero entries could merge for other weights. This check requires that the two bins with zero first write separate.
* At C the first write is zero for V and \(-55556\) millionths for every other vacancy. Each bin occurs in both groups. Matching the earlier selected and remaining counts at A gives 13,287,886,206,231 versus 11,822,437,644,611 H reports out of \(2^{46}\) each. The source changes their abundance.
* Write \(A_j(G-H)=A_j(G)-A_j(H)\), and likewise for other differences. Read \(r_6=A_1(G-H)\) and \(r_4=C_1(V-H)\). Put \(d=A_2(H-V)\) and \(e=A_2(G-H)\). Using the same face incidences as below, the direct field propagation gives
\[
 d=(r_0-3r_6)r_1+r_6r_4,\qquad e=3r_6-r_6(3r_1+40r_6)+r_0(r_1-2r_6).
\]
Hence
\[
 r_0=[3-40r_6-r_4-(e-d)/r_6]/2,\qquad
 r_1=(d-r_6r_4)/(r_0-3r_6).
\]
Allow half a millionth per reported bin. At step \(1/3\) the area sum lies between **18.99421 and 19.00672** in both groups, the blank and both small GHI variations. Occurrence counts establish that the bins are available. Their ratios do not enter the area. This conditional reading assumes sharp stopped fields with common weights in a group and known unit charge. Unknown detector gains motivate the independent test below.

## Same contacts, distinct histories

The archive supplies the live contacts and order. Use **20261203-electric-seams-v1**, level202-r3000, seed 2026120202, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. Use the [six rings](phase_chart.json) and [home names](compass_source.json) of the [joint passage](joint_passage.md). The present releases are simulated follow-ups at those addresses. The stock and the history are different from the moving positive on the nine-station tree.

Take [GHI and the vacancy at V](beam_field.md). Each of G, H and I has a colour carrying one positive unit and all internal link readings start at zero. Hold a lower at each of 1549354381, 1549354374 and 1549354419, each balanced by the corresponding source charge and two other held positives on the adjacent contacts. Each positive pays one outward unit on its link to the lower. These guards are supplied. Transfer only the three-colour input from the earlier source test. Its previous exterior no longer interacts. Use fresh copies for each observation and keep every outcome.

Release GI, GH, VH, GI, GH, VH, GI in priority order with no intervening reading. On the next GH opportunity compare releasing GH to holding while all other matter stays fixed.

* **Stopped.** Complete the native eighth visit before applying the inherited field rule to the resulting sharp electric changes. On the hold, keep the initial charge placement of the eighth opportunity. Compare the first two local field writes. The stop can dephase the outgoing vacancy since no matter moves thereafter.
* **Joint.** After seven visits attach the same independent coherent face fluctuations to each translated divergence sector. Each initial face quadrature has variance 9. Do not measure the seventh vacancy. Use [one interval of the split action](../../openwave/joint_field/ACTION.md) on GH, or the same interval with exchange off. Hold the charges thereafter. The interval of GH is now field write one. This construction supplies the coherent attachment and the split. It makes no assertion about eight simultaneous exchange and field steps.
* **Controls.** Read the vacancy after seven and retain every result. Separately change only the receiver gains, offsets and kick strengths. Two changed-shear controls multiply all areas by \(33/32\), or multiply only areas 4 and 6 by \(3/4\) and \(5/4\) respectively. These controls are outside the tested law.

On fresh copies each named observer compares its successive continuing writes from the agreed field release. Matching those writes across copies and observers is supplied. Each tap reads the oriented electric mean from the first named holder to the second. The trial-local names A, J, N denote 1549354394, 1549354417 and 1549354374. The face pairs below give the positive and negative entries of that tap's incidence row.

| Reading | PK | VH | AJ | HN | GH | GI | PV | XV | WZ | TX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Faces | 0,1 | 1,4 | 6,0 | 6,4 | 6,1 | 1,6 | 1,2 | 2,4 | 3,0 | 2,5 |
| Use | First four | First four | First four | First four | Direct transfer | Prediction | P | X | W | T |

## Four or five links with the kicks off

Let \(D(n)\) be the released minus held electric mean at local field write \(n\). Use the same nonzero gain and the same offset over the comparisons at a link. No gain match between links is needed. Denote the unit link vector on GH by \(m\), the link-by-face incidence by \(C\), and set
\[
 r_i=h^2/A_i,\quad K=C\operatorname{diag}(r_i)C^\top,\qquad
 r=r_1,\quad b=r_6/r .
\]
Use the incidences and the two-shear form of the field rule. The inversion does not take the face weights as input. Require fixed coefficients over each pair of tests and the few writes used. They can differ between source groups.

On GH let \(Q\) be the difference of the final and initial probabilities of a vacancy at H. This is the increment to the outward electric reading from G. In the joint first factor let \(J\) be the integral of that increment from zero to one in the action parameter. This parameter is internal to the operation. No observer reads an intermediate time. For stopped charge take \(J=Q\). The first shear changes the face mean by \(-h C^\top m J\), while the endpoint contributes \(mQ\) to the electric mean. The held steps are linear. Thus before detector gains
\[
 D(1)=mQ-KmJ,\qquad D(2)=(I-K)mQ-(2I-K)KmJ.
\]
These equations also hold for arbitrary common incoming correlations on a single active GH interval with the same action. They concern unconditional means.

Write \(s=Q/J\). At PK, VH, AJ, HN, GH call the ratios \(D(2)/D(1)\) respectively \(k,v,a,f,R\). In \(C^\top C\) the diagonal entries at 1 and 6 are 6 and 40, the mutual entry is −3, and their entries in columns 0 and 4 are \((-1,-1),(-2,-1)\). Put
\[
 U=2+s-(6+3b)r,\qquad V'=2+s-(3+40b)r .
\]
Multiplication gives
\[
 k=U-r_0(1-2b),\quad v=U-r_4(1-b),\quad
 a=V'-r_0(2-1/b),\quad f=V'-r_4(1-1/b).
\]
Consequently \(k+ba=v+bf=U+bV'\). The four ratios determine
\[
 b=(v-k)/(a-f),\qquad \ell=(k+ba)/(1+b),\qquad
 F=(6+6b+40b^2)/(1+b).
\]
Here \(\ell=2+s-Fr\) is the predicted ratio on GI. In the stopped protocol \(s=1\), so **\(r=(3-\ell)/F\)**. Only the first four links enter.

Under the split, GH sees the additional endpoint increment. Its ratio satisfies \(R(s-(1+b)r)=s-(1+b)r\ell\). Hence
\[
 c=(1+b)(R-\ell)/(R-1),\qquad
 r=(\ell-2)/(c-F),\qquad s=cr .
\]
In both cases \(r_4=(U-v)/(1-b)\), \(r_6=br\). Each inferred area per square step is \(1/r_i\). Require nonzero leading returns, all displayed divisions defined and positive inferred weights. The code rejects a divisor whose error interval contains zero. With no direct increment and unknown \(s\), these four ratios give only \(2+s-Fr\) on the scale direction. One can change \(r\), adjust \(s\) to keep \(\ell\) fixed and solve the first two equations for new \(r_0,r_4\) near this example. The fifth comparison removes exactly that ambiguity in this class.

**Prediction at GI.** On the selected group the five links give 3.3991338 to 3.3991735, against 3.3991533 to 3.3991541. On the remaining group the prediction is 3.3684473 to 3.3684841, against 3.3684653 to 3.3684662. The independent measurement uses none of the five links' gains.

## A separate area survey without using the transfer

On matched copies apply opposite magnetic kicks before the first field step. For the split, launch immediately before its electric factor. A kick on link \(e\) is a supplied electric phase that translates the face flux along the row of \(C\) for that link. With \([E_e,\Phi_f]=i\kappa C_{ef}\) the unitary \(\exp(i h E_e/\kappa)\) gives a kick of size \(h\). Each kick uses an inactive link, so it commutes with the GH electric and exchange factor even for coherent GH inputs. In particular the reversal leaves the matter transfer invariant. A phase on the exchanging GH itself would need a separate check.

Denote the positive minus negative electric means for kicks on GI, VH, WP by \(L,M,N\). Their input vectors are the face differences \(e_1-e_6,e_1-e_4,e_0-e_2\). For each vector \(u\), the first two response columns are proportional to \(y=C\operatorname{diag}(r_i)u\) and \((2I-K)y\). With the taps PV, XV, WZ, TX at P, X, W, T set
\[
 \alpha=-\frac{M_X(1)N_P(1)}{M_P(1)N_X(1)},\qquad
 \beta=\frac12\left(1+\frac{L_W(2)N_T(1)}{L_T(2)N_W(1)}\right).
\]
The two paths from 6 to 0 contribute twice. Thus \(\alpha=r_4/r,\ \beta=b\). Each gain and each pulse strength appears once above and once below. The independent timing ratios give
\[
 d=2-L_P(2)/L_P(1)=(6+3\beta)r+r_2,\qquad
 e=2-M_P(2)/M_P(1)=(6+\alpha)r+(1-\alpha)r_2.
\]
Therefore \(r=[e-(1-\alpha)d]/[7\alpha-3\beta(1-\alpha)]\). The determinant is \(109/32\) in the unmodified geometry. This reader uses no release-minus-hold response or hypothesis on \(J,Q\). The two controls give area sums 19.59375 and 22.5 to within .00004. The gain and offset control gives 19 to within .00003.

### Predicting a later return at W and T

For every remote tap the released minus held response is proportional to
\[
 D(n)\ \propto\ J L(n)+Q\sum_{i<n}L(i).
\]
Indeed the first magnetic increment points along the GI kick and the endpoint electric increment has the same effect at every subsequent shear as another such kick. The constant per tap cancels in the ratio of the first two nonzero returns. Thus for \(j_P=1,\ j_W=j_T=2\),
\[
 D(j+1)/D(j)-L(j+1)/L(j)=s.
\]
P's ratio and the local calibration predict the third electric comparison at W and T from the second. This is an algebraic check on jointly generated records. No third electric reading from the source is used to estimate \(s\) at P. On the selected arm W is predicted between .010713542 and .010713566 and reports .010713554, T between −.011976890 and −.011976867 and reports −.011976879. The remaining arm gives .011322431 and −.012655724. Normalizing \(D_W(2)/D_T(2)\) by the corresponding WP pulse ratio gives \(2b-1=-7/8\) on both arms. In the unequal-area control this becomes −.9.

Reading the vacancy after seven makes both joint profiles 2.7513066. The separate small GHI variations give 2.0716246 and 2.0713867. The first two unpulsed records alone separate even that smaller change. The stopped experiment fixes \(s=1\) while retaining a difference in transfer. A pulse response difference on its own would confound source history with propagation.

## Which clock and which area?

The [separate P clock](joint_bench.json) has its positive at 1549354378 beside a vacancy at 1549354425. The first is already one of the two held positives around 1549354381, the same lower that balances G. Both oriented darts of the clock edge occur in one traced face. Its row of \(C\) is zero. The isolated clock therefore factors from the release when the exterior contacts stay held, and its calibration transfers. This argument reuses the bench counts. It does not merge the earlier charge trajectory with the present history.

On the same passive modular reference and first branch as the [passage survey](joint_passage.md), the bridge gives .008426735 to .008429342 modular units per matched write with \(2.51\,10^{-7}\) allowed per clock frequency. If the shared action constant is 18 and the electric price is \(h/(2\kappa)\), its phase gives \(h\) between .3332812472 and .3333834779. The pulse survey then gives 18.99403 to 19.00575 for the area sum on either group. That conversion is separate from the inversion, which reads 9, 18 and 144 in square-step units. Any common rescaling of all physical areas and of the squared physical step remains invisible without a dimensional standard.

The independent port trace gives exactly three faces touching GHI, with 6, 12 and 96 darts, hence 1, 2 and 16 elementary area units. This checks which **surface** quantity these returns measure. The declared shear uses these fixed areas. In an alternative with a random shear correlated with the source on each shot, ratios of aggregate means need not return mean area. Its exact reversal response is independent of the common source for every compatible preparation. Any fixed conversion of the same sum therefore has zero difference. At matched proper volume this cannot give the [required selected minus remaining term](../../openwave/row_26/blank_capacity.md) \(\ln(3)/20\) in entropy units. This excludes that area identification under those hypotheses. It leaves the physical area of a reconstructed three-dimensional boundary and a comparison of proper volumes open. A different effective metric would have to predict a change in an independent calibrated return, range or boundary reading on the same source.

## Independent verification

The Collider enumerates the native colour sectors through seven and eight, then solves the GH two-level exchange using electric quadrature and integration over the first factor. The [independent calculation](test_beam_paths.py) contracts permutation histories with the measured central family. Identity, swap and three-cycle have weights \(1,1/3,1/9-2z\) at switch excess \(z\). On H and G vacancy alternatives let the unnormalized reduced matrix be \(B\). At incoming electric fluctuation \(y\) on GH put \(d=(1-2y)/216,\ g=\pi/4,\ \omega^2=g^2+d^2\). Direct exponentiation gives the change during the factor
\[
 [(B_{11}-B_{00})g^2+2gd\,\Re B_{01}]\frac{\sin^2(\omega t)}{\omega^2}
 +2g\,\Im B_{01}\frac{\sin(2\omega t)}{2\omega}.
\]
Evaluate at one for \(Q\) and integrate for \(J\). At the stipulated variance 18 of \(y\), Gaussian moments of \(d\) follow the ordinary two-term recurrence. Twenty sine and cosine terms suffice. The global Taylor bound uses the first omitted absolute term for the respective sine or cosine, with \(|d|\le(1+d^2)/2\) in its expectation. The interval tail is below \(10^{-35}\) in either mean. Pulling the three response columns back through the rational face matrix independently reproduces all 2,904 reported means within \(6\,10^{-13}\). The [Lean checks](BeamPaths.lean) cover the finite elimination identities and conditional area contradiction. The instrument, transfer assumptions and bulk interpretation remain outside those algebraic checks.

From the research checkout run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/beam_paths_returns.py --rer . --verify
.venv/bin/python -B -m "$m.beam_paths" | cmp - "$k/beam_paths.json"
.venv/bin/python -B -m pytest -q -p no:cacheprovider "$k/test_beam_paths.py"
(cd Lean && lake env lean "../$k/BeamPaths.lean")
~~~
