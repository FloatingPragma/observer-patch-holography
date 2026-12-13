# Can a stored field pass four boost checks without carrying the inferred momentum?

**Yes.** Give the two original lower stars unequal weights and the [delayed response](../enclosure/transport/transfer/boost/README.md) can read the calibrated **1/6 at all four delays**, even with a changed field step. Six independent preparations then rule out a complete affine energy moment for that reading. The test allows arbitrary weights on the individual star legs and on the electric–magnetic products at each incident face.

[Reversible programmes and exact means](weak_boost.py) · [Independent replay on 100 faces](test_weak_boost.py) · [Clock on this same inventory](../../row_26/catalogue_source/transfer/support/static/beat/NOTE.md)

## Two backgrounds with the same continuing clock

Use footprint 79044661257994, blocks 1485 and 1486, `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each short owner address. Keep L at 916 and 924. On low, the six donors below hold positive colours. On high, transfer all six to vacancies. Neutral uppers remain at 664 and 968. All comparisons are calculations on the [recorded aperture](../../row_26/catalogue_source/transfer/support/static/NOTE.md) with the same matched c3 and c6 record counts.

| Donor | 919 | 948 | 1048 | 913 | 918 | 927 |
|---|---:|---:|---:|---:|---:|---:|
| Receiver | 917 | 936 | 1051 | 1042 | 1049 | 926 |

Write $S$ for the six signed unit writes, positive from receiver to donor, and $d=S\mathbf1$. With incidence $C$, area diagonal $A$, electric readings $E$ and magnetic fluxes $\phi$ equal to area times magnetic reading, the free step is
$$
 \phi'=\phi-hC^\top E,\qquad E'=E+hCA^{-1}\phi',\qquad h=1/3.
$$
The six actual swaps map low to high by adding $(d,0)$. Since $C^\top d=0$, this map commutes with the free advance on readings. The separate order analyser gives a phase of $-1/18$ per record. The replay decodes .166666668 from its rounded signs. The exact work gap is $d^\top d/36=1/6$ because $d^\top E=0$ on the low charge sector. Both facts persist under the stock-restoring circuits below.

## A false positive with two nonzero backgrounds

Take the proposed moment $K=\sum_e w_e E_e^2/36$. Use weight one on 913–1042 and these four other weights, zero elsewhere.

| Contact | 913–924 | 916–919 | 916–948 | 918–924 |
|---|---:|---:|---:|---:|
| Weight | 3258701/146 | 21/2 | 3535863/146 | 2443971/73 |

These large numbers are a deliberate fit to test the inference. No receiver ranges were used. Let $a=S_4$ be the fourth write, $v_e=w_e E_e^{\rm low}$ on the original quiet stars, $L=CA^{-1}C^\top$ and $\kappa=18$. After matching the fluctuations on the two preparations, the linear coefficients of $K$ are $v/\kappa$ and $(v+a)/\kappa$. The quadratic parts agree. In the bracket contrast their contributions cancel and the linear–quadratic brackets have zero mean.

Exchange 913 and 1042, advance once and exchange back. Let $r_n$ be the low electric change from idle on the five contacts at count $n$. High has the opposite change. With $U_j$ the second-kind Chebyshev polynomial, the [field bracket](../enclosure/transport/transfer/boost/README.md#how-the-booked-exchanges-read-this-commutator) and the symmetric electric recurrence give
$$
 r_n=-h^2 L U_{n-1}(I-h^2L/2)a,\qquad
 D_n=\frac{-i\,\Delta\langle[K,K_n]\rangle}{nh}
     =-\frac{(a+2v)^\top r_n}{\kappa n h^2}.
$$
Thus the star terms require only additional electric receivers. Solving four linear equations gave $(a+2v)^\top L^j a=(3,0,0,0)_j$ for $j=1,\ldots,4$. Since $U_{n-1}(1)=n$, all four readings equal $1/6$. The same cancellation works at $h=1/4$. The two-background contrast need not be a positive spectral sum.

## An independent requirement on the same moment

For an isolated system with the proposed complete energy moment, conserved momentum would give $\langle K_n\rangle=\langle K_0\rangle+nh\langle P\rangle$ on each preparation. Allow a different slope on every copy type. Its second differences must still vanish. If the moment also generates physical boosts, the calibrated bracket contrast must give the work gap. These are separate necessary conditions under the [stress and frame hypotheses](../enclosure/transport/transfer/boost/README.md#why-compare-two-delays).

Pull the high observable back by the six physical swaps **before subtracting** the low observable. For any common weights on electric squares, magnetic squares and symmetric products of an electric reading with an incident magnetic reading, the difference has the form
$$
 K_{\rm high}-K_{\rm low}
 =c_0+\frac{1}{18}\left(x^\top S^\top E+y^\top\phi_{\cal F}\right),
 \qquad {\cal F}=(26,27,54,57,58,79).
$$
Here $x$ contains the six electric weights. Each mixed product gains a term proportional to its magnetic reading. Allow six independent real coefficients $y$. Fixed stock prices only change $c_0$. Arbitrarily weighted terms unchanged by the transfer, including the individual inner star energies, cancel. Assume these moments preserve the frozen stock sectors and the same rule applies on all copies. A constant added to $x$ multiplies the fixed charge $d^\top E$, so set the last weight to zero. This leaves eleven active coefficients.

### Six preparations with the lowers untouched

On low, move one colour through vacancies to an empty rim, carry it around once, restore the vacancy tags, and reverse the approach. The reverse programme gives the other sign. Neither lower participates even temporarily. The replay uses the native signed swap and verifies every returned tag. Prepare high on separate copies by adding the six transfers after the circuit. All exchanges occur with propagation parked. The peak column includes the high preparation and quotes the work of the electric means above the common fluctuation reference.

| Probe face | 8 | 22 | 23 | 25 | 28 | 50 |
|---|---:|---:|---:|---:|---:|---:|
| Exchanges before the high option | 26 | 14 | 20 | 22 | 12 | 14 |
| Peak times 36 | 22 | 18 | 18 | 22 | 18 | 18 |

At counts 0, 1, 2 and 3 record the first five oriented cut readings and the six fluxes on $\cal F$. Take half the difference between signs. Either background suffices for these linear readings. The result is a six-by-eleven table $R_n$ with one row per probe. It is also the entire variable part of the high-minus-low moment after taking the same sign difference, in units of $1/18$. The common quadratic contribution cancels exactly, including its fluctuation term. The independent replay compares actual weighted squares on all four copies for the fitted example.

Stack $R_2-2R_1+R_0$ above $R_3-2R_2+R_1$ to obtain $M$. The affine prediction requires $M(x_1,\ldots,x_5,y)^\top=0$. Every leading principal minor of $M^\top M-I/425^2$ is strictly positive in rational arithmetic. Thus **every active coefficient must vanish**. If each raw mean has absolute error at most $1/20000$, half differencing retains that bound. The matrix error is at most $4\sqrt{132}/20000<1/425$ in operator norm. The rank remains resolved. These are exact simulated means and a required resolution. No experimental count precision is assumed.

With the active coefficients zero, the two moments differ only by a sector constant. Their free evolutions differ by the same constant. Their boost brackets must agree, giving **zero** contrast at every delay, incompatible with the independent $1/6$. For the four-delay fit, face 28 alone gives a second difference at counts 1, 2, 3 of $-707/72900$ in moment units. Changing both field advances to $h=1/4$ with the same contacts and programmes gives $-2527/921600$.

## How much apparatus does this test need?

Two successive second differences per signed circuit require at least six circuits to resolve eleven linear coefficients. With only counts 0, 1 and 2, even allowing **every** one of the 56 original inner faces avoiding both lowers gives rank ten. The replay verifies the common null direction
$$
 (-54,102,-30,0,12,\ 0,4,22,9,4,118).
$$
For that check put $G=C^\top C$ and $D=A^{-1}G$. A unit circuit on face $j$ starts at $E=C e_j,\phi=0$. Its second differences are $-h^2 CD(I-h^2D)e_j$ and $h^3 GD e_j$ respectively. The third count breaks the tie. The lower bound concerns this linear test with these two time windows.

All six probe faces, both faces of 913–1042 and every immediate face neighbour of those sources have every incident contact covered on both sides. A path from one of those sources through an omitted face and back to a recorded face would need at least four face adjacencies. The probe tables through count 3 and the temporary exchange through count 4 use at most three powers of the face adjacency in $G$. No exterior closure was chosen.

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_boost`. The programme prints the ordered exchanges, odd means and both time windows. The conclusion applies to the common moment rule on these preparations under free field evolution. A charge-dependent rule, longer-range mixed terms, mobile supports or measured momentum crossing the boundary require their own comparison. No absolute lower energy or mechanical momentum is inferred.
