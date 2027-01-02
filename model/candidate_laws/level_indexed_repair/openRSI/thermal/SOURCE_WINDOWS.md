# Can 40 bound the energy of 10's scalar clock?

**2a and 2b · [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/) · OW-26/27 calibration.** Yes, conditionally. Four intervals on 40's own receipt record enclose four sets of clock readings at 10. If a small stationary thermal model supplies the correlations of these readings and its signal range is bounded, there is a **minimum mean excitation**. Its temperature and the individual tick durations can be unknown. Under additional source and geometry tests the same comparison predicts a minimum release acceleration at 19. A larger thermal model fits all the same scalar correlations with arbitrarily little mean excitation. A [separate work comparison](#replace-the-dimension-assumption-with-a-work-measurement) removes the dimension and temperature assumptions.

**One recorded alternative.** [Moving a single unit](ONE_UNIT.md) on a separate preparation gives opposite signs at 8 and a two-trial release prediction with a common final test. It tolerates a bounded difference between the two grant operations.

[Signed books](cycles.json.gz) · [Acquisition](acquire.py) · [Independent check](source_windows.py) · [Scalar fits and repeat measurements](REPEAT.md) · [Spectral bound](CROSSOVER.md#a-bound-from-covering-frequencies)

## Four measured intervals

Use bounded Level 202, opening 1486, shift, route and command zero with thresholds 113 and 118, in both intake priorities. After each clearance give one unit each to 10 and 3. Read two cycles, continuing the counts through the intermediate clearances. At 10 mark the first payment after a grant if it goes to collector 42. The first payment in each group gives one hit in 20. Keeping every payment with the same marking gives one hit in 39. Command one gives nine positive starts in 20 and breaks the test.

At 40 number receipts. For each interval below start with the earliest path from the first receipt through 23 to 10, then work back from the last receipt on the return route. Match every transfer by directed ordinal. Include the first enclosed receipt at 10 and the last enclosed dispatch. The two columns on the right number only the indicated observations from the start of the paired program.

| Receipts at 40 | Signed entries at 10 | First payments | All payments |
|---|---|---|---|
| 1 to 4 | 5–33 | 3–13 | 4–23 |
| 4 to 7 | 36–60 | 14–22 | 25–41 |
| 7 to 10 | 63–91 | 23–33 | 43–62 |
| 10 to 12 | 94–109 | 34–39 | 64–74 |

Use one column throughout. Its cycle length is n. A window has m distinct positions within a cycle. Uniformly averaging the recorded word over starting positions gives a normalized covariance table
$$
 K_*=\alpha(I_m-\mathbf 1\mathbf 1^*/n),\qquad \alpha=n/(n-1).
$$
Indeed a pair of different positions never both give a hit. The windows, the word and this average are established by the records. The average is a choice of weights. No thermal evolution, imaginary quadrature or proper duration follows from the average.

## A clock calibration the records exclude

Let $F_i$ be the ith first issue at 10 and $R_j$ the jth receipt at 40. In both intake priorities the matched paths force
$$
 F_{13}\prec R_4\prec R_7\prec F_{23}\prec F_{33}\prec R_{10}.
$$
Ten F gaps strictly contain three R gaps in one interval and lie strictly inside three R gaps in the next. **Both counters cannot have uniform spacing in a common affine time comparison.** No fixed transfer delays are assumed. The sum of the duration differences in the indicated directions is positive.

The result changes if 10 counts **every** issue. For the signed order alone assign issue i the date $2(i-1)$ and receipt j the date $b+13(j-1)$. Taking transitive closure on the eight books leaves exactly $5<b<6$ at these rates. Indeed each comparable pair gives a strict bound on b. Local order is automatic within each sequence. Any assignment respecting all comparable pairs extends to the remaining events of the finite order, by inserting each between its latest assigned predecessor and earliest assigned successor. One may choose an irrational b inside the interval to avoid even ties. This checks the local orders and matched transfers. Independent laboratory gates between grants, a physical clock and optical propagation can add constraints.

**One additional report can break the all-issue fit.** Let $I_i$ count every issue at 10. The signed paths give
$$
 R_1\prec I_4\prec I_{62}\prec R_{10},
 \qquad I_{23}\prec R_4\prec R_7\prec I_{43}.
$$
Thus if both clocks are uniform and p is the receipt period divided by the issue period, $58/9<p<20/3$. In the recorded grouping $R_3$ belongs to admission 8 and $I_{16}$ starts admission 9. A laboratory report establishing $R_3\prec I_{16}$ would give $p>7$ since $I_{23}\prec R_4$. Independently $R_5$ belongs to admission 14 and $I_{28}$ starts admission 15. A report establishing $R_5\prec I_{28}$ would give $p<5$ since $I_{23}\prec R_4$. **Either comparison alone excludes uniformity.** The two bounds also say what the uniform account predicts if no gates are imposed. It must put $I_{16}$ before $R_3$ and $I_{28}$ before $R_5$.

In the acquisition each next grant waits for clearance. Using this as an operational order requires an attested physical gate, for instance the lab waiting for the specified receipt report before enabling the next grant. A clearing loop in the program supplies neither an observer's duration nor such a report. This distinction matters if the lab interprets these trials as a series of separately completed interventions.

Neither bound below assumes a common spacing or uses a scheduler step. The equal-spacing controls for the scalar models do not require 40 to have a uniform period as well.

## The physical hypothesis

* On matched copies, one Hermitian reading A on a stationary finite Gibbs system fits the table at the m physical dates in each window. Use $K_{ij}=\operatorname{Tr}\rho A(t_i)A(t_j)$ in both quadratures with mean zero and unit variance. Require entrywise complex error at most $\epsilon$ off the diagonal. The dates can be uneven. The lab must justify the phase sampling and the correspondence with these observations.
* The dimension is at most d and the variance divided by squared operator norm is at least v. These are hypotheses to test independently. A bound on the observed sample maximum alone cannot exclude a rare larger reading. The small dimensions below come from minimizing the [scalar fit](PAYMENTS.md#sharp-scalar-comparisons). Minimality is not evidence that the full apparatus is small.
* Price the mean excitation E of that same system above its ground, in the stationary units of 40. Include all degrees of freedom that supply the response, timing, funding and control. Require a common stationary conversion for the source intervals and their generator. An independently driven simulator can evade this comparison.

This tests the cost of fitting the scalar moments alone. A true binary operation with repeatable outcomes carries the separate [repeat constraint](REPEAT.md). A small model of the moments cannot be assigned those operations just because it fits the table.

## A bound without evenly spaced dates

Let $\tau$ be the span of the m measurements in one window. Work in energy units $2\pi\hbar/\tau$, starting at the ground. Put
$$
 r=(m-d)_+,\qquad e=(m-1)\epsilon,\qquad
 A_0=\alpha(r-m/n)-re,\qquad B_0=(\alpha+e)r.
$$
If $A_0>0$ define
$$
 c_m=\frac{2A_0}{3m}\sqrt{A_0/B_0}.
$$
Otherwise put $c_m=0$. Then
$$
 E\tau\ \ge\ \pi\hbar v c_m .
$$

**Proof.** Let $P(h)$ be the Gibbs probability of levels above h. In the [frequency measure](CROSSOVER.md#a-bound-from-covering-frequencies) the total mass originating above h is at most $P(h)/v$. The rest is covered by at most d intervals of length h, one per destination.

For $0<h<1/2$ repeat the covering proof with r orthonormal coefficient columns annihilating the interval centres. At any translation the total squared norm integrated over the whole measure is at least $A_0$. Indeed the translated columns remain orthonormal and lose at most $\alpha m/n$ against the rank-one subtraction in $K_*$. The error matrix has norm at most e by its row sums. The total squared derivative norm is at most $\pi^2 B_0$ since the dates can be shifted into $[-1/2,1/2]$ in units of $\tau$. Bessel's inequality bounds the missing part by $mP(h)/v$. The same interval Poincaré estimate therefore gives
$$
 P(h)\ \ge\ \frac v m (A_0-4B_0 h^2)_+.
$$
Integrate from zero to $\sqrt{A_0/B_0}/2$ for $A_0>0$. The integral of $P(h)$ over the whole positive axis equals $E\tau/(2\pi\hbar)$. This proves the bound.

For a separate clock test, Gibbs weights imply $P(h)\le (d-1)\exp(-2\pi\beta\hbar h/\tau)$. For any h with a positive right side in the previous display, comparing the bounds sets a minimum duration at a measured temperature. No gravitational assumption is needed for this comparison.

**Example on 40's first interval.** Suppose the fitted observable never exceeds the largest absolute standardized reading of the hit word, so $v\ge1/(n-1)$. At $\epsilon=0.003$ and $h=0.4$ the 11 first payments exclude $2\pi\beta\hbar/\tau\ge19$ at $d=7$. The 20 issues exclude $2\pi\beta\hbar/\tau\ge21$ at $d=10$. Since the span $\tau$ fits inside 40's interval, the same exclusions apply using 40's entire receipt 1 to 4 duration in place of $\tau$ when the comparison preserves those bounds. This is a sufficient rejection test.

## From 40's readings to a release at 19

Write $C=\sum c_m$ for the four windows. The [rational checks](source_windows.py) give strict lower bounds.

| Sample positions | n | d | m in the four intervals | C, exact table | C, error 0.003 |
|---|---:|---:|---|---:|---:|
| First issues | 20 | 7 | 11, 9, 11, 6 | 0.515 | 0.483 |
| All issues | 39 | 10 | 20, 17, 20, 11 | 0.925 | 0.828 |

Use the [spherical source, optical pilot and crossing assumptions](../phase_marks/FALL.md#the-physical-premises) on **these paired releases** throughout all the clearances. In particular test the tangent launch, spacing ratio at least one, arrival sine at most one half, no shortcuts, and one stationary geometry. Require independently established coverage $Z\ge\eta G_{\rm N} E$ with $\eta>0$, where $Z=M/F_{40}$ denotes mass length divided by 40's lapse. Take light speed one. Let D be the radial crossing duration, T the time on 40 from receipt 1 to 12 and g the initial local inward acceleration of a probe released at 19.

Four disjoint round trips give $T\ge8D+\sum\tau$. Together with the [release inequality](../phase_marks/FALL.md#predict-the-release-without-using-it-in-the-fit) this gives
$$
 E(T-8D)\ge\pi\hbar v C,\qquad gD^2\ge2Z/3 .
$$
Maximizing $D^2(T-8D)$ at $D=T/12$ gives
$$
 \boxed{gT^3\ge288\pi\eta G_{\rm N}\hbar v C.}
$$
For instance the first-issue fit with the stated error and $v\ge1/19$ predicts $gT^3>23\eta G_{\rm N}\hbar$. Test the release separately. No acceleration was used to choose a fit.

## Controls and open premises

The range example is compatible with the scalar moments at sufficiently small positive inverse temperature. With equal spacing use the [seven or ten levels](PAYMENTS.md#sharp-scalar-comparisons). For energy span W and dimension d, unit variance gives $\|A\|^2\le\operatorname{Tr}A^2\le d\,e^{\beta W}$. Choose $d\,e^{\beta W}<n-1$. This checks the moment and range assumptions in isolation. It establishes no geometric fit.

**Dropping the dimension bound loses the positive energy prediction.** Use equally spaced dates with step $\Delta$ and n levels. From a single ground couple to one excited level for each residue $j=1,\ldots,n-1$, at energy $(L+j/n)2\pi\hbar/\Delta$ for integer L. Assign the [paired Boltzmann weights](PAYMENTS.md#sharp-scalar-comparisons) with common normalized Fourier power $1/(n-1)$ and only ground-to-excited entries and their adjoints. All integer correlations are exact. As L grows at fixed positive inverse temperature, the Gibbs mean excitation tends to zero and the squared norm tends to one, since it equals total forward mass divided by ground probability. This control concerns thermal energy before a measurement. A sharp hit can have a separate [energy cost](HEAT.md).

Run `python3 -IBS source_windows.py`. Each prediction requires the same calibrated record, source and observer domain. The archive does not bound the hidden dimension, signal range, preparation, energy coverage, optical geometry or physical sampling times. The seven- and ten-level hypotheses concern different counters. Their bounds cannot be added.

## Replace the dimension assumption with a work measurement

A second test on **the same four windows** needs neither an upper bound on dimension nor a thermal temperature or a bound on the range of A. It requires one additional instrument. On matched copies apply a fixed unitary pulse U to the source. Compare its application at either end of a gap of length t. Measure the real interference contrast
$$
 c(t)=\Re\operatorname{Tr}\rho U^\dagger(t)U,\qquad U(t)=e^{iHt/\hbar}Ue^{-iHt/\hbar}.
$$
For example, coherently control the two possible application times and read the control in the sum and difference basis. The two paths must have the same free evolution and calibrated relative phase. Check that the interference apparatus does not carry a record of the branch into the comparison. Separately apply U once and bound the mean net energy delivered to the source by $W_{\max}\ge0$. Use an independent balance at the drive, including possible losses and other inputs. This needs a bound on the **change** of energy. It requires no reading of the absolute excitation E.

**Prediction from the words.** Giving the marked position a minus sign and all others a plus sign gives average product $1-4/n$ at any two different positions. In the n-level [cyclic construction](PAYMENTS.md#requiring-a-binary-outcome) a sign reversal on the hit space returns exactly this contrast. Test that prediction for each successive pair *within* each window. One can use any pulse passing the contrast test. The book supplies the classical prediction. It does not supply a coherent pulse, the interference or its work cost.

**Work inequality.** Keep an autonomous finite source with stationary preparation $[\rho,H]=0$, sampled without the test pulse in the gravity trial. Shift the ground energy to zero. In a common eigenbasis write $p_{ij}=\rho_i|U_{ji}|^2$. These weights sum to one. Their incident and outgoing mean energies are E and $E+W$ respectively, with $W\le W_{\max}$. Since $1-\cos x\le |x|$,
$$
 \hbar(1-c(t))\le t\sum_{ij} p_{ij}|E_j-E_i|
 \le t(2E+W_{\max}).
$$
This holds for the **before-pulse** energy of the gravitating source. No repeated pulse is inserted in its history. Use the same preparation, generator and pulse across the comparison copies.

The first-issue column contains 33 such gaps and the all-issue column 64. Let $B$ be a certified lower bound on the sum of $1-c(t)$ over the chosen gaps. With simultaneous absolute error at most 0.0005 from the predicted contrast, either column gives **$B>6.5$**. A single gap need not be timed if the lab can apply the two interventions at the identified endpoints. The sum of the gaps fits in $T-8D$. Therefore, writing $w=W_{\max}T/\hbar$,
$$
 E(T-8D)\ge \hbar(B-w)/2,\qquad
 \boxed{gT^3\ge144\eta G_{\rm N}\hbar (B-w)_+.}
$$
Here we use exactly the independent source, crossing, stationarity and pilot premises above. For example, certifying $w\le1$ gives $gT^3>792\,\eta G_{\rm N}\hbar$. The contrast part uses copies without relying on the release. The gravitational part needs the same excitation accounted for inside the weighed source, including all timing and control used in producing the unperturbed history. A bound on energy supplied to an unrelated detector does not suffice.

**Unknown phase and loss in the apparatus.** Write $z$ for the complex source contrast before taking its real part. Suppose the measured complex contrast is $f z$ with an unknown apparatus factor f. Interleave a matched reference with unit source modulus, and establish a lower bound $V>0$ on $|f|$ that applies to the actual pulse trials. If M bounds the observed modulus from above, use $1-\min(1,M/V)$ as a lower bound on $1-c(t)$. Sum these lower bounds to obtain B. This tolerates arbitrary phase shifts. A reference with V equal to zero gives no constraint. Changing apparatus response, timing leakage or a record identifying the branch specifically in the pulse arm can invalidate the transfer.

### A stronger numerical bound

One has $1-\cos x\le0.735|x|$. For $0<x\le 2/0.735$ divide the alternating Taylor upper bound through degree six by x. The resulting polynomial $x/2-x^3/24+x^5/720$ peaks there at $\sqrt6$ with value $0.3\sqrt6<0.735$. Its derivative has roots at squared arguments 6 and 12. The alternating tail decreases in magnitude on this interval. Beyond it use $2/x$. Thus the dimension-free inequality allows replacing B by $B/0.735$, giving **$gT^3>1129\,\eta G_{\rm N}\hbar$** under the same example conditions.

Keeping the work term over the actual available duration gives **$gT^3>1224\,\eta G_{\rm N}\hbar$**. Indeed $B\hbar/0.735\le(T-8D)(2E+W_{\max})$. With $x=8D/T$ the coefficient is at least
$$
 \frac{64}{3}\frac{B/0.735-w(1-x)}{x^2(1-x)}.
$$
For $B>6.5$ and $w\le1$, subtract $L x^2(1-x)$ from the numerator of the fraction, where $L=3\cdot1224/64$. Setting $a=2/3-x$ gives more than $1/98-a+La^2(1-a)$. This is positive. For $a\le1/2$ the last two terms are at least $-1/(2L)$. For $1/2<a<2/3$ use $La(1-a)>1$.

**Checks that can fail.** A classical control can reproduce even the full table of sign products. Choose one exceptional position uniformly and flip all signs together with a fair coin. Each local sign is unbiased and every distinct pair has expectation $1-4/n$. This reproduces the contrast numbers without testing time interference. The identity pulse costs nothing but gives contrast one. A uniform hit ray on n consecutive energies with equal spacing $2\pi\hbar/(n\Delta)$ gives the required contrast at every nonzero integer lag below n with time step $\Delta$. At fixed spectrum its work tends to zero in the high temperature limit, since the maximally mixed preparation is unchanged. Now lift all excited energies by the same large multiple of $2\pi\hbar/\Delta$ at fixed positive inverse temperature. The sign pulse gives identical integer contrasts. The ground population tends to one and the pulse takes a ground input out of the ground with probability $4(n-1)/n^2$. Its mean work diverges. Thus the work comparison discriminates two accounts the sampled contrast cannot separate.

**What remains to measure.** The two routes above are alternatives. A new trial would need either the dimension and response checks or the work and interference checks. Neither is certified by the driven archive. In both routes, establish coverage without using the release at 19 that the bound is meant to predict. In particular exclude any mass reconstruction that already used that release.
