# Does a second charge register the delayed line?

**Yes.** Keep the sharp source A at observer 1. Contact the pair M at observer 25 while keeping all its outputs private. Observer 10, B, can detect the effect with two charge questions of its own. With a two-record first contact, the change of A's conditional phase effect at B reaches **0.00153441 rad**. Even the fixed phase-zero contact shows the preferred frequency. The conditional B change vanishes as a delayed signal if the charge history at M is marked in the [local comparison](PROOF.md). This is a comparison of two physical charges through an installed medium. It complements the [fixed-time incident drive](README.md).

[Design](TRANSFER_DESIGN.md) · [Direct three-pair calculation](transfer.py) · [Receiver records](transfers.json) · [Forecast](decode.py) · [Bound](bound.py)

## What the receiver does

The [sphere and apparatus](README.md#source-contacts-and-receiver) are unchanged. All three pairs start from the authenticated strict writes. Keep the two unshifted heralds at M and B, probability 1/4. Compare both words of A, each with conditional probability 1/2, on the identical appointment list. A can report last. Repeat after exchanging M and B. The initial transfer and held charge at A give the local drive without a programmed input wave.

On single-source copies let $\chi_{ij}(n)$ be the accumulated angular dose from an isolated transfer at i on j across n records. Use the [signed comparison calibration](../pair_response/README.md#an-actual-transferred-charge-and-a-held-phase). At the first nonzero A pulse reading at M apply J. Let the pulse accumulate for L = 1 or 2 records, ending at c. Its extra phase X for moved A is known from the isolated pulse. Use the same centering turn $-X/2$ on both arms and apply the inverse. After a free delay t, the time of the final contact is $T=c+t$. Let $a=0,1$ index A. The initial drive is $\delta=(a-1/2)X$ and the later drive is $Y=a[\chi_{AM}(T)-\chi_{AM}(c)]$. On separate preparations use the four [fixed final M settings](PROOF.md#how-the-dose-enters) or omit that contact. No result from M enters either receiver.

B first measures its signed seam mean eleven records later. Separately B runs its own J at T and its inverse after s = 11 records, with final phases zero and $\pi/2$ on matched copies. The moved amplitudes from the unshifted and shifted alternatives of this B comparison are respectively +1/4 and −1/4. Thus its two hit probabilities p and q determine

$$C=(1-8p)+i(1-8q).$$

A bare B sees $C_a^0=v_B(s)\exp[-ia(\chi_{AB}(T+s)-\chi_{AB}(T))]$. A new sharp M transfer would multiply this by $1+W=\exp[-i\chi_{MB}(s)]$. At the signed receiver it would give the calibrated seam change F. The [supplemental calibrations](controls.json) follow single-source comparisons to record 269 and include isolated charge quadratures on each pair. Direct two-charge propagation with M withheld returns the bare contrast within $10^{-12}$ at all 256 tested starting times.

For each A value, apply the interpolation $\mathcal I_Y$ of the local proof to the four B readings. Subtract the result with M's last contact omitted. Normalize that difference by $C_a^0 W$ for the charge receiver, or by F for the signed comparison. Finally subtract the unchanged-A result from the moved-A result and divide by $2\sin(X/2)$. Denote those two dimensionless transfers by H and E. The divisions remove the calibrated local phase and sharp receiver responses. There is no fitted coefficient. This is a difference between physical outcomes for each of two A records. Taking a uniform average of the final M phases would erase the phase-dependent cross terms instead of selecting their calibrated zero-late-drive reading.

The signed comparison gives $E(t)=K(t)+\operatorname{Im}v_L/8$ by the [delayed charge identity](PROOF.md#exact-delayed-response). The subtraction removes the constant preceding the last contact. B's own charge is also sensitive to the correlation of the earlier radiated wave with that last transfer. Simply substituting the signed gain for its complex gain misses by up to 0.00789.

## Predict the B hits before using them

For a self-contained forecast the two earlier receipts of isolated first phases and free wave profiles suffice. In the notation of the [isolated transition](PROOF.md#the-isolated-charge-transition), put $g_{ij,l}=\Theta r_{il}r_{jl}/\sin\phi_l$. The common first phase Θ is for three electric thirds. The optical and static projections give

$$\chi_{ij}(n)=2\Theta n\left(\delta_{ij}-\sum_l r_{il}r_{jl}\right)+2\sum_l g_{ij,l}\sin(n\phi_l).$$

Label the four M histories 00, 01, 10, 11 according to whether the word during L and t was shifted. On each optical line write

$$x=(0,R^t-1,R^t(R^L-1),R^{t+L}-1),\quad
v=(1,v_t,v_L,v_{t+L}),\quad z_l=g_{MB,l}(1-R_l^{-s}).$$

Their residual displacements are $\alpha_M x_i$ and their vacuum overlaps are $v_i$ in the displayed vector. B's new transfer contributes a displacement $(1-R^{-s})\alpha_B$ in its input frame. The overlap with that displacement, divided by the bare vacuum contrast, has entries

$$D_{ij}=\bar v_i v_j \exp\left[\sum_l g_{MM,l}\bar x_{il}x_{jl}+d_i-\bar d_j\right],\qquad d_i=\sum_l z_l\bar x_{il}.$$

This follows by normal ordering the displacement. Its vacuum factor cancels. The two linear terms come from the bra and ket histories respectively. The common sharp A displacement gives the phases already included in $C_a^0,\delta,Y$. The separate sharp M output contributes the factor $1+W$ on its shifted word.

Write $x=e^{-i\delta}, y=e^{-iY}, z=e^{-i\gamma}$ here for the three local turns. Before the last contact, amplitudes by M output in the four history columns are

$$b=(1,0,-x,0)/\sqrt8,\quad u=(3,0,x,0)/4,\quad m=(0,y,0,-xy)/4.$$

The final moved row becomes $q=(-1,yz,-3x,-xyz)/8$. With $[p]=p^\dagger D p$, the full contrast is

$$C_a^0\left([b]+[u]+[m]+W[q]\right).$$

When the last contact is omitted use $[m]$ in place of $[q]$. The sum over all M words is unchanged by that unitary. The [acquisition](transfer.py) independently propagates the three sources, branches on B's actual words and sums every output before counting its two probabilities. The formula predicts **20,480 raw hit probabilities within $6.23\times10^{-11}$**.

## Results

For each reported delay response take the modulus of the sample Fourier coefficient after removing its mean. The following values use 256 delays and the two-record initial exposure. On this particular test the frequencies are analyses of the delay histories, distinct from the frequencies chosen in the [input test](README.md).

| M to B | Receiver | At half the charged rate | At the charged rate | At twice the rate |
| --- | --- | ---: | ---: | ---: |
| 10 → 25 | Signed | 0.011034 | 0.055287 | 0.004968 |
| 10 → 25 | Charge | 0.011123 | 0.055781 | 0.005055 |
| 25 → 10 | Signed | 0.011024 | 0.056101 | 0.005287 |
| 25 → 10 | Charge | 0.011097 | 0.056580 | 0.005388 |

Both exposure lengths and sample windows of 128 and 256 resolve the preferred line. The raw test at fixed $\gamma=0$ compares the change of B's phase between final contact and omission, differenced over the two A words. For M = 25 and L = 2 its three Fourier magnitudes are 0.00005078, 0.00038161 and 0.00006436 rad on 256 samples. This comparison uses no phase interpolation and no fitted coupling. The line persists in both raw readings for every window and assignment in this test.

## Bound for the charge receiver

After subtracting the omitted contact and centering both drives the coefficient of the odd turn is exact. Write $c_{02}=3,c_{03}=1,c_{12}=-3,c_{13}=3$. Expanding the two quadratic forms above gives

$$H=\frac{i}{64}\sum_{ij} c_{ij}(D_{ji}-D_{ij}).$$

Set $a=v_L$, $g_l=g_{MM,l}$, $\sigma=\sum z_l$, $\ell=\sum |z_l|$ and $r_l=|1-R_l^L|$. With $d_i$ removed, the four upper entries in order are $a,v_{t+L},a^2|v_t|^2/v_{t+L},a$. The lower entries are then the conjugates. Restoring the B terms gives the constant parts of $d_i$ as $0,-\sigma,0,-\sigma$ respectively. Keep these constants and remove the oscillating optical exponents, exactly as in the [signed bound](PROOF.md#a-line-for-every-continuation). The smaller magnitude of the two principal coefficients becomes

$$A_B=e^{-G-|\operatorname{Re}\sigma|}|1+3a^2|/64.$$

For the 02 and 13 terms the remaining optical exponents are bounded by $\sum |z_l|r_l$ and $2\ell$. For the 03 and 12 terms combine equal powers of $R_l^t$ in the optical exponent before bounding. The coefficients in the two signs have magnitudes $w_l^\pm=|g_l\pm z_l|$, with an extra term of magnitude $w_l^\pm r_l$ for 12. This gives the uniform error bound, writing $f(x)=e^x-1$,

$$64 B_B=6|a|\left[f\left(\sum_l|z_l|r_l\right)+f(2\ell)\right]
+\sum_{s'=\pm1} e^{-G-s'\operatorname{Re}\sigma}
\left[f\left(\sum_l w_l^{s'}\right)+3|a|^2 f\left(\sum_l w_l^{s'}(1+r_l)\right)\right].$$

The [bound calculation](bound.py) gives $B_B<0.024$ and $A_B-B_B>0.033$ on both assignments at both first exposure lengths. The normalized Fourier projection of any uniformly bounded remainder has at most that bound. The mean and the opposite principal frequency vanish under a long projection at the principal frequency. Thus that line dominates every other nonzero frequency except its negative alias in the same finite-continuation sense as the signed bound. A different Fourier window can broaden the measured peak. It cannot account for this line.

## Precision

The raw probabilities and seam means have division $10^{-12}$. In the separate [decoder](decode.py) the late phases come from the directly extended sharp impulse records, with isolated overlaps above 0.92. Allow one division of error per reading. The first phase error is below $4\times10^{-12}$, so each extra drive turn over at most 270 records of cross readings below one has error below $9\times10^{-10}$. The complex contrast error per B setting is below $1.2\times10^{-11}$. The interpolation has weight sum in absolute value below three and derivative magnitude below two for readings bounded by one. With $|F|>0.040$, $|C_a^0 W|>0.073$, $|2\sin(X/2)|>0.0003$ and normalized readings below 0.25, the two subtractions and normalization give an allowance of 0.0005 per gain. This is below the smallest 0.020 difference of the compared Fourier magnitudes. The observed numerical residuals are $1.46\times10^{-7}$ on E and $6.26\times10^{-7}$ on H.

The optical calibration uses division $10^{-10}$. The second free-wave amplitude exceeds 0.065 and $\sin\phi>0.35$, so one division gives phase-rate uncertainty below $9\times10^{-9}$. Each static rate has error below $5\times10^{-10}$ by the displayed projection of 26 unit profiles. Inserting the same errors into the finite sums for the bounds changes their conservative cutoffs by less than $10^{-5}$. The stated inequalities have larger margins. No sampling error, absolute unit transfer or physical momentum calibration is included.

[Reproduction](README.md#reproduction)
