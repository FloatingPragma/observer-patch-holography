# The right energy after an unknown wait

**One extra free count can reverse the sign reported by both earlier meters. The actual field energy is unchanged.** Keeping the very same 394 outcomes and comparing four averages gives the correct sign at either appointment. The owners can also remove sensitivity to the initial age of each pulse by choosing a short random delay on fresh copies. Even the 197-outcome meter then suffices.

[Replay and finite bounds](read.py) · [Delays, gains and results](readings.json) · [Independent integration](test_phase.py) · [Scalar checks in Lean](Phase.lean)

## A control that costs no new energy

Use the [two registered pulse banks and receivers](../NOTE.md) on the clamped three-face aperture at 1553752664. The input is release 20261203-electric-seams-v1, run level202-r7904, lead 79044661257994, block 1486, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. All results below are simulated follow-ups. Compare A minus B without a message. Keep the same signed unit strokes, cyclic orientations, pulse probabilities, stationary gradients and c5 blank. Use the same c3 and c6 intervals. The owners know neither the pulse nor its age on any received copy.

On the control copies launch the 4 pulse one count earlier, using one less prelaunch wait. Keep the terminal appointment. Advancing each 4 displacement exactly once leaves its ensemble of **second moments** unchanged. The mean work, additive price and first variation under the specified diagonal gains are therefore unchanged. The full histograms do change.

| Meter | Original field price | Price after moving the launch |
|---|---:|---:|
| Original inner calibration | +0.000792618 | −0.001115170 |
| Original joint calibration | +0.000792618 | −0.000502879 |
| Four averages on the joint code | +0.000786572 | +0.000765713 |
| Two unrounded moments | +0.000792618 | +0.000792618 |

The first two calibrations apply to mixtures of the specified original banks. A new age distribution changes their columns. The inner and joint entropy slopes also change by $-6.27482\times10^{-6}$ and $-6.63664\times10^{-6}$ respectively at fixed B. Even with perfect sensitivity, these entropy readings carry more than the quadratic averages.

## Exact reference from two electric readings

On fresh copies retain the two loop sums before rounding. Put $X=C_0^TE$, $D=(C_0-C_1)^TE$, $x=\Delta\langle X^2\rangle$ and $d=\Delta\langle D^2\rangle$. The stationary gradient has zero loop sum. Let $v,w$ denote changes of total electric mean square in the 4 and 7 sectors. The three loops have second moment change
$$
 4vP+\tfrac72 w(I-P),\qquad P=\mathbf1\mathbf1^T/3 .
$$
The 7 sector has **two** directions sharing its trace equally by the cyclic choices. Thus $3x=4v+7w$ and $d=7w$. The measured $x=-9/20$ and $d=-63/20$ give
$$
 v=(3x-d)/4=9/20,\quad w=d/7=-9/20,\qquad
 \Delta H=\frac{32v\theta_4}{648\sin\theta_4}
         +\frac{29w\theta_7}{648\sin\theta_7}
 =0.000792618135991\ldots .
$$
Here $\cos\theta_k=1-k/18$. This uses the [stationary additive price](../../NOTE.md#how-a-higher-energy-survives-the-cancellation) and matched static costs. A changed static cost is invisible. An absolute error of at most $0.01$ on each square contrast gives errors at most $0.01$ and $0.01/7$ on the two traces respectively. The resulting price error is less than $1/1440$, preserving the sign.

For a pulse with face vector $t$, the electric loop shift after $n$ waits is
$$
 kt\,\frac{6}{\sqrt{36-k}}\cos((n+1/2)\theta_k).
$$
The free recurrence has coefficients $2\cos\theta_k,-1$ and first two electric multipliers $1,1-k/9$. Write $u$ for the squared cosine. The reference needs $\mathbb E u=1/2$ for each orientation. The original and shifted preparations have that property. For arbitrary starting phases the owners can enforce it on measurement copies by drawing zero through four additional counts with probabilities
$$
 (6561,567,11728,567,6561)/25984 .
$$
This is the first-order delay rule derived below. Such averaging establishes a price for the conserved modes. It does not establish stationarity of the earlier preparation.

## Four averages with no additional wait

Use $Y=\operatorname{round}(3X)\bmod197$ and $Z=\operatorname{round}(9D/119)\bmod2$. Let $R_{ij}$ be the difference of mean $\cos(2\pi iY/197)(-1)^{jZ}$ between A and B. Compute
$$
 -23.71 R_{10}+82.55 R_{20}-298.43 R_{31}+128.56 R_{41}.
$$
For this version the squared cosine must have the same distribution across the three 7 orientations, of mean $1/2$. It may differ between banks. The gains were chosen to approximate $2H_k u$ uniformly on a grid, where $H_k$ is the known additive energy of bank $k$ at its stated duty. The common blank cancels. The prediction concerns the field contribution within this prepared family.

The certified error is below **0.000032 per bank**. To see this, use the [Gaussian bin calculation](../NOTE.md#numerical-checks). A character relative to blank is a sum of terms $a[\cos(z\sqrt u)-1]$. For $A=6\pi i/197$, $B=9\pi m/119$ the amplitude is $z=6k[At_0+B(t_0-t_1)]/\sqrt{36-k}$. The coefficient includes the two sinc factors, the Gaussian characteristic function, duty and orientation probability. Only $m=0$ contributes for an even bit index. For an odd index sum odd $m$ through absolute value 13. The first-coordinate aliases are $i+197\ell$. By the parent tail bound the omitted terms cost less than $10^{-24}$ per character including blank subtraction.

The replay uses ball arithmetic to check absolute errors below $0.000031$ at all 201 grid points including both endpoints. Since $|\sin t-t\cos t|\le |t|^3/3$ by integration, the absolute second derivative of each cosine in $u$ is bounded by $z^4/12$. The sum weighted with absolute coefficients and gains is below $1/5$. Linear interpolation therefore adds at most $1/1600000$. Averaging preserves the bound. Errors up to $10^{-6}$ per measured contrast still preserve the sign since the absolute gains sum to less than 534 and the true gap exceeds $1/1440$.

## Two averages even when different orientations have different ages

On **additional unwritten copies** choose a delay independently of the launch. Allow the pulse ages to differ arbitrarily by orientation. Keep each orientation equally frequent. For order $r$ the probability of waiting $n$ extra counts is the coefficient of $z^n$ in
$$
 \prod_{k\in\{4,7\}}\prod_{h=1}^r
 \frac{1-2\cos(2h\theta_k)z+z^2}{2-2\cos(2h\theta_k)} .
$$
The replay computes the coefficients exactly by cosine recurrence. All are positive for $r=1,4$. The polynomial vanishes at each $e^{\pm 2ih\theta_k}$. Thus for $l\le r$ the mean of $u^l$ after the delay equals $\binom{2l}{l}/4^l$ for **every** initial phase. These zeros are distinct. Any distribution cancelling those same harmonics on consecutive counts must span at least $4r$ intervals by polynomial degree.

For the finite codes take $r=4$ and draw one delay from **0 through 16**. Keep the same two characters used by each original receiver. Use the new gains from the [receipt](readings.json). The calculations below assume these gains at full precision.

| Receiver | Characters | Approximate gains | Error per bank | Allowed absolute error per contrast |
|---|---|---|---:|---:|
| Inner | 10, 20 | +88.319248, −211.969384 | 0.000008 | 0.000002 |
| Joint | 10, 41 | −6.626869, −58.420113 | 0.000001 | 0.000010 |

For each cosine use the degree-nine Taylor polynomial. All surviving powers are even and their averages have just been fixed. Solve the two-column calibration for those polynomials. The absolute remainder in each term is at most $|a|\,|z|^{10}/10!$. The replay propagates these bounds through both gains, includes the omitted Fourier terms and checks the sign margins. Independent tests integrate the conditional Gaussian in physical bins with initial ages 37, 109 and 211. The estimates concern expected records. Sampling precision is a requirement.

The extra waits belong only to the price comparison. Entropy and communication capacity at a fixed appointment must still use that appointment's distribution. The clamped field price alone does not identify regional stress, passive mass or proper area.

Run in RER with python-flint 0.9.0 and the parent dependencies. Omit the Collider switch for the stored input.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.joint.phase
d=$(printf %s "$m" | tr . /)
export PYTHONPATH="$PWD:$PWD/../large-defect-collider"
python3 -B -W error -m "$m.read" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Phase.lean")
~~~
