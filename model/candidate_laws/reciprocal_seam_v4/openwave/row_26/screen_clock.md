# Reading the clock from separated pairs

**The second lag is twice the first in units of the common range change.** Four separated comparisons recover this ratio without any self reading, field width, electric distance or assumed doubling. The same records cannot distinguish a doubling of clock, aperture width and distances together.

[Measurements and errors](screen_clock.json) · [Calculation](screen_clock.py) · [Independent controls](test_screen_clock.py) · [Source extract](screen_inputs.py)

## 2a · An independent read of the two lags

Observer 0 at 1597151118 uses [calculated products](paired_screen.md) on Level 202 r3000, release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive supplies the registration. These numbers come from two independent planar scalar kernels, with no archived field detections. Use reference 5385 against reports 3708, 20362, 21312 and 3423. These four were selected for spread at the first lag. Exclude any baseline sharing a sighting with its reference and withhold all other distinct product records. No port counts, signed arrivals, later lag label or second observer's ruler enter the inversion.

For each lag h take the ordered complex product divided by its own simultaneous comparison at the same width w. Allow an unknown positive multiplier g on that ratio, common to all baselines at this lag. In units of the first width let the two squared ranges be u,v. Write \(A=1/(1+u), B=1/(1+v), S=A+B, P=AB\). Between comparisons allow both ranges to dilate by L and the width to change independently. Define
\[
 x=h_1/w_1,\quad y=h_2/w_2,\quad \lambda=(L w_1/w_2)^2,
 \quad s=(1+ix)^2-1,\quad z=(1+iy)^2/\lambda-1,\quad k=1/\lambda-1.
\]
With \(c_j=g_j^{-2}\), the inverse squared ratios X and Y obey
\[
 X=c_1(1+Ss+Ps^2),\qquad
 Y=c_2\,\frac{1+Sz+Pz^2}{1+Sk+Pk^2}.
\]
This follows by substituting \(\lambda u,\lambda v\) for the later squared ranges in later width units. Both lags are positive with a common phase convention. A complex gain or a separate change for each baseline lies outside this comparison.

## Why four comparisons work

The real and imaginary components of X determine S,P affinely for fixed first calibration, since \(s,s^2\) are real-linearly independent. Thus Y is a projective transformation of X. Four matches with no three collinear determine its matrix H up to scale. For each lag use columns \((\Re X,\Im X,1)^T\) for the first three records, rescaled to sum to the fourth. The second frame times the inverse first frame gives H. When \(\lambda=1\) the change is affine and three noncollinear matches suffice.

1. The formal point \(S=P=0\) maps real \(c_1\) to real \(c_2\). Where \(H_{21}\ne0\), this is the only real point sent to a finite real value. Hence \(c_1=-H_{23}/H_{21}\) and \(c_2\) is its image. Neither is measured at a coincident location.
2. Divide the complex numerator of H by its value at \(c_1\) and write it as \(1+T(X/c_1-1)\), \(T(a+ib)=Ca+Db\) with complex C,D. Invertibility makes the numerator and denominator unique up to the same scale. Thus \(T(s)=z,\ T(s^2)=z^2\). Substituting and cancelling \(x^2\) gives
   \[
   a x^2+b x+f=0,\qquad a=C-C^2,\ b=4D(C-1),\ f=-4(C+D^2).
   \]
   Therefore \(x=-\Im(\bar a f)/\Im(\bar a b)\) when the denominator is nonzero. The square root of \(1+T(s)\) with positive real part equals \((1+iy)/\sqrt\lambda\).
3. These are necessary parameters. Check the full rational formula, positive ranges and physical phase. The unsquared product has negative imaginary part. For a held X recover S,P from X alone and predict the later complex ratio. Each distinct product code counts once, even when several reports share it.

The four readings give \(x=1,\ y=2,\ \lambda=1,\ g_1=g_2=1\) to the displayed precision. Allowing \(10^{-12}\) on **each real component** of the four input ratios, interval arithmetic bounds deviations from these numbers by \(7\,10^{-6},1.1\,10^{-4},9\,10^{-5},5\,10^{-8},3\,10^{-7}\), respectively, for any exact solution. All inversion denominators are resolved. The inferred fourth-point transformation predicts **2,448** other complex ratios within \(5.6\,10^{-11}\) at the recorded central values. With the fixed-scale restriction the first three suffice to reach \(1.6\,10^{-12}\). Independently, setting the five simple values above, solving the quadratic for A,B and clipping negative squared differences at zero supplies positive squared ranges reproducing both lags within \(2\,10^{-13}\) on each baseline. That check allows each baseline its own two ranges. [Spatial consistency](paired_screen.md) is separate.

## 2b · What the clocks still need

The width cancels from \(y/(x\sqrt{\lambda})=(h_2/h_1)/L\), measured here as \(2\pm0.00020\) under the input allowance. With independently stable ranges this fixes the lag ratio. With independently doubled durations it tests range stability. A 10% dilation at fixed widths, lags and gains misses a held ratio by .086. The controls also recover simultaneous changes of both gains, width, lag and range in synthetic data **only through the identified combinations**. Multiplying \(h_2,w_2,L\) by any common positive number leaves every product exactly unchanged.

Thus a shared proper clock still needs an independent comparison, for example a repeated stable material length or a measured ratio of durations on the same observer's clock. This experiment tests the timing information in a supplied optical law. It establishes neither a modular increment per write nor a response to a changed gravitational source.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.screen_clock` at the repository root.
