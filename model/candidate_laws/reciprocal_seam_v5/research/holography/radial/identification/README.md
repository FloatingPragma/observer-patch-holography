# A signed hand and six angular scalar channels

**2a · Observer measurements and effective fields.** The booked hand supplies a signed line. Using it directly as the only positive-frequency Gaussian surface contraction fails a necessary scalar test. Its second and fourth Wick readings have disjoint spectra. A synchronized pair of copies supplies the missing frequency in a constructed comparison algebra. On six even angular modes a specified normalization yields the relative normal wave numbers squared $1$ and $4/5$. The native observations leave a flat alternative. They have not selected either scalar comparison.

[Receipt](result.json) · [Replay](identify.py) · [Tests](test_identification.py) · [Grant counts](../../band/counts.json) · [Instrument](../../../../detector.py) · [Scalar theorem](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/RECIPROCAL_SEAM_SURFACE_SKY.tex)

## Which records carry the line?

Use the [Level 10 grants](../../band/README.md) on continuously held original stocks in charts 30 and 31, including 2406 to 2407 and 2191 to 2188. The holder reads both clock quadratures on matched copies. The peer gets the two angular signs. Pool matched settings as in [acquire.py](../../band/acquire.py). Count the holder's exposures, excluding parking. The 84-exposure difference is booked, with no elapsed time assigned to the scheduler. Release, campaign, manifest, counts and apparatus digests are in the receipt.

Let $Z_n$ be cosine success frequency minus $i$ times sine success frequency. The registered means are
$$
  E Z_n=(1-i)/6+z_n/(4\sqrt3),\qquad
  z_n=e^{-in\theta},\quad \theta=\pi(5-\sqrt5)/12.
$$
The spectral sign uses this quadrature convention. It is accessible by two comparisons. For each of $(i,j)=(96,98),(97,107)$ form the phase of
$(Z_{j+84}-Z_{i+84})/(Z_j-Z_i)$. Separate constant backgrounds and positive arm gains cancel given a common quadrature orientation and equal gain on the two axes within each arm. An unknown relative phase would confound this measurement.

* The first pair gives $2.07206\pm0.29879$ radians. The unused pair gives $2.03286\pm0.22591$. The registered signed lag is $2.04981$. With equal gains the second pair's complex residual is $0.003261$ against allowance $0.030016$. Reversing the phase gives $0.237379$.
* For $m$ conditional independent trials within a bin, Hoeffding and a union over 16 real bins give simultaneous complex radii $\sqrt{\log(32000)/m}$ with failure probability at most .001. Add radii upon subtraction. For a contrast $c$ and radius $r<|c|$ the angular allowance is $\arcsin(r/|c|)$. Independence between the two axes is unnecessary. This sampling premise is separate from reproducing a deterministic simulation.
* If $u$ is the unit lag factor of a single common line, the first interval alone bounds $|u^2-u^4|=2|\sin\arg u|>1.3933$. Thus even on this sublattice the two harmonics differ. The lag does not identify a frequency without an alias convention.

Independently decode unit vectors $x_i$ from the **calibrated** single-pulse angular probabilities as in [orientation.py](../../band/orientation.py). Their Gram $K$ is four times the slow projector of the booked generator $L_h=L/2$. The [separate rank test](../../band/readings.py) uses 7,035 pilot and 27,725 held signs, with conditional risk below .01. Reserve all 253,554 corrected ordered two-pulse trials on the three signed blades. Predict their probabilities $p$ from the single-pulse calibration and use $q$ for interchanging axes $(0,3)$ and $(1,2)$ with the other settings fixed. The weighted comparison
$$
 \sum (p-q)[k-m(p+q)/2]=169.7875
$$
has predicted means $\pm178.8125$ and Hoeffding allowance $\sqrt{\log(2000)\sum m(p-q)^2/2}=36.8665$ at risk .001. Here $m,k$ are trials and successes per setting. Together the three sampling allowances cost at most .012. These are held settings in an existing archive. They test the angular labels and hand, without measuring an ordered scalar product.

## Exact test and a minimal frequency extension

For the Wick prescription of **thm:normal-translation**, the ordered covariances are $W_A=4H^2$, $W_B=128\pi^2H^4$, $W_{AB}=0$ for Gaussian contraction $H$. Powers here are entrywise. If $H_{ij}(n)=K_{ij}z_n$, then the only lines are $2\theta$ and $4\theta$. A nonzero normal rotation of the two channels requires common temporal support. Angular projections, stationary linear history filters including the phase of [prop:history-filter](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex), and averaging identical independent copies do not create it. This exclusion concerns the one-line Gaussian identification. Higher positive frequencies, nonlinear operations or an independently read second channel change the premise.

One extra line suffices. Here is an operator realization conditional on access to synchronized replicas and the indicated ordered products. In the constant plus slow subspace write $g$ for the constant unit vector and $x_i$ for the slow unit vector. Put $X_i=|g\rangle\langle x_i|+|x_i\rangle\langle g|$. Evolution during the same booked exposures gives
$$
 \langle g|X_i(n) X_j(0)|g\rangle=K_{ij}z_n .
$$
This identity represents the calibrated contrast. The detector's separate marginal bits alone do not assert the product operation. On an independent double use $X_i\otimes X_i$, whose contraction is $K_{ij}^2 z_n^2$. Select ports $0,1,4,5,8,9$, one per line. Call the restricted Gram $G$, and write $P=\mathbf1\mathbf1^t/6$. Then
$$
 F=G^{\circ2}=2P+\tfrac45(I-P),\qquad
 T=F^{-1/2}=P/\sqrt2+\sqrt{5/4}(I-P).
$$
Take either the direct double or recombine its six angular outputs by $T$ before adding them to the single carrier. The respective pair Grams $C$ are $F$ and $TFT^t=I$. Center and sum independent replicas with factor $N^{-1/2}$. For any fixed ordered word, singleton copy indices vanish by centering, blocks larger than two contribute $O(N^{-1/2})$, and distinct pair assignments give the ordered Wick contractions. All single-copy operators are bounded. Thus the resulting Gaussian comparison has
$$H(n)=Gz_n+Cz_n^2.$$
This limit and the angular recombination are supplied operations. The finite record does not contain an increasing sequence of such experiments.

At the unique common harmonic $4\theta$,
$$
 W_A[4]=4 C^{\circ2},\qquad W_B[4]=128\pi^2 G^{\circ4}.
$$
Indeed the only contributing pairs have frequencies $(2,2)$ and the only quartets $(1,1,1,1)$ in units of $\theta$. Both blocks have rank six. The eight actual exposure labels give a finite algebraic filter. Form $V_{nm}=z_n^m$, $m=2,\ldots,8$. The nodes are distinct by irrationality of $\theta/(2\pi)$, so factoring $z_n^2$ leaves a full-column-rank Vandermonde matrix. Row $m=4$ of $V^+$ extracts the coefficient with absolute error at most $9.161\epsilon$ for maximum complex error $\epsilon$ on the eight **ordered covariances**. The clock bits are not these covariances.

The direct pair gives $W_A[4]^{-1}W_B[4]=32\pi^2 I$. The recombined pair gives $32\pi^2 G^{\circ4}$, with eigenvalues after dividing by $32\pi^2$ of $6/5$ on constants and $24/25$ on the five traceless quadratic modes. On even port functions $L_h=3(I-P)$ because each port sees one neighbour on each other line. Hence normalizing the ratio at the monopole gives exactly
$$
 P+\tfrac45(I-P)=I-L_h/15 .
$$
This is a finite relative dispersion with positive slope in $q^2=E^2-|p|^2$. Absolute gain, momentum scale and band extension remain to be calibrated. In particular the unscaled coefficients do not force $q_0=4\theta$ in exposure units. A second Gaussian averaging over independent completed Wick channels would be needed for the Gaussian bulk field by the copy route.

**First deciding comparison.** With the relative angular gains fixed independently, measure the ordered second and fourth contractions on the same eight lags for the constant and $(1,-1,0,0,0,0)/\sqrt2$ tests. Apply the common filter, then compare the ratio of $B$ to $A$ spectral weights in the latter test divided by the same ratio in the former. The two predictions are $0.8$ and $1$. Intervals of radius below $0.1$ separate their predictions. A common overall relative gain cancels. Neither the release nor this calculation supplies that ordered detector. The [regular scalar and diamond reconstruction](../continuum/README.md) further needs the regular patch limit, spatial and time calibration, ordered Gaussian comparisons and accessible translations over a full band. No clock rate for remote observers or gravitational geometry follows from this one harmonic.

## Replay

From the research repository root with Python and NumPy, using the retained counts and pinned detector table,

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.radial.identification
python -B -m "$pkg.identify" --check
python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true \
  model/candidate_laws/reciprocal_seam_v5/research/holography/radial/identification
```
