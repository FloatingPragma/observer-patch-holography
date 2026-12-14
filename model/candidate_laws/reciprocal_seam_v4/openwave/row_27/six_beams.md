# The source measurements do not give optical distances

**All three independent changes survive at the receiver. None of their nonzero linear combinations acts like the proposed distance on a flat reference ray with equally spaced stations.** For the central source a finite trial also fails without assuming equal station spacing. The test allows a separate fixed efficiency for every directed pair.

[Computed changes](six_beams.json) · [Calculation](six_beams.py) · [Checks](test_six_beams.py) · [Rank certificate](../row_26/SixRadii.lean) · [Optical inequality](beam_chain.md)

## 2a · Measure both directions

Use the [six-holder experiment](../row_26/six_radii.md) on 288–291–290–481–483–480, indexed from zero. Start at the reference of six independent uniform colours. On separate copies replace each sender by a tag or a blank ahead of the first active contact in the desired direction. Read the receiver after one continuing record per traversed link. Take C = 3(tag hit probability − blank hit probability)/2. The reference value is 2⁻ⁿ at separation n, since each fresh uniform input halves the contrast. All readings are from stationary preparations. These endpoints and contact counts alone supply no physical length.

Test a single regular beam through the stations in order. Assume no conjugate point, the same static ray in both directions, and a shear-free reference. Allow changes in shear, station gains and path lengths. Try a distance proportional to (Cᵢⱼ Cⱼᵢ)^(−1/4), allowing endpoint factors that vary across preparations and arbitrary pair factors fixed on the reference. This is the inverse-area hypothesis with directional measurements combined. The same tests apply to any fixed positive power of that distance.

## 2b · A finite test on the central launch

Write Dᵢⱼ for the square root of the absolute transverse area per initial angular area, with the common affine calibration of the [regular beam comparison](beam_chain.md). On 0,2,3,5, any such beam satisfies

    Z = (D₀₂D₃₅ + D₀₅D₂₃)/(D₀₃D₂₅) ≤ 1.

The two summands are positive and total one at the shear-free reference. Each station occurs once on top and once below in either summand. Take ratios with the reference to cancel the fixed factors as well.

Admit the same central preparation as in the [fourth signal](../row_26/fourth_signal.md), with t=1/128 times the inner minus dephased arm added to the reference. The registered relative contrasts on 0→3 and 5→2 are 1+5t/16 while the reverse contrasts stay one. Both 0↔5 directions give 1+3t/32. The other factors of Z are unchanged. Under the inverse-area identification the two summands therefore scale by

    √(1+5t/16),      √[(1+5t/16)/(1+3t/32)].

Both are above one. The measured probabilities would require Z > 1.00070 even allowing .000001 absolute error per raw probability on each trial. The test uses the worst ends of all intervals, including rounding. This is a resolution requirement, not a claim about the number of sampled trials. The strict sign survives any common positive power of the proposed reader. This failure uses no value of the gravitational coupling, no chosen distance ratios and no bound on contact delays.

## All three directions at a flat, equally spaced reference

Now take Dᵢⱼ proportional to j−i at reference up to endpoint factors. For any ordered four stations the same inequality saturates at that reference. Every signed preparation direction in the [three-dimensional marker family](../row_26/six_radii.md) is possible for small amplitudes of either sign because the reference has full rank. Hence Z′ must vanish if the identification holds in a neighbourhood.

Use the mean fractional change of the two directed contrasts. The receipt multiplies these coefficients by 64. For each product in the numerator or denominator add its two coefficients and multiply by its reference length product. Subtract the denominator term from the sum of the numerator terms. For 0123, 0124 and 0125 the resulting equations, divided by 12, 24 and 24 respectively, are

    −19o + 20m + 7i = 0,
    −21o −  4m +  i = 0,
    −39o − 42m −43i = 0.

The determinant is −17824. [Lean](../row_26/SixRadii.lean) checks the zero solution. A genuine constant-curvature first variation proportional to squared separation, plus any sum of station terms, passes all fifteen identities. Changing just one distance need not pass.

The experiment excludes a conversion of these strengths into regular beam areas on the stated domains. It still permits a measured material contribution to transmission, distinct optical paths, a different reference or an independent spatial ruler. A common optical metric, clock comparison and bent bearing have yet to be derived. The [predicted clock and bend slopes](../row_26/six_radii.md) are conditional on a separate spatial calibration.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.six_beams"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_six_beams"
~~~
