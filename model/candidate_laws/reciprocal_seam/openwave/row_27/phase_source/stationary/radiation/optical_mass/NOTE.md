# Can the clock and two bearings measure one mass?

**A two-count local measurement predicts a positive optical response. The same pilot's delay and bearing do not identify a common positive spherical mass in these finite records.** The clock comparison at different radii also distinguishes the stationary material response from gravitational redshift on the assumed clock dictionary.

[Propagation](optics.py) · [Numerical record](readings.json) · [Checks](test_optics.py) · [Standing source](../standing/NOTE.md) · [Spherical implication](../../../../../row_26/vacuum_release/retarded/cold/region/disk/causal/shell/LIGHT.md)

## One marked signal, two stations

Use the stationary radiation preparation with central excess magnetic variance one, expected total work 35.92372397 and the same period 1024. Use the same charged loop as in the standing experiment but distribute **one** encounter uniformly over the whole chart and counts 0 through 376. There are $N=395313152$ possible appointments. Enable this draw with probability $p$ on occupied and blank trials alike. All slopes below are with respect to $p/N$ at zero. Divide by $N$ for the slope per unit $p$. These are ideal ensemble derivatives. This experiment supplies a distributed material coupling.

On a triangular chart of unit face spacing let A have axial coordinates $(R,-R)$ and B have $(0,R)$. Their Cartesian positions are $(R/2,\mp\sqrt3 R/2)$. The angle at the centre is $120^\circ$. A launches both signs of a small electric circulation on its face on matched copies. B follows the derivative in signed amplitude of its magnetic mean and those of its six neighbours. Repeat with B emitting. Equivalently, tag both launches by independent signs and separate the two linear responses. Both exits of the charged loop enter.

Each station records its own duration from its own mark to the other mark's arrival. Averaging the two durations cancels constant clock offsets at matched rates. Use [c3 and c6](../../../../../../SPEC.md#declared-construction) to pair the comparisons and count local ticks. The exposures per tick of any separate [material hand](../../../../../../CLOCKS.md) would need calibration. No independent proper-time identification is made here.

For each leg take all samples through count 368 after launch. Use the [standing aperture and causal filter](../standing/NOTE.md#the-observations) with widths 32, 40, 48, 64 and 96. The delay is the derivative of the intensity centroid of the central signed trace. A second estimator projects the change onto minus the derivative of the blank trace. They agree for an undistorted translation in the continuous, untruncated limit. The local bearing comes from the signed trace and the six surrounding traces via the aperture's flux vector. At B, a turn toward negative horizontal direction increases the angle to the outward radius. We count that change as positive.

## Why one stationary draw suffices for this slope

Write $H$ for the face Laplacian, $h=1/3$, $\kappa=18$, $c=1/\sqrt6$, $V$ for the blank loop visibility at one turn and $w$ for the number of turns. Sample the standing magnetic excess variance $v(x)$ from the [measured source prescription](../standing/modes.py). The free signed pilot $b$ starts at zero with $b_1=-hH\delta_A$. A loop encounter at $x,n$ changes the current relative to the blank by $-\chi(x)b_n(x)$ in the weak pilot derivative, where
$$
 \chi(x)=\frac{w^2 V^{w^2}}{2\kappa}
 \left[1-e^{-w^2v(x)/(2\kappa^2)}\right].
$$
This follows by averaging the two signed sine responses over the free Gaussian field. The blank loop response cancels in the derivative in appointment probability because both baseline traces at zero probability are the same. Summing the effects of all possible encounters gives
$$
 \Delta_n^2 b=-h^2 H b,\qquad
 \Delta_n^2 d=-h^2 H d+h H(\chi b),\qquad d_0=d_1=0.
$$
Here $d$ is the summed contrast. No repeated encounter or feedback approximation enters that derivative. If $G$ propagates a unit electric circulation, each term is a product $-G_{Bx}\chi(x)G_{xA}$ with a time convolution. Reciprocity follows by symmetry of $G$ and reindexing the time sum. Thus the reverse aperture also tests the emitter end of this reciprocal transfer. Reflection about the horizontal interchanges the two stations in all three angular preparations here. The measured two-end bend change is twice B's angle change. The checks propagate both directions on a smaller patch and independently sum the individual hits using Fourier kernels.

The farthest receiving neighbour lies within graph radius 65. Every encounter contributing to the signal at count $n$ lies at radius at most $65+376-n$. Its source past stays strictly inside the preparation cutoff 448. This proves stationarity of the variance there even for the later mark. The 520-square propagation array needs no boundary data since a path leaving it and returning to the aperture requires more than 368 steps.

## A separate local ruler

On calibration copies at each endpoint use a **unit** signed circulation. At count one its own magnetic trace is $b_1=-6h$. Place a loop there at this count alone. The change in the count-two trace is
$$
 d_2=-6h\,\frac{wV^{w^2}}2\sin(w b_1/\kappa)
       [e^{-w^2v/(2\kappa^2)}-1].
$$
Thus $\chi=d_2 w/[6h\kappa\sin(w b_1/\kappa)]$ can be read without the long path. For a constant local response the wave symbol varies as $4\sin^2(\omega/2)=h(h-\epsilon\chi)\lambda$ to first order in the contrast $\epsilon$. The long-wave slowness changes fractionally by $\chi/(2h)$. The corresponding tangential optical radius correction is $e_R=R\chi(R)/(2h)$. Treating it as a local radius uses a wavelength long compared with the lattice but short compared with the variation scale. The two-count result itself requires no such scale separation.

The [horizontal variance prediction](../standing/NOTE.md#from-the-local-magnetic-excess-to-both-optical-readings) gives $D=0.65840434$ for the coefficient of $1/r$. The isotropic leading prediction for $e_R$ is then $a=w^4 V^{w^2}D/(8h\kappa^3)=0.00058533058$ for two turns. The three measured $e_R$ are 0.000584894, 0.000585137 and 0.000585217. This comparison uses no flight data. It does not assume that a finite triangular ensemble is spherically symmetric along the whole chord.

## Invert the spherical prediction

Let $s=\sqrt3/2$, $L=\operatorname{atanh}s$. With optical slowness $1+\epsilon a/r$ the direct ray gives $c\,\delta t=2aL$ at fixed chart coordinates by integrating along the straight chord. Its transverse gradient gives $\delta\beta=2a\sqrt3/R$. To compare at fixed circumference, subtract $2s e_R$ from the change in chord length. More generally a lapse $1-\epsilon\nu/r$ subtracts $2s\nu$ from the local clock length and a spatial scale $1+\epsilon\mu/r$ adds $\mu$ to the physical radius. At fixed physical radius these corrections combine to $2s(\nu+\mu)$, exactly the same subtraction for $a=\nu+\mu$. The two optical readings alone cannot separate them.

In the pressure-free static shell comparison $\nu=\mu$. Test its prediction $\mu_*=a/2=0.00029266529$ by forming the two estimates
$$
 \mu_t=\frac{c\,\delta t-2s e_R}{4(L-s)},\qquad
 \mu_\beta=\frac{R\,\delta\beta}{4\sqrt3}.
$$
This inversion assumes the direct-ray interpretation of the centroid and aperture, the local radius correspondence, and the clock dictionary. The point-pilot propagation above uses none of the spherical equations.

| Radius | Filter width | Delay in ticks | B turn in microradians | $10^6\mu_t$ | $10^6\mu_\beta$ |
|---:|---:|---:|---:|---:|---:|
| 32 | 40 | 0.005391 | 3.62 | 658.61 | 33.41 |
| 48 | 40 | 0.004194 | 22.63 | 387.41 | 313.52 |
| 64 | 40 | 0.004146 | 17.56 | 376.36 | 324.44 |
| 32 | 96 | 0.001690 | 106.02 | −179.25 | 979.36 |
| 48 | 96 | 0.002039 | 20.90 | −100.36 | 289.56 |
| 64 | 96 | 0.004586 | −12.73 | 476.01 | −235.22 |

All fifteen radial centroid delays are positive. Every radius also has a filter with an outward turn. At radius 64 and width 40 the raw delay and angle are 1.098 and 1.109 times their respective leading predictions. At width 96 the ratios are 1.214 and −0.804. The corresponding slopes in the probability of the single draw at width 40 are $1.049\times10^{-11}$ ticks and $4.442\times10^{-14}$ radians per unit probability. A direct measurement would require resolution on those scales. The broad signal includes diffracted and delayed contributions. A stable direct ray cannot be inferred by selecting the most favourable filter. One turn reduces all radius-64 delays by a factor above 14. At width 96 the equal-work angular controls −1 and +1 return opposite turns on the same aperture. Blocking the encounter removes the contrast.

## A clock check without an angle or a ruler

Move A to radius 32 and keep B at 64. Compare launches eight A ticks apart on matched copies. Stationarity translates the whole marked response by eight B ticks, including its distortion. This is a translated trace calculation using the stationarity proof above. The width-64 centroids are 241.712662 and 249.712662 with identical delay derivatives 0.00494045. Thus the log frequency ratio changes by zero. If these ticks were both static proper clocks in the proposed pressure-free exterior, the derivative would instead be $\mu_*(1/64-1/32)=-4.57290\,10^{-6}$. This discrepancy follows already from the paired schedule and stationary response. It diagnoses the clock identification on this experiment. It leaves open a different physical clock.

The underlying reason for the distinction is general. For a stationary linear transfer in paired equal-rate clock units, the observed separation of any two identical translated marks is unchanged, regardless of the response kernel. Delaying and redirecting the pilot through such a transfer cannot create differential clock rates. A common positive mass on the pressure-free interpretation needs independent evidence for the relative rate, even if a narrow beam recovers the leading chord comparison.

The comparison establishes a material optical response in an extended standing bath, with an independently calibrated susceptibility. It supplies neither an empty spherical exterior nor a universal coupling to compact work. The finite sign changes do not decide a separate geometric-optics limit.

From the RER root run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass
python3 -B -m "$p.optics" --verify
python3 -B -m pytest -q -p no:cacheprovider "$p.test_optics" --pyargs
~~~
