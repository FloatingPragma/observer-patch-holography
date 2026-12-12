# What does observer 228 mean by mass?

Give a tagged packet the same small calibrated impulse in opposite directions. Ask every possible receiver where the tag arrived after the same exposure. The change in mean velocity per unit impulse is the **inverse inertial mass** along the surveyed direction. This comparison works even where a weak gravitational pull would be too small to resolve.

The [earlier packet study](../band_drift/README.md) used two work measurements to infer recoil. The [stationary ring study](../../../row_02/electron_weighing/INERTIA.md) measured a dipole spectrum. Here the observer obtains inertia from **four terminal counts at one kick magnitude** and predicts a separate free displacement. The charge, spectrum, diagonal energy and earlier work readings never enter the inverse.

[Simulation](measure.py) · [Count banks](readings.json) · [Independent checks](test_mass.py)

## One impulse setting and two hop lengths

Use the complete Level 4 chart of release **20261203-electric-seams-v1**, seed 2026120113, manifest SHA-256 **dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a**. The archive supplies the contacts. All acquisitions here are simulated. Observer 228 collects every terminal report around face 21. Use the [same real packet and Gauss dressing](../band_drift/README.md#who-measures-the-packet) in an upper-single background. The developed radial coordinate $Y$ has increments of magnitude $\ell=\sqrt3/6$ or $2\ell$ in face pitches. The electric field step is parked during this experiment. Keep all field outcomes. No projection onto a final vacuum is needed.

The [exchange generator](../README.md#what-is-measured-and-what-is-supplied) supplies the common hopping coefficient $-1/2$. The isolated unlike-stock hand defines one exchange exposure by a gap of one radian per unit. At a half exchange, exposure $\pi/2$, either endpoint of a sharp input is equally probable. This calibration is supplied. A commissioned phase imprint multiplies the amplitude at $Y$ by $\exp(ikY)$, with $\theta=k\ell$. This sets momentum in phase radians per pitch. No independent mechanical momentum or conversion of exchange exposure to proper seconds is assumed.

1. On each copy choose uniformly among the three parallel bond matchings. Every possible initial address belongs to one selected edge. Two matching directions have the short height jump and one the long.
2. Apply a half exchange on that matching. The receivers report the jump class $j=1,2$ and whether the tag ends on its high or low endpoint. Take both signs of $\theta=\pi/3$.
3. Let $S_j^\pm$ be the fraction high minus the fraction low **among all copies of that sign**, counting a different jump as zero. Then
$$
 A_j=\frac{3(S_j^+-S_j^-)}{4\sin(\pi/3)},\qquad
 v(k)=\ell[A_1\sin\theta+2A_2\sin(2\theta)],\qquad
 m_{\rm imp}^{-1}=\ell^2(A_1+4A_2).
$$

Indeed on an edge with real opening amplitudes $a,b$ and unread electric overlap $F$, the half-exchange high probability is $(a^2+b^2)/2+abF\sin(j\theta)$. The low probability has the opposite cross term. Thus $A_j$ is the sum of $abF$ over edges of that height. The two positive sines are equal at this kick. The full simultaneous exchange work above the unkicked copy is $\sum_j A_j(1-\cos j\theta)$, whose derivative is the initial velocity by $i[H,Y]$. Its curvature gives the inverse mass. Separate bins are essential at this setting, since the unweighted total gives only $A_1+A_2$.

## A different kick and a free interval

Use fresh copies at $\theta=\pm\pi/12$ with all available material contacts open. After exposure $\tau=1/512$ take the difference of mean heights and divide by $2\tau$. No measurement occurs during that interval. The [path sum](measure.py) uses the signed electric displacements of all histories through three hops. It combines amplitudes with their exact c5 overlap before tracing over the field. Each pair ending at the same owner has the same final longitudinal dressing. The calibration uses isolated parallel exchanges while this test uses all three directions simultaneously.

| Tag and width | Impulse mass interval | Forecast initial velocity | Signed free reading |
| --- | ---: | ---: | ---: |
| Lower, 5.25 | 4.19511–4.19687 | 0.208777–0.208864 | 0.208829 |
| Double, 5.25 | 4.19500–4.19676 | 0.208782–0.208870 | 0.208788 |
| Colour, 5.25 | 4.11233–4.11402 | 0.212981–0.213069 | 0.213042 |
| Vacancy, 5.25 | 4.10216–4.10384 | 0.213509–0.213597 | 0.213527 |
| Lower, 2.25 | 4.69537–4.69757 | 0.186523–0.186611 | 0.186558 |

All eight forecast intervals cover the separate free readings after propagating the bounds below. The interval for inverse mass after dephasing the opening is $[-0.0000501,0.0000493]$. In that control every initial position has the same probability as before. A phase kick leaves such a mixture unchanged, so this reader cannot assign a finite mass.

**What is being weighed?** The mass belongs to the prepared excitation on this ruler and exchange clock. Changing its width at fixed stock changes its response. The double and the lower give the same impulse mass even though the declared load term adds 24 to the double's local phase energy. On this launch any common diagonal shift cancels from every compared velocity. An isolated gap used to set the hand cannot resolve that offset. With physical action unit $\hbar_*$, time per exposure $T_*$ and length per pitch $L_*$, the conversion would be $m_{\rm physical}=m_{\rm imp}\hbar_* T_*/L_*^2$. A rest energy requires a further common energy reference or an independently established mass shell. Universal passive acceleration and the stress sourcing an exterior signal are further comparisons. See the [force and clock controls](../band_drift/README.md#what-would-a-common-clock-predict).

## Error accounting and replay

The 36- and 204-owner banks have $2^{32}$ simulated trials per kick sign for the endpoint detector and $2^{48}$ per sign for the held release, seed 20261212. Each four-bin array is ordered short high, short low, long high, long low. The held bins are differences of counts at each integer height from 0 to 48 in units of $\ell$. Use Hoeffding half-width $\epsilon(n)=\sqrt{\log(256/0.01)/(2n)}$ for each mean rescaled to a unit interval. A union bound across at most 128 means gives at least 99% simultaneous coverage under this sampling model. The error on each $A_j$ is at most $3\epsilon(2^{32})/\sin(\pi/3)$. The signed release sampling allowance is $48\ell\epsilon(2^{48})/\tau<0.000953$. These are simulated samples of ideal probabilities. They supply no precision estimate for a laboratory apparatus.

The centered ruler has norm at most $R=24\ell$. Through three hops the diagonal material terms are common to every history. The hopping norm is at most $3/2$ by degree and unitarity, including all field writes. In the interaction picture of the diagonal the omitted amplitude is at most $r=(1.5\tau)^4/4!$ by iterated Duhamel expansion. Normalizing the truncated probabilities gives a velocity error at most $2R(2r+r^2)/\tau<4.36\times10^{-8}$. For a bound on the finite-time difference from the impulse velocity, retain the product terms through total order two. The remainder through order three in the expectation is bounded by $R(3\tau)^3/6$ by the paired amplitude coefficients. Equivalently, use the third nested commutator for the constant-diagonal hopping Hamiltonian. Opposite kicks conjugate the opening amplitudes and the electric overlaps are real, so the quadratic term cancels. The allowance after division by time is $27R\tau^2/6<0.000119$. The bounds exclude floating arithmetic, calibration drift and preparation error.

From the RER root with the Level 4 release available run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.recoil_mass.measure --verify
python -B -m pytest -p no:cacheprovider -W error -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/recoil_mass
~~~
