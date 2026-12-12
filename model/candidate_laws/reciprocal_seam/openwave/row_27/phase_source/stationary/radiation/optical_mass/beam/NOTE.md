# A timed plane mark through the full standing pattern

**The pulse arrives later and turns inward across all four ranges and four ordinary filter widths.** A separate two-count test measures the response of each face in the slab. The [direct-ray proof](LIMIT.md) takes these local measurements through the actual triangular wave recurrence to the centroid and direction of the same mark. It needs no assumption of circular symmetry or prescribed path of a ray.

This is a stationary radiation bath and a commissioned charged encounter. The result concerns propagation through that apparatus on the observers' paired record clocks. A common gravitational response and a source-dependent proper-clock calibration remain open.

[Source](../../standing/NOTE.md) · [Point-pilot comparison](../NOTE.md) · [Measurement](compare.py) · [Readings](readings.json) · [Checks](test_beam_source.py) · [Collider wave calculation](https://github.com/muellerberndt/large-defect-collider/tree/2c6342f6717bbaa5da949ca62cedbbd6eed61146/science/standing_beam)

## Who compares what

Use the same freely advancing standing preparation centred at A on a chart of period 1024 with a crop of 448. Its central excess flux variance is one. The total work measured on calibration copies is 35.92372397. Keep this preparation fixed. At record zero, row S at axial $j=-R$ launches a uniform signed electric circulation on its faces. Compare opposite signs in the small-amplitude limit. The two launches are on matched copies. The amplitude derivative identifies this particular signal even in the presence of the background.

At $j=R$ the reference receiver B at $i=0$ is at Cartesian $(R/2,\sqrt3 R/2)$. Its distance to A is $R$, the blank impact is $R/2$ and the path length is $\sqrt3 R$. Neighbours on B's row at axial index $i$ have horizontal offset $i$. They record the signed magnetic trace on their own counts 0 through 352. Pair with the launch under c3 and count each station's committed records under c6. At the largest aperture the furthest receiver has graph distance at most 96. Any contributing hit at count $n$ has radius at most $96+352-n$. Its past lies inside the crop. This proves stationarity wherever it is needed for the finite calculation.

A single [charged loop](../../../held/NOTE.md#what-the-charged-tag-does) may encounter the wave before a field comparison. Use the same draw on occupied and blank radiation trials and keep both exits. Choose uniformly over the 353 counts and sites with $|2i+j-R|<2R$ in the following slabs.

* For $w=2$ take $|j|<R$ and two laps by a colour among neutral uppers.
* For $w=4$ take $|j|\le R$ and one lap by a colour among identical lowers. The swap writes the charge difference four. The lower has the same weak phase as the upper under the paired port pulse. Thus both routes of the splitter give the same relative phase as in the loop calculation with winding times charge difference four. The six ring sites and one external neighbour can hold one colour and six lowers, with 17 balancing colours parked elsewhere. Use a common longitudinal minimum. Return the tag and keep the alignment of all spectators. Averaging the three external choices does not change the closed write. The response here uses the loop alone, with no added clock exposure.

All quoted slopes are per unit probability **per face and count** at zero exposure. To get the derivative in probability of the single draw, divide by the recorded number of slots. These slopes need no multiple-hit approximation. A source-dependent change in the blank loop signal cancels by signed subtraction. The loop response to the pilot on the unoccupied reference is included on both sides of the derivative.

## Independent measurements

Measure $\chi$ on separate copies by the [local two-count test](../NOTE.md#a-separate-local-ruler). The first unit circulation gives $b_1=-6h$ at home. One local encounter changes the second signed reading by $d_2$. With $h=1/3$ and $\kappa=18$ the calibrated coefficient is
$$
 \chi=\frac{w d_2}{6h\kappa\sin(w b_1/\kappa)}.
$$
The replay calculates this from the actual finite standing modes and the two-exit sine response. It supplies this coefficient to the propagation step at every permitted contact. Along the central ray, all exact face centres have $j=-R,-R+2,\ldots,R$ and $i=(R-j)/2$. For both settings at these four radii every measured $r\chi/(2h)$ divided by the independent horizontal coefficient $a$ is between 0.9983 and 1.0000. The supplied chart weights and the centre calibration enter $a$. The observed delay and angle do not.

The Collider calculation advances the signed free mark $b$ and the response $z$ to the summed currents $-\chi b$. Use all samples after the causal filter $[1-(2n/d-1)^2]^6$ on $0\le n\le d$. With $W_i$ proportional to $[1-(3i/R)^2]_+^6$ normalized to sum one, write $z_0=\sum W_i z_i$ and $z_1=\sum i W_i z_i/\sum i^2 W_i$ for the filtered trace and transverse slope. The filtered blank $y$ is uniform along the aperture. The reported derivatives are
$$
 \bar n=\frac{\sum n y_n^2}{\sum y_n^2},\quad
 \delta T=\frac{2\sum (n-\bar n)y_n z_{0,n}}{\sum y_n^2},\qquad
 \delta\theta=-c\frac{\sum \dot y_n z_{1,n}}{\sum\dot y_n^2},
 \qquad c=1/\sqrt6.
$$
The centred time difference uses one-sided endpoints. A tilt toward positive horizontal displacement delays the mark there. The array therefore reads negative for an inward turn. This detector measures a transverse phase slope relative to the plane launch. The first causal arrival need not change.

| $R$ | $w=4$ slots | Width 48 delay in counts | Width 48 turn in radians |
|---:|---:|---:|---:|
| 40 | 2,272,967 | 0.0278013 | −0.00125703 |
| 48 | 3,269,839 | 0.0312502 | −0.00076699 |
| 56 | 4,447,447 | 0.0354492 | −0.00045967 |
| 64 | 5,805,791 | 0.0388600 | −0.00029533 |

At $R=64$ these require resolution of $6.69\times10^{-9}$ counts and $5.09\times10^{-11}$ radians per unit draw probability. These are ideal ensemble predictions. The independent link-field replay checks the signs and contributions of both terminal rows. Mirroring the profile flips the tilt and leaving the loop off removes both changes.

## Range, frequency and scope

All 32 combinations of the two instruments, four ranges and widths 32, 48, 64 and 96 have the same delay and bearing signs. Their magnitudes vary. The tilt magnitude divided by the narrow-ray prediction spans 0.736 to 2.808. Blocking encounters within $R/4$ of A at $R=64,w=2$ reduces the width-96 tilt by more than tenfold. In exploratory checks a different filter selecting a narrow band also reversed the sign. The [retained control](test_beam_source.py) multiplies a width-112 filter by $e^{-0.38in}$, combines both quadratures and obtains $+5.05\times10^{-6}$ radians at $R=40,w=2$.

In the [specified long-wave limit](LIMIT.md), $a=0.000585331$ for $w=2$ and $0.006042902$ for $w=4$ using the finite blank visibility. Normalize the delay by $2a\operatorname{atanh}(\sqrt3/2)/c$ and the turn by $-2\sqrt3 a/R$. The finite relative aperture gives limiting ratios 1.01244 and 1.03420. Narrowing the aperture afterwards gives 0.999783 and exactly 1. The contour anisotropy is included. This is a propagation result for the prepared encounter. It makes no claim that an observer's proper rods and clocks implement this index or that the same response exists in empty space.

From the RER root with the Collider checkout alongside it run

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.beam
python3 -B -W error -m "$p.compare" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$p.test_beam_source" science.standing_beam.test_beam
~~~

The receipt uses Collider `science/standing_beam/beam.py` (SHA-256 `bbb81902300dcc1dc38121b6c7698d31a2eef4afd4f3cee48078b4ce14f3648d`).
