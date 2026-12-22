# 2b · The 17 synchronous pairs on the Chime II pulse panels

**Historical follow-up, 18 December 2026.** Three coordinates predict the repeated ranges with 3.28% relative error, compared with 13.49% in two. This is evidence for a useful three-coordinate description of a **chosen pairing of reports**. The measurement used extra launches after settlement. The timing data leave both the reference clock and the physical interpretation of the third direction open.

[Acquisition](paired_acquire.py) · [Five panels](paired_data/) · [Paired responses](paired.py) · [Range and clock analysis](survey.py) · [Numbers and hashes](survey.json) · [Regression tests](test_paired.py)

## What was paired

All five panels start from [one 5,120-home load history](pulse_data/home.json), seed 1805, settled in 409 passes. Each panel uses 16 new thermal preparations. Each preparation has 2,048 comparison rounds, followed by position readings at release counts 0 through 40. The common count table includes every home's acknowledgements. The archive retains preparation summaries and a digest, plus all the position readings. It cannot replay each preceding comparison from that digest.

Two teams use seven sites each on patches whose central corners 582 and 608 are 42 links apart. The sites are corner addresses, distinct from home IDs. Each team compares its signed reports with the other team at matched local counts. The primary panel and independent repeat launch at count 0. The other panels launch at 10, 16 and 22. Each launch comes just after the reading at that count. Fourteen orthogonal balanced sign columns encode simultaneous impulses of magnitude 131,072. Multiplying by a launch column, summing over trials and dividing by 16 times the amplitude gives its measured response after baseline subtraction. The primary and repeat panels' largest reported response across arms is 0.0000154. The finite arms are on one sphere. Small cross response alone does not establish independence.

### Correction to the preliminary list

The preliminary 15-pair result is invalid. The [paired-report proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1381) matches $s=t+x$ on both arms. With the same launch age the two longitudinal coordinates must agree. In the supplied triangular chart $x=i+j/2$ in lattice units. Both arms use the following labels.

| Site | Axial label $(i,j)$ | $x$ | Corner on A | Corner on B |
| ---: | ---: | ---: | ---: | ---: |
| 0 | (0,0) | 0 | 582 | 608 |
| 1 | (2,0) | 2 | 102 | 127 |
| 2 | (−1,2) | 0 | 1790 | 1955 |
| 3 | (1,−2) | 0 | 2504 | 2531 |
| 4 | (−2,0) | −2 | 104 | 129 |
| 5 | (1,2) | 2 | 1791 | 1956 |
| 6 | (−1,−2) | −2 | 1882 | 2062 |

The three classes are {0,2,3}, {1,5} and {4,6}. Each permits every ordered pair within the class, one site per arm. This gives $3^2+2^2+2^2=17$ joint addresses and 136 unordered range comparisons. In particular (5,6) and (6,5) have opposite longitudinal coordinates. They enter only the [shifted-age clock test](TRANSPORT_CLOCK.md), where opposite time shifts compensate their positions. The [reader](paired.py) checks exact equality with the legal synchronous set. All numbers here use that corrected set.

The alignment, chart, shared unit, launch correspondence and equal arm weights are supplied. In the limiting proposition the weights are ratios of measured null momenta. These coded pulses did not establish those ratios or equality of summed phase on an open band. At equal weights the proposed coordinates are $X=x$, $Y=(y_A+y_B)/2$ and $Z=(y_A-y_B)/2$. The matching prescription is what permits two independently varying transverse labels.

## A range test on a fresh panel

The [four-step signed aperture](APERTURE.md) uses the supplied incidence matrix $K=B^TB$ to form weights $(I+4K/8)(I-K/8)^4$ on each detector. For the range test smooth the response over count with a Gaussian of standard deviation three. These choices used finite pilots as recorded in the [plan](PLAN.md). For each arm let $G_{ij}(t)$ be its response at detector $j$ to launch $i$. Estimate squared range by averaging

$$
t^2\left(1-\frac{G_{ii}(t)G_{jj}(t)}{G_{ij}(t)G_{ji}(t)}\right)
$$

over counts 18 through 28. This inverts a proposed timelike response proportional to $1/\sqrt{t^2-d^2}$, with reciprocal launch and detector factors canceled. It is a model-based range. Average the two squared ranges for a joint comparison. Under the supplied matching this gives $\Delta X^2+(\Delta y_A^2+\Delta y_B^2)/2=\Delta X^2+\Delta Y^2+\Delta Z^2$ for ideal planar ranges. This explains why matching matters in the dimension test.

Initialize by centering the primary squared distances, then fit coordinates by least squares on ordinary ranges. Keep those coordinates fixed on the repeat. Error is the norm of the 136 range residuals divided by the norm of the measured ranges. Each entry reuses detector data. The repeat measures the same addresses in fresh preparations.

| Coordinates | Primary | Repeat |
| ---: | ---: | ---: |
| 1 | 29.61% | 29.64% |
| 2 | 13.48% | 13.49% |
| 3 | 3.34% | 3.28% |
| 4 | 3.34% | 3.28% |

The Gram matrix of displacements from (0,0) to (1,1), (2,2) and (2,3) has eigenvalues 17.39, 18.89 and 22.28. The full centered Gram matrix also has a negative eigenvalue near −19.66. No exact Euclidean embedding fits every measured range. The numerical comparison uses one initialization per dimension and supplies no global optimum certificate.

Without least-squares refinement the three-dimensional repeat error is 5.48%. It changes to 9.14% without temporal smoothing and 3.35% at width two. On the seven identical-label pairs alone this same direct embedding gives 5.76% in two dimensions and 5.87% in three. These are controls on the detector and pairing, separate from the table.

## What the clocks resolve

The mean same-site response at ages 16 through 32, without temporal smoothing, fits a power of age with exponent −0.925 on both panels. Its relative error on the primary is 1.97% for inverse age and 19.60% for a constant. Different sites give exponents from about −0.76 to −0.97. The three later launch panels compare each same-site response at count 40 with its response one count after launch. The mean ratio grows by a factor 1.591 from launch 10 to 22. The ideal inverse-delay ratio is 30/18.

The separate arrival test uses the first unsmoothed central response above 0.037 at each receiver. The eight tested directions in [the survey](survey.py) register travel times of five or seven counts, identical on each of the three launch panels. The RMS difference from the three-coordinate fitted ranges is 0.592 counts. Thus the measured separation of successive arrivals divided by launch separation equals one on raw counts. These are matched trials, with no continuous source or single travelling observer.

As a second clock, calibrate rates from the repeat panel's same-site response divided by the one-count response. Combine arms by averaging periods. With the age measured back from count 40, the receiver-to-emitter interval ratios on those same records are 1.231 to 1.486. With age measured forward from release they are 0.680 to 0.797. Using actual arrival counts in the terminal inverse-delay formula gives 0.75% RMS relative discrepancy over 24 comparisons. Substituting the fitted ranges gives 3.46%. For both numbers the residual is the measured interval ratio divided by prediction minus one.

**Physical de Sitter remains unresolved.** The terminal clock requires a supplied future reference. Equal-delay tests give no preference for that time orientation. The [clock comparison](TRANSPORT_CLOCK.md) changes the period by up to 16.27% on alternative representatives of a proposed joint event. The [translation test](BAND.md) does not identify this paired depth with normal displacement of the two field channels. The [delivery order](ORDER.md) and [plane clock ambiguity](CLOCK.md) leave independent identification of physical clocks and shared light paths open.

Recompute without writing the saved data from the repository root.

```sh
python -m model.candidate_laws.chime_v2.survey
python -m pytest -q model/candidate_laws/chime_v2/test_paired.py
```
