# What do two observers measure when only their correlation changes?

On the 80-observer Reciprocal Seam sphere, two observers compared the inventory that reached them. Moving from independent source orientations to three-quarters agreement **halved the variance of their combined deliveries**, from 1/2 to 1/4 squared stock units. The mean stayed at one transferred unit. The same records support a joint modular reading whose sign depends on the prepared reference. [Four-word replay](overlap_meter.py) · [Results](overlap-meter.json)

## Shared observations

Observer 13's journal identifies the orientations of seams 0–16 and 1–25. The four preparations have weights 4, 4, 4, 4 in the independent portfolio and 6, 2, 2, 6 in the correlated portfolio, out of sixteen. These weights were chosen by the experimenter. At exterior observers 3 and 66, $X,Y$ indicate a strict service confirmed by both ends of its seam. The signed change in each station's stock independently verifies the transfer. When both services occur, four different endpoints attest to them. [Native four-preparation records](../row_26/boundary-survey-records.npz) · [Provenance and disjoint pairs](../row_26/BOUNDARY_SURVEY.md)

| Reading at 3 and 66 | Independent portfolio | Correlated portfolio |
| --- | ---: | ---: |
| Probability that observer 3 receives a unit | 1/2 | 1/2 |
| Probability that observer 66 receives a unit | 1/2 | 1/2 |
| Probability both receive a unit | 1/4 | 1/8 |
| Probability either receives a unit, including both | 3/4 | 7/8 |
| Mean combined inventory received | 1 | 1 |
| Variance of combined inventory received | 1/2 | 1/4 |

Inclusion–exclusion gives $X+Y=(X\lor Y)+XY$ on every preparation. The two probability shifts cancel in the mean inventory. Any additive tariff $f(X)+g(Y)$ has the same expectation in both portfolios because their single-station marginals agree. Its fluctuations can reveal the comparison. A second pair, observers 12 and 66, gives the same unsigned transfer counts. On the preparations where observer 3 received a unit, observer 12 sent a unit across a different seam. In the 12–66 pairing the combined *signed* inventory change averages zero in both portfolios and its variance rises from 1/2 to 3/4. Both comparisons use the same four preparations and share observer 66.

## Modular reading and work

Freeze a faithful two-bit reference distribution $p_*$. Subtract the two local modular observables from the joint one to obtain the classical score

$$
K_{\mathrm{int}}(x,y)=-\log\frac{p_*(x,y)}{p_{*,X}(x)\,p_{*,Y}(y)} .
$$

In source-word order 00, 01, 10, 11, the change in expectation of any fixed reading $W$ is $(W_{00}-W_{01}-W_{10}+W_{11})/8$. For $K_{\rm int}$, the three-quarters reference gives $-\log(3)/4=-0.274653$ nats. Freezing the independent reference gives exactly zero and freezing the one-quarter-agreement reference reverses the sign. This is a finite difference in the expectation of one frozen modular observable. The independently computed entropy drop of 0.130812 nats is a different observable. [Entropy and reference preparations](../row_26/README.md)

An independent work or recoil detector at fixed geometry can use the same four preparations. Its mixed difference cancels all separate single-service contributions. Expressed in service-bit order, the predicted change is $-[W_{11}-W_{10}-W_{01}+W_{00}]/8$, since service at 66 reads the complement of the second source orientation. The measured one-unit-per-transfer count has zero mixed difference. A physical work comparison would measure this mixed difference in independently calibrated energy units, with an ordinary-source calibration on the same domain.

**Evidence for OW-19.** This experiment establishes shared correlations invisible in separate one-bit distributions, a nonzero modular contrast on a specified joint reference, and a fluctuation signal in actual local transfers. Assigning the OPH overlap an extra gravitational source requires the repair-selected physical reference, independent normalized stress including pressures and fluxes, conservation, the common gravitational coupling and Einstein premises on the same proper regions. The official row separately asks for a stable, neutral, massive state. The charge, rest mass and dynamical stability of such a state remain unmeasured in these preparations. Row 19 stays open. [Dark-sector theorem](../../../../../cosmology/oph_dark_matter_paper.tex#L103) · [Finite difference at ordinary gravitational coupling](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean) · [Official criterion](https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad/MODELS.md#L121)

On the paper's collar route, a nonzero limiting rest-frame stress $\tau$ requires the calibrated collar-energy variation on shrinking proper balls to obey $E_\ell=(8\pi^2/15)\ell^4\tau+o(\ell^4)$ in the paper's units. The two-service modular score is measured at one scale on a declared comparison register. Identifying it with that collar variation would require matching the regional observable, reference and refinement. [Collar-energy definition and limit](../../../../../cosmology/oph_dark_matter_paper.tex#L220)

Run the following command in this directory with NumPy installed. Every count and rational contrast is exact for the four deposited preparations and the chosen weights.

~~~sh
python3 -B overlap_meter.py --verify
~~~
