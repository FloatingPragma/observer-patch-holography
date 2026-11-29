# Scalar rest energies on the shared observer clock

Two independent simulated labs found three rest-frequency bands on the programmed scalar field. One band is consistent with zero, and the other two have frequencies close to $\pi$ and $2\pi$ per chart time unit. The fit used moving packets. Fresh packets at rest and at two other momenta gave the forecast readings. Each band used the same Mamenas–Visser clock repair in a given lab. The scalar propagation comes from the protected Interval Echo field word. [Reader counts and fitted intervals](results.json) · [Shared clock and field construction](../../../mamenas_visser/CLOCK_FIELD.md)

## What the two observers recorded

Both labs used a periodic chart with three spatial circles and one private register, each of circumference one. They independently measured the clock and the packet return on two meshes. At $N=128$, the one-service hand gave the following angular rest gaps. Intervals have simultaneous counting coverage of at least 99% for the declared experiment and are rounded outwards.

| Measured private winding | Lab A, moving fit | Lab B, moving fit | Independent rest reading |
| --- | --- | --- | --- |
| $0$ | $0.098$ [0, 0.256] | $0.108$ [0, 0.260] | All returns at rest. Both upper bounds are below 0.00552. |
| $+1$ | $3.143$ [3.104, 3.183] | $3.145$ [3.106, 3.185] | $3.143$, $3.144$ |
| $-1$ | $3.144$ [3.105, 3.184] | $3.142$ [3.103, 3.182] | $3.143$, $3.146$ |
| $+2$ | $6.283$ [6.219, 6.349] | $6.285$ [6.221, 6.350] | $6.284$, $6.287$ |

The measured spatial propagation coefficient gives $c \simeq 0.500$ in this chart. With $\hbar=1$, the finite estimate $m=\omega_0/c^2$ for order $+1$ is **12.558** [12.360, 12.758] and **12.560** [12.362, 12.760] in labs A and B. For $+2$ it is **25.096** [24.725, 25.471] and **25.087** [24.716, 25.462]. The zero-order rest readings and the lower measured speed bounds give $m<0.02251$ in both labs. These are chart units. The held translation detector separately identified the orientation of every private winding. [Counts, denominators and speed estimates](results.json)

## Measuring a rest gap from motion

On each positive bit of its archived Interval Echo transcript, a lab executes two scalar periods and advances a six-level Mamenas–Visser phase hand. A zero holds both. The tenth accepted tick occurred at opportunity 27 or 23 in the two histories. The hand sets one measured radian to one chart time unit. The denominator for each field reading is $2^{24}$ freshly enrolled equal-coin packets at a specified momentum, conditional on a transcript reaching the stop. The instrument here measures propagation after preparation. A separate source-emission probability would be needed for a production rate. [Transcripts](../../../mamenas_visser/clock_records.json) · [Protected source and propagation theorem](../../../seam_program/CLOCKED_FIELD.md)

The source prepares a plane wave. The detector counts returns to the equal coin after successive positive bits. A compiled 192-slot Interval Echo word independently verified the eight-dimensional Fourier gate on all 24 momenta of its small fixture. The $N=64,128$ runs executed this Fourier gate on the larger periodic charts. A per-period phase magnitude $E$ gives return probability $\cos^2(2rE)$ at accepted tick $r$. The one-tick read starts on the declared low band $0\le E\le\pi/4$. Each later read checks that the earlier interval resolves its cosine branch. On both meshes the final training time is $1/8$ nominal chart unit. [Gate execution and phase decoder](__main__.py)

For spatial integers $k$, set $X=4\sum_j\sin^2(\pi k_j/N)$ and $Y=4\sin^2(E/2)$. The two moving preparations $k=(1,0,0),(2,0,0)$ fit $Y=b+AX$. The decoder receives their counts and momenta, with the private winding concealed. The finite field theorem predicts $A=1/4$ and $b=\sin^2(\pi s/N)$ for supplied winding $s$. From the fitted coefficients and measured chart time $\delta$ per accepted tick, the readers infer

$$
E_0=2\arcsin(\sqrt{\max(0,b)}/2),\qquad
\omega_0=2E_0/\delta,\qquad c=2\sqrt A/(N\delta).
$$

They retained the signed fitted intercept and its uncertainty before taking a physical square root. The rest measurements and the momenta $(1,-1,0)$ and $(0,1,2)$ were held out. All **16 rest and 32 moving holdouts** agreed within the simultaneous intervals. A translation by one eighth of the private circumference provided a separate sign-sensitive analyzer. For $\mu_s=\pi\lvert s\rvert$, the declared continuum convention gives $\lvert N E_0-\mu_s\rvert\le\mu_s^3/(4N^2)$ when $\mu_s/N\le1$. The measured-clock intervals also include finite timing uncertainty. [Finite transfer theorem](../../../seam_program/CLOCKED_FIELD.md#transfer-theorem-and-its-domain) · [Replay tests](test_mass.py)

## What clock maintenance explains

Each hand used a fresh pure-stock SWAP calibration and eight accepted ticks of two-quadrature timing data. At $N=128$, all four windings used the same booked squared contrast per tick, **0.00094485** in lab A or **0.00094470** in lab B. Splitting the hand advance into two smaller native services changed the totals to **0.00047183** and **0.00046325**. The one-service and two-service time intervals overlap, as do the two corresponding inferred rest-gap intervals. Both calibrations use the same public field exposure. Preparation, scalar routing and any total energy cost are separate quantities. [Clock stocks and quadrature counts](results.json)

A fresh native source-on/source-off control measured the far seam after two adaptively booked local services on isotropic first-sector material. The two labs bounded the connected squared-mismatch response within $[-0.00296,0.00306]$ and $[-0.00299,0.00311]$. On this preparation, every background port is invariant under every native booking. The far readout therefore has zero source-dependent amplitude for any number of services. Any proposed pole frequency with zero residue gives these same records, so this detector supplies no native scalar mass bound. On an aligned background, the earlier two-hop test did detect the public rebooking. The earlier local witness also recorded a constant or about $0.45$ or $0.90$ radians per tick at the same booked contrast. Neither record supplies a momentum-resolved native mass. [Native source, positive exchange control and local ringing](../README.md)

## A conditional comparison with the Higgs

As a scale choice, assign the $+1$ moving-mode rest energy to the **2026 PDG Higgs mass of $125.13\pm0.11$ GeV**. Divide each other lot’s independent rest reading by that anchor’s inferred rest phase on the same chart. Both the clock rate and the common propagation speed cancel. This uses one physical input and leaves the other lots’ measurements independent of the calibration fit. [PDG Higgs listing, page 1](https://pdg.lbl.gov/2026/listings/rpp2026-list-higgs-boson.pdf)

| Held comparison at $N=128$ | Lab A | Lab B | Interpretation |
| --- | --- | --- | --- |
| $-1$ relative to $+1$ | 0.99987, or **125.11 GeV** [124.52, 125.71] | 1.00032, or **125.17 GeV** [124.58, 125.72] | Independent check of equal mass for opposite private winding |
| $+2$ relative to $+1$ | 1.99936, or **250.18 GeV** [249.14, 251.19] | 1.99899, or **250.13 GeV** [249.09, 251.19] | Second harmonic of the supplied compact register |

The brackets hold the physical input at its central value. Its reported uncertainty contributes a separate scale error of about 0.11 or 0.22 GeV, respectively. The Standard Model has one elementary Higgs excitation. A two-Higgs production threshold would require a two-particle final-state measurement. The single-packet second harmonic has no distinct Standard Model Higgs mass against which to test it. [Calibration and full uncertainty envelopes](results.json) · [PDG Higgs review, §§11.2–11.3](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-higgs-boson.pdf)

The measured $s$ and $-s$ are conjugate characters of the apparatus's cyclic translation group. Their sign remains observable with the oriented translation detector. The Standard Model Higgs field is a color singlet and a weak doublet with $Y=1$ under $Q=T_3+Y/2$. After symmetry breaking, its one physical Higgs is neutral, self-conjugate, and CP even. The native seam mismatch is invariant under a common unitary change of endpoint basis. The distinction between a cyclic translation character and electroweak charge would require a calibrated weak-current or symmetry-breaking response on these same preparations. Identifying either winding, or a real superposition of the pair, with the physical Higgs also requires a map to the same neutral scalar seen by independent coupling measurements. The available records leave that identification open. [PDG Higgs review, §11.2.1](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-higgs-boson.pdf) · [RER Higgs candidate](../../../mamenas_visser_defect_catalogue/particle_search/README.md)

## Reproduce

The two simulated readers use separate seeds and transcripts. Across both, 348 recorded banks fit within a simultaneous budget of 1,024 at total error probability 0.01. Exact binomial intervals propagate through phase unwrapping, slope, intercept and ratios. The three-bank native mismatch read uses its published Hoeffding bound. The calibration scenario also records the full envelope obtained by varying the PDG input over its quoted error. [Executable experiment](__main__.py) · [Verification](test_mass.py)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.scalar_boson.mass --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/experiments/mamenas_visser_family_measurements/scalar_boson/mass/test_mass.py
~~~
