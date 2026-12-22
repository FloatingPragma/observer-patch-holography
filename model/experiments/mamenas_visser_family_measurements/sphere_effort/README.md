# Repair activity and measured polarization

At the first internal cut a minority port has completed five seam bookings. In the six sphere runs an active booking is a negative public AB comparison sign. It selects squared contrast 2. A positive sign selects zero. This is one operational definition of maintenance effort. The five signs describe a local history before the first intercell service. Each reader tests a separate copy for polarization orthogonal to its initial axis on that same history. [Sphere preparation and booking protocol](../../mamenas_visser_formation/README.md) · [All counts](bookings.json)

A singleton is one sector-one port among eleven zeros. A vacancy is one sector-zero port among eleven ones. For either distinguished port all five neighbours have the opposite sector, and independent endpoint stocks have zero overlap at every visit. Each AB sign is negative with probability one half, independently conditional on the preceding public history. The number of active turns therefore follows the same Binomial(5, ½) law in both classes. The initial matching supplies the same polarization axis, and the location of the minority port is uniform under the declared source.

For a given port, sector and sign word, multiply the registered turns in service order. If the resulting turn is $R$, one reader clicks with probability $q=1-|x^\dagger R x|^2$. The two-reader coincidence probability is $q^2$. Averaging over the 12 equiprobable positions and the 32 equiprobable sign histories gives **4.7184% for a mark and 53.5517% for a vacancy**. Holding the rotations at identity in the pinching control leaves those same minority-port booking probabilities and gives zero clicks. [Registered forecast and observed counts](results.json) · [Gate and statistical calculation](analyze.py)

The census verified every first-sweep booking file, covering **1,677,803,940 cells** across six spheres. At level 13 the mean active turn counts were **2.50006** for the mark and **2.50037** for the vacancy. Both readers clicked at **185,286 of 3,931,769** marked minority ports (4.7125%) and **2,107,463 of 3,931,078** vacancies (53.6103%). At level 12 the corresponding rates were 4.7097% and 53.5854%.

Matching even the address and all five signs leaves a difference. At physical port 0 with only seam $(0,1)$ active, the level-13 readers clicked together on **66 of 10,262 marks** (0.64%) and **3,366 of 10,153 vacancies** (33.15%). The simultaneous 99% intervals are [0.39%, 0.99%] and [31.46%, 34.88%], rounded outwards. The finite predictions are 0.7080% and 32.8156% respectively. [Matched-address counts and uncertainty](results.json)

Fitting click frequencies on level 12 and testing every one of the **7,862,847** level-13 minority ports gives mean squared prediction errors of **0.19609** using just the active count, **0.12723** using the sector and count, and **0.08386** using the sector, physical port and ordered sign word. Direct evaluation of the registered gates without fitting gives **0.08383**. The predicted outcome is the joint detector click. No mass labels enter this comparison. [Held-level predictions](results.json)

![Level-13 coincidences for solitary marks and vacancies, conditional on zero through five active bookings.](coincidences.png)

Points are level-13 coincidence fractions. Lines join the exact finite conditional probabilities for the six discrete turn counts. The two-sided intervals cover the declared family of counting comparisons with at least 99% probability in the ideal independent-draw experiment. The attached records are deterministic seeded draws. The figure groups by the number of active bookings. The count at the individual seam and its position in the service order are also available. [Full sector, port and history tables](bookings.json)

## From a booked contrast to an internal frequency

On the same repeatedly serviced internal seam $(p,q)$, the registered law gives an explicit prediction for an observable angular gap. Let $\Phi$ be the squared contrast fixed by the public three-bank stock comparison and $v_p,v_q$ the generator vectors in the measured sector. For one completed service,

$$
g(\Phi)=\theta\sqrt{A\Phi+B\Phi^2},\qquad
A=\frac{\|v_p+v_q\|^2}{16},\qquad
B=\frac{\|v_p\times v_q\|^2}{64}.
$$

The two vectors inside the seam generator, the sum and the cross product, are orthogonal. Their squared lengths yield this identity. For seam $(0,1)$, $A=0.6545085$ and $0.0954915$ in sectors zero and one respectively, and $B=A/4$ in each. The resulting rotation angle is less than $\pi/2$ throughout the booked range. Each lab launches the three real axis tags on independent stocks and counts returns to each launch axis. If these probabilities are $p_x,p_y,p_z$, all three diagonal entries are positive and $\sum_j\sqrt{p_j}=\mathrm{tr}\,R=1+2\cos g$. This estimates the angle without supplying eigenmode energies to the readers. Their binomial intervals propagate through the monotone inverse. Separate intervals for the booking-stock estimate propagate through the forward formula. [Measured stock comparisons and angle banks](seam_spectrum.json) · [Three-axis experiment and changed-law control](seam_spectrum.py)

At booked $\Phi=1.442608$ the two sector-zero readings are **0.712182 and 0.711933 rad/service**. The two sector-one readings are **0.272541 and 0.271558**. Dropping the commutator at the identical booking gives **0.610401 and 0.610650** in sector zero. There are 1,048,576 trials per axis and reader. The experiment compares five stock preparations including zero, with simultaneous coverage of at least 99% over both labs, both sectors, both laws and the stock comparisons. The angular frequency per unit clock time is $g/\Delta t$ for this repeated service at measured duration $\Delta t$. Different seam axes need the ordered product of rotations.

On the supplied spatial route the zero-momentum step reduces to this onsite gate. The moving-mode dispersion gives a separate experimental reading of its intercept and inertial curvature. The angular formula describes an internal turn in the native sphere. An energy in physical units calls for a clock calibration and a dispersion or independent formation or recoil consequence for the same excitation. [Charged-family moving-mode experiment](../charged_leptons/README.md) · [OPH maintenance-to-energy premise](../../../../paper/reality_as_consensus_protocol.tex)

## Replay

From the RER root run

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.sphere_effort.analyze --check
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.sphere_effort.seam_spectrum --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/sphere_effort
~~~

To reproduce the complete first-sweep census from the external archive, run

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.sphere_effort.census "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129" --check
~~~

The census streams each first-sweep file, verifies its SHA-256 against the deposited manifest and independently checks every shape's population and total coincidences against the earlier polarization census. The archive is read-only. The other replays use the compact deposited counts. [Streaming decoder](census.cpp) · [Archive and geometry checks](census.py)

