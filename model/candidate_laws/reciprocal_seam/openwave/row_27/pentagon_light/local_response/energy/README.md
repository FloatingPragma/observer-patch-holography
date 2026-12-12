# What energy do the six local pulses predict?

At Level 4 the six owners around face 9 can reuse the [packet experiment’s pulses](../README.md) to recover six shares of the c5 field energy. Only the original emitting seams are read for this comparison. The [six predictions](energy.json) sum to **2.140074** in action-normalized units. Each agrees with a separate mode calculation to within the filter and counter bounds.

These readings concern the **probe at face 9**. The proposed source is the pentagon at face 0. The six readings contain no flat-area subtraction or complete survey of that source. Summing over all seams would give the same total as the [face-energy comparison](../../../../row_26/vacuum_release/energy/README.md). Local allocations to faces and seams can differ. Neither sum establishes how a released mass couples to the excess.

## Readout

Write $H=CA^{-1/2}$ and $L=HH^T$. Assign seam $s$ the share $[\Omega(L)]_{ss}/2$, where $\Omega(\lambda)=\sqrt{\lambda(1-\lambda/36)}$. On positive modes, the previous filter recovered $1/\Omega$. For $\cos\theta=1-\lambda/18$ the needed multiplier is $\Omega^2/2=(9/4)(1-\cos 2\theta)$. The static contribution is zero.

Let $c_0=1$ and let $c_j$ average the same-seam electric returns at $2j$ and $2j-1$. For each original coefficient $w_j$ use the contribution

$$
 \frac94 w_j\left[c_j-c_0-\frac{c_{j-1}+c_{j+1}}{2}+c_1\right].
$$

This follows by multiplying the cosine moment by $1-\cos 2\theta$. Stop at $j=1119$ so the last reading remains at 2,240. The [earlier series bound](../README.md) at this cutoff times $\max\Omega^2/2=27/8$ gives below $4.1\times10^{-12}$ per seam. With the unit launch exact, three half-divisions times $(9/4)\sum|w_j|$ give at most $4.5\times10^{-8}$ more. These bounds concern the mean signal and omit floating-point and preparation errors.

The [replay](measure.py) checks the original counter digest before making the prediction. For the independent calculation, a unit eigenvector $u$ of $H^TH$ with eigenvalue $\lambda>0$ gives electric mode $Hu/\sqrt\lambda$. Each seam receives its squared projection times $\Omega/2$. Summing the complete mode energies gives 2741.05664647 on the same sphere.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.local_response.energy.measure --verify
python -B -m pytest -p no:cacheprovider -W error -q model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/local_response/energy
~~~
