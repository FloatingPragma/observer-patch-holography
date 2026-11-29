# Positive growth and CMB lensing

The independent-pool field can match the ten ACT lensing bands when its redshift history is free. Two broad positive radial bumps give covariance distance about 6.915. A direct spherical projection retains unequal-time correlations and agrees with the Limber calculation. The centres and amplitudes were selected using ACT; they constitute a compatibility witness. The source's native evolution does not supply this history. [Ten-band forecasts](results.json) · [Projection and proof](PROOF.md) · [Protocol](PROTOCOL.md)

The fixed-mean density family has a useful restriction. A quiet pool has zero extra source, so multiplying its contrast by g preserves a nonnegative density only for 0<=g<=1. The atomic/64 setting admits the displayed history within this limit; its conservative core upper bound is below 0.905. A positive normalization extension gives g(0)=1 with a negligible, explicitly bounded change in the released bands. This kinematic construction supplies no native source conservation, causal transport or formation law. The parent compactness, finite-source-count and alternate-sky covariance limitations apply.

A different statement holds for high-redshift histories. A rational continuum certificate covers every positive Limber mixture of the fixed cube profiles when all source power lies at z>=0.21. Its covariance-distance lower bound exceeds 27.71, against the conservative threshold 19. Within that same nominal Gaussian comparison, at least 3.34% of a specified positive-dual-weighted sum of the bandpowers must arise below z=0.21. Broader profile and fixed-mean multiplier bounds are retained for every setting. The high-redshift certificate uses Limber and is not an all-history spherical projection theorem. [Exact checker and certificate](certificate.json)

The spherical witness uses the stationary covariance of the same independently marked cubes, rather than independent redshift shells. Its full output, coarse/refined numerical controls and the supplied CAMB reference are recorded with the released ACT covariance. The tiny positive normalization floor and rapid local anchor demonstrate the scope of an unconstrained history class. A physical prediction requires independently measured formation and retention records that select the time history and their astronomical clock relation.

From the research root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=code:. .venv/bin/python -B -m cosmology.collective_lensing.growth_history.certify
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=code:. .venv/bin/python -B -m cosmology.collective_lensing.growth_history.study
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=code:. .venv/bin/python -B -m cosmology.collective_lensing.growth_history.verify --cold
```

The ACT arrays, pinned likelihood reader and released CAMB spectrum are read from the owning package. Its manifest is checked unchanged. No manuscript or existing submission archive is modified.
