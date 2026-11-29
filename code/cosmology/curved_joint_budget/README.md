# Curved distances require more than the unit-source budget

The full DESI DR2 distance vector closes the free-curvature loophole of the radial-only source test. With a free constant sound ruler, the thirteen correlated distances and three age-rate bounds exclude an extra cold source capped at one unit per baryon, under the stated density envelope and FLRW expansion law. The smaller 11/32 cap is excluded by inclusion. A 255-node certificate covers the entire allowed parameter family. [Finite proof](PROOF.md) · [Certificate checker](study.py) · [Short certificate](cap_1.json)

The result uses one joint confidence region with guaranteed coverage above 95.26%, without assuming the age measurements are independent of DESI. A physical 0.33076-source witness passes the radial projection of that same region and fails its full distance vector. A higher-source background passes every full-vector and age condition. These are retrospective feasibility tests, with fitted ruler freedom disclosed. [Error model and exact tail bounds](coverage.py) · [Passing controls](witnesses.json) · [Inputs and choices](DESIGN.md)

The inference constrains the source amount in a dust, radiation and nonnegative constant-vacuum background. It does not derive an OPH population law or exclude a different predicted expansion history. The baryon, neutrino and radiation density limits are explicit external conditions.

## Reproduce

From the research root:

```sh
PYTHONPATH=code:. .venv/bin/python -m cosmology.curved_joint_budget.study
PYTHONPATH=code:. .venv/bin/python -m cosmology.curved_joint_budget.coverage
PYTHONPATH=code:. .venv/bin/python -m cosmology.curved_joint_budget.witness
PYTHONPATH=code:. .venv/bin/python -m pytest -q code/cosmology/curved_joint_budget
```

The default commands verify saved records. `study --write` explicitly rebuilds the tree; `witness --write` explicitly replaces its recorded controls. No full-credit OpenWave filing is requested.

The input vector and covariance are the [published DESI DR2 release](https://github.com/CobayaSampler/bao_data/tree/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2). The age-rate inputs use [Loubser's DESI DR1 stellar-population analysis](https://arxiv.org/html/2511.02730v1#S3.SS3), with statistical and systematic errors combined under the stated Gaussian-marginal assumption. The two analyses share survey ancestry.
