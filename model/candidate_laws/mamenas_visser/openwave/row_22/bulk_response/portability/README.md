# NumPy replay of the backward-calendar counts

The original bulk response receipt reproduces byte for byte with NumPy 2.3.5. Repeating the simulation with NumPy 2.5.3 changes the two complementary counts in each of 24 backward-calendar banks. All other bytes reproduce after substituting those 24 original pairs back into the newer regeneration. Both environments used Python 3.12.6 and SciPy 1.18.1 on the same machine with one BLAS thread. The diagnostic lists every affected bank and supplies the hashes of both full regenerations. [Exact differences](TRAJECTORY_DIFF.json)

The two simulated stations each made 4,194,304 starts per bank. The largest difference between versions is 2,540 counts. Running the registered reader on each complete regeneration gives a maximum absolute discrepancy from the exact probability of 0.00039500 with 2.3.5 and 0.00038320 with 2.5.3, each rounded to eight decimal places. Both satisfy the registered simultaneous half-width of 0.00136786 and both pass the stock contrasts. The certificate and its published inference continue to refer to the original counts. [Original acquisition](../RECORDS.json) · [Original count reader](../headline.py)

From the repository root, run the original producer and the count reader under the Python environment to be checked.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B -m model.candidate_laws.mamenas_visser.openwave.row_22.bulk_response.measure --check
python -B -m model.candidate_laws.mamenas_visser.openwave.row_22.bulk_response.headline --check
```

The first command reports a receipt mismatch on 2.5.3. The second reads the original signed counts and reproduces the published inference on both versions.

The first divergence occurs within a single multinomial allocation at station 431301, separation 1, trace stock, negative-sign meter. The first 2,126 allocations and their post-call PCG64 states agree. This isolated call reproduces allocation 2,127 on the two tested builds.

```python
import numpy as np

generator = np.random.default_rng(431301)
state = generator.bit_generator.state
state["state"]["state"] = 247682401051263192106889795246838022960
generator.bit_generator.state = state
print(generator.multinomial(15003, np.full(10, 0.1)).tolist())
```

The last four group counts are `[1485, 1511, 1489, 1543]` on 2.3.5 and `[1503, 1477, 1503, 1545]` on 2.5.3. The caller starts both versions from the same PCG64 state, increment and floating-point weights. The groups and ending state give a regression that is independent of the subsequent observer analysis. [Calendar algorithm](../lineage.py) · [Recorded states and groups](TRAJECTORY_DIFF.json)
