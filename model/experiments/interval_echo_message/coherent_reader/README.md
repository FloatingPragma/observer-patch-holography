# Can a coherent local reader recover the clocked bit?

Across the twelve native settings the largest terminal success is **51.857312%**, at (82,74) and one tick. Its numerical upper endpoint is below **51.857325%**. The address optimum there is 51.848896%. Local coherence improves discrimination by 0.008416 percentage points at this setting. All probabilities use the original balanced launches, including each first-negative timeout. The exclusion concerns one launch, this hand and service, and the terminal records available in cell 0. [Frozen protocol](PROTOCOL.md) · [Results and source digests](results.json)

| Law | Sources | Tick | Published (%) | Address optimum (%) | Coherent optimum (%) | ± numerical allowance (percentage points, rounded up) | Threshold verdict |
|---|---|---:|---:|---:|---:|---:|---|
| native | 82, 74 | 1 | 51.173139 | 51.848896 | 51.857312 | 0.00001201 | Below |
| native | 82, 74 | 2 | 50.976462 | 51.186912 | 51.217259 | 0.00002801 | Below |
| native | 82, 74 | 3 | 50.344966 | 50.643767 | 50.656750 | 0.00004801 | Below |
| native | 82, 74 | 4 | 50.100672 | 50.346219 | 50.347573 | 0.00007201 | Below |
| native | 72, 77 | 1 | 50.073756 | 50.092499 | 50.092792 | 0.00001201 | Below |
| native | 72, 77 | 2 | 50.043347 | 50.076966 | 50.086609 | 0.00002801 | Below |
| native | 72, 77 | 3 | 50.022146 | 50.035839 | 50.040421 | 0.00004801 | Below |
| native | 72, 77 | 4 | 50.005518 | 50.022318 | 50.026812 | 0.00007201 | Below |
| native | 182, 184 | 1 | 50.002983 | 50.003315 | 50.003316 | 0.00001201 | Below |
| native | 182, 184 | 2 | 50.008704 | 50.014027 | 50.014080 | 0.00002801 | Below |
| native | 182, 184 | 3 | 50.011550 | 50.013165 | 50.013261 | 0.00004801 | Below |
| native | 182, 184 | 4 | 50.005982 | 50.008582 | 50.008602 | 0.00007201 | Below |
| half_exchange | 82, 74 | 1 | 51.766134 | 51.928281 | 51.928605 | 0.00001201 | Below |
| half_exchange | 82, 74 | 2 | 52.476589 | 53.689469 | 53.702721 | 0.00002801 | Opportunity |
| half_exchange | 82, 74 | 3 | 51.988462 | 53.894713 | 53.961198 | 0.00004801 | Opportunity |
| half_exchange | 82, 74 | 4 | 52.969884 | 53.939365 | 54.041415 | 0.00007201 | Opportunity |
| half_exchange | 72, 77 | 1 | 50.028053 | 50.029170 | 50.029173 | 0.00001201 | Below |
| half_exchange | 72, 77 | 2 | 50.154101 | 50.187799 | 50.188264 | 0.00002801 | Below |
| half_exchange | 72, 77 | 3 | 50.146733 | 50.270207 | 50.278624 | 0.00004801 | Below |
| half_exchange | 72, 77 | 4 | 50.126466 | 50.253848 | 50.287119 | 0.00007201 | Below |
| half_exchange | 182, 184 | 1 | 50.000210 | 50.000215 | 50.000215 | 0.00001201 | Below |
| half_exchange | 182, 184 | 2 | 50.006032 | 50.006636 | 50.006636 | 0.00002801 | Below |
| half_exchange | 182, 184 | 3 | 50.022220 | 50.028505 | 50.028524 | 0.00004801 | Below |
| half_exchange | 182, 184 | 4 | 50.033590 | 50.052553 | 50.052720 | 0.00007201 | Below |

Below denotes QUANTUM_ENVELOPE_BELOW_TARGET. Opportunity denotes COHERENT_MEASUREMENT_OPPORTUNITY. The historical 99% limit of 51.856% applies to classical records. The coherent columns are deterministic model calculations.

## Receiver and first target effect

On a positive hand test the double has known position 2. Tracing the exterior leaves a scalar live-vacuum probability and a rank-one single block vv* in cell 0, orthogonal to the classical first-negative flags. These weights sum to one. For equal priors the optimal binary success is one half plus one quarter of the trace norm of the difference of the accessible states. Assign each flag to the more likely bit and guess zero on the positive eigenspace of the difference of the single blocks. Dephasing the blocks gives the address optimum; the published decision assigns zero only to a live click at gateway 1. [Record and decisions](reader.py)

The first threshold crossing is on the half-exchange control at (82,74), tick 2. Its published gateway reader scores 52.476589%. The coherent optimum of 53.702721% assigns one to both timeout flags and live vacuum. The rank-one zero effect and its imaginary part are recorded in `first_effect` in port order 0 through 11. Its (1,5) entry is approximately −0.137310 − 0.159383i. The one effect on the single block is its orthogonal complement. The double factors at port 2 on both live effects; its occupied port excludes the single there.

Address decisions, even preceded by a sharp-port permutation, have diagonal effects. Realizing this target requires mixing local amplitudes before the terminal address read or supplying a separate coherent detector. The registered π exchange consumes π units of exposure and permutes sharp ports. The service spends both supplied units on free flight and interrogates the hand at each boundary. Inserting a mixing pulse during either unit changes the booked flight; applying it after the second interrogation extends the apparatus past the deadline. The finite target effect specifies that extension mathematically. No gate sequence with a timed hand and complete refusal instrument establishes native attainment of the optimum. The observed threshold crossings for the control can all be obtained with the classical address decision on the same records. [Native clock and gate characterization](../contact_deadline/measure.py)

## Independent propagation and error allowance

The acquisition uses the sparse ordered-pair Hamiltonian and matrix-exponential action. The verifier reads the raw undirected edges and evolves a 240 by 240 array with the off-diagonal entries indexed by (double, single). It sums the two one-load hops and the occupied-edge exchange, removes coincident loads and includes the −32 contact contrast. The local test keeps row 2. The rejected rows give each timeout probability directly. Comparisons cover every local matrix entry, the full projected column after removing the known scalar phase, live vacuum, timeouts, the three reader scores and all 744 archived one-way bins. Their marginal binomial bands use tail probability 0.01/20000 and the archive rounding allowance. Those counts test the measured alphabet. The coherence check uses the two separate propagations. [Independent recurrence](independent.py) · [Comparison and replay](verify.py)

For exchange strength s the kinetic matrix is s/2 times a pair-graph Laplacian of degree at most 12. The contact potential lies in [−32,0]. Thus the shifted generator A=(H+10I)/22 has spectrum in [−1,1]. Its degree-80 Chebyshev propagator drops a common phase per interval. The omitted Bessel coefficients have absolute sum at most 2·11⁸¹ exp(121/82)/(81!·(1−11/82)) < 4e−36. The retained coefficients use rational Taylor sums through term 100; the decreasing alternating remainder is smaller than the absolute final term (<1e−60). Their sum of absolute values including the expansion factors is below 10.

The following forward allowance assumes ordinary round-to-nearest binary64 operations and gradual underflow in the sparse products, reductions and elementary functions. It is an analytical allowance under this arithmetic model. The compiled kernels have no interval or machine-checked rounding certificate.

* Each real or imaginary component of an application of A has two sparse sums of length at most six, a transpose term and a scaled diagonal. The absolute coefficient matrix for these operations has row and column sums below 3 (even before deleting the diagonal outputs). Following any summand through at most 20 rounded operations bounds the application error in Euclidean norm by 3·γ₂₀ times the input norm, with γₖ=ku/(1−ku) and u=2⁻⁵³. Dyadic diagonal coefficients are exact. Including multiplication by two and subtraction of the previous vector gives ample room within 1e−12 per recurrence defect for vector norms below 1.02. The recurrence norms are monitored; the starting live column is a contraction up to the accumulated step error. The initial application obeys the same defect bound.
* A defect introduced at order j enters order k through Uₖ₋ⱼ(A), of norm at most k−j+1. Through k=80 the factor sum is at most 3240. Multiplying by the absolute coefficient sum gives less than 3.24e−8. Coefficient conversion, weighted multiplication and summation add less than 1e−12 (absolute coefficient sum below 10 and 81 additions). Including truncation gives the 4e−8 per-exposure allowance. Unitary evolution and the two complementary projections are contractions, so at tick k each retained or rejected vector differs by at most eₖ=k·4e−8.
* A rejected norm square, a live-vacuum weight, or a live single block has error at most (2+eₖ)eₖ in absolute mass or trace norm. This follows by expanding the difference of two outer products. Add 2e−11 per term for mass reductions (at most 115200 real squares summed at unit norm). Sum one term per timeout and two terminal terms. One quarter of the sum of these budgets over the two input bits bounds the error in optimal success. The verifier evaluates the rank-two norm independently as hypot(a−b, 2‖v∧w‖), with a,b the local norm squares. This form avoids a subtraction under a square root. A further 2e−11 covers the twelve-port scalar arithmetic (66 two-product minors, Euclidean norm and at most five scalar flags); the reported allowance also includes the measured difference from diagonalization.

## Reproduction

Run from the OPH root with one BLAS thread. The recording command takes a fresh output path. The default verification recomputes both flights and compares with the committed result.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
pkg=model.experiments.interval_echo_message
python3 -B -W error -m pytest -q -p no:cacheprovider model/experiments/interval_echo_message/coherent_reader/test_reader.py
python3 -B -W error -m "$pkg.coherent_reader.verify" --record /tmp/oph-reader-reproduction.json
python3 -B -W error -m "$pkg.coherent_reader.verify"
python3 -B -W error -m "$pkg.passive_echo.check"
```

On the AMD Ryzen 3 2200G with Python 3.14.4, NumPy 2.4.4, SciPy 1.17.1 and pytest 9.1.1, the recording took 33.33 s, replay 33.52 s, the four tests 1.07 s and the historical check 0.84 s (wall time). Maximum absolute discrepancies were 9.95e−16 for phase-aligned surviving amplitudes, 9.72e−17 for local matrix entries, 4.00e−15 for timeout probabilities, 1.56e−15 for vacuum and 7.78e−16 for optimal success. The result file contains the unrounded discrepancies.
