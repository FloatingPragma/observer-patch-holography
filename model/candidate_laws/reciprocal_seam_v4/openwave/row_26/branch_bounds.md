# A certified calibration of the middle register

For each [stationary line](boundary_signals.py) the [receipt](branch_bounds.json) gives the probabilities B of the three middle-register outcomes, the two odd rates x,y and the line multiplicity. **Each probability is within 10⁻⁹ of its listed integer divided by 10⁹.** Keep the exact unit row sum when using those intervals. The bounds cover the mathematical calibration only.

[Integer check](branch_bounds.py) · [Independent full-colour comparison](test_branch_bounds.py) · [Regional and whole measurements](nested_stress.md)

## Which reading

Use the same [Level 4 bridge preparation](shared_relays.md), 291–290–481–483–480. Only the contacts and order come from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The exteriors and electric phases are common on this colour support. At launch, holders 290,481,483 measure the [three branch weights](patch_charge.md), symmetric then low then high. On separate identically prepared copies the [two repeats](live_source.md) give x,y on links 1 and 3. These are predictions conditional on supplied stationary inputs with common rotation invariance and support in common two-colour planes.

## Why ten words suffice

All probes in this calibration are permutation operators or sums of them. For the repeat readings use their calibrated odd projectors. By the [stationary decomposition](history_entropy.md), the permutation representations (5), (4,1), (3,2) occur once each in the ten binary words with two minority colours. Their respective dimensions are 1,4,5. In the full plane span they occur with multiplicities 21,24,15. A simple sweep line in the binary block therefore has the same permutation readings as the normalized projector on the corresponding multiplet. The sum of all ten transpositions acts by the content sums 10,5,2, respectively. The code also checks its annihilating polynomial and commutation with the sweep. No choice of vector within the rotation multiplet enters a branch reading.

Write Vⱼ for the registered exchange on link j. After removing common scalar phases the sweep is F = V₂V₄V₁V₃. Sort by increasing real part of its multiplier. On the ten words, 16F and 4T for the middle branch operator T = V₂V₃ are Gaussian integer matrices. The first middle contact is on the right. T defines the terminal measurement basis. Both outside contacts remain active in F.

* The numerical solver only proposes vectors and multipliers. Read each stored pair of integer columns as a complex vector v and each multiplier z in units of 10⁻¹². The checker verifies unitarity and ‖(F−z)v‖ < 10⁻¹¹‖v‖ by integer squared norms. Unitarity places at least one eigenvalue in each such disk. The ten centres have pairwise separation greater than 1/5 and real parts separated by more than .01. Thus each disk contains precisely one simple line in this block.
* In the normalized candidate the component orthogonal to that line has norm less than 10⁻¹¹/(1/5−10⁻¹¹) < 10⁻¹⁰. This bounds the error of every projector probability by pure-state trace distance. It also bounds the error of the transposition sum by 20 times that amount, small enough to resolve the integer label. The small matrix products use Gaussian integers of magnitude below 10⁷, exact in binary64. Products with the long witness columns use Python integers.
* The check establishes (T−I)(2T²+3iT−2I)=0. For complex expectation m of T on v, the candidate symmetric weight is 1+4 Im(m)/3. The other weights sum to its complement and their difference is 4(Re(m)−symmetric)/√7. This follows from the mixed multipliers (±√7−3i)/4. Bound √7 by integer square root at twelve places. The checker includes the projection allowance in every rounded interval.

The independent test restores all three colours, compares the complete branch instrument and both repeat readings, and verifies that reversing the middle order changes at least one probability by more than .01. This calibration does not identify a stress, a proper region or a physical area.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_branch_bounds"
~~~
