# A gap certificate for the six-holder clock

Distinct eigenvalues of one [three-count sweep](junction.md) on six live holders have chord distance greater than **1/4000**. This bound includes all 729 colour words, with every degeneracy retained. It calibrates the finite comparison and gives no excitation mass.

## Exact test

Remove the common electric phase. For a contact swap S the gate is (I+iS)/(1+i). Write V for the ordered product of its five numerators, C = (1+i)⁵ and U = V/C. Set D = i(C I+V) and N = C I−V.

The [test](test_junction_gap.py) supplies a degree-49 integer polynomial p and verifies the homogeneous identity

    ∑ⱼ pⱼ Dʲ N⁵⁰⁻ʲ = 0,    p(t) = ∑ⱼ pⱼ tʲ.

Multiplication uses the 720 permutations with arbitrary precision Gaussian integers. The trace Gram counts three choices per permutation cycle. Its product with the residual coefficients vanishes exactly, so the residual has squared Hilbert–Schmidt norm zero on the entire colour space.

Every eigenvalue z other than 1 must therefore give a root t = i(1+z)/(1−z). The test brackets 49 distinct real roots by rational sign intervals. For two roots t and v the squared chord is 4(t−v)²/[(1+t²)(1+v²)]. For the exceptional point 1 it is 4/(1+t²). All comparisons use rational endpoints. No numerical eigenvalue or assumption of simple spectrum enters.

## What it certifies about a reading

Write R(X) = U†XU. Let Π discard only the matrix elements between **distinct** sweep eigenvalues. If the measured operator X estimates the conserved part of C₀ and a check supplies Z, then in Hilbert–Schmidt norm

    ‖X−ΠC₀‖ ≤ 4000 ‖RX−X‖ + ‖X+(R−I)Z−C₀‖.

The first term bounds the discarded part entry by entry in a sweep eigenbasis. Projecting the second residual kills the difference of Z. The same bound holds on the difference of expected readings for every normalized preparation. Sampling and calibration errors in the measured rates are additional.

Run `.venv/bin/python -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_junction_gap` from the repository root.
