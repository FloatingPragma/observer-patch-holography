# What is lost when the two sides are averaged?

**The first two grouped correlations can agree exactly while both score and longitudinal pressure differ.** Keeping the original two observers' answers resolves the difference at the first stop. The [temporal comparison](response_action.md) also resolves it one sweep later.

[Exact test](test_response_ambiguity.py) · [Marker readings](response_action.json) · [Source calibration](short_echo.md)

## 2a · Read the source before grouping

Use the Level 4 follow-up on 288–291–290–481–483–480, numbered from zero. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep equal charges, exterior and priorities. One AB sweep takes two continuing records including waits. On fresh trials select one common ray uniformly among the [twelve directions](one_visit.md). Record +1 for a match and −1 for its complement, preserving alternatives within each result. Let hₙ(i,j) be the mean sign product at j at release and i after n sweeps.

For distinct holders the two simultaneous measurements commute. Each sign has mean −1/3 after averaging. The probability that both match is (1−pᵢⱼ)/6 by the twelve-ray second moment, where p is the odd probability on that pair. Consequently

    h₀(i,j) = (1−2pᵢⱼ)/3.

This calibration holds on any preparation. For stationarity through each matching, the rates o,m,i on 01,12,23 give Q=10o+4m+2i and integrated pressure S=6o. They can also be checked by [one local sender](short_echo.md).

## The restricted inverse

Use I/729 + t(ρ−Π/6), with Π the one-marker projector and t=1/128. Group the normalized correlations (9h−1)/8 by adding the mirror partners (05,14,23) with weight 1/√2 on each side and symmetrizing the resulting matrix gₙ. Define

    x = g₀[0,0]−1,    y = g₀[0,1],    z = g₁[1,1]−1/4.

For the [marker launches](six_radii.md) and their mixtures the changes from the uniform reference, including the mixture factor, are

    Δo = (32z−20y)/9,     Δm = (8y−32z)/9,     Δi = −4x/3.

The test verifies the coefficients on each preparation using integer columns, three times the sign operators and exact dyadic turns. It independently compares all five raw link readings with their odd projectors. At absolute error ε per h with exact reference, the respective errors are bounded by 13ε, 10ε and 3ε.

## Two ways the inference can fail

Take E and D from the [held-end study](mechanical_wall.md) with **all contacts live**. E is the even inner marker. D uses the three-marker launch with probability 1/3 and all colour 1 otherwise. For D less E, Q and S agree exactly but g₁[1,1] changes by 3t/32. This direction lies outside the restricted inverse.

Conversely, supply ρ as either U=(D+4 middle)/5 or V=(E+4 outer)/5, discarding the choice within each mixture. These positive stationary preparations give identical grouped correlations through one sweep even before symmetrization. For U less V,

    (Δo,Δm,Δi) = t(−1,1,0)/15,      ΔQ = ΔS = −2t/5.

Two independent records distinguish them. At zero lag 288 and 291 see Δh₀(0,1)=2t/45. At two sweeps the central grouped reading changes by Δg₂[2,2]=9t/256. At ε=10⁻⁵ both differences exceed the respective two-arm errors 2ε and 9ε/2. This tests the information in the recorded comparisons. Neither a change of the effective metric nor a physical energy scale follows from the grouping.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_response_ambiguity"
~~~
