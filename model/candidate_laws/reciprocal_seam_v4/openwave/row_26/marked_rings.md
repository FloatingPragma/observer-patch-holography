# A fixed volume test at three radii

**On the [marked survey](marked_volume.md) the same signal area decreases while the inner and outer regional entropy slopes have opposite signs.** Even permitting an arbitrary common volume response cannot give one ordinary area calibration at three radii on a fixed-volume direction that changes either repeat rate.

[Checks](test_marked_rings.py) · [Six paths and controls](marked_volume.json) · [Regional instruments](contact_tensor.md)

## 2a · Keep the same preparations

Use the prepared Level 4 path 291–290–481–483–480 and the correlated reference R at the first A. Keep both contacts live for the transmission survey, including the read at 291 during its wait. Write A = a⁻² for relative signal area and V = 1/(a²c) for relative signal volume. Use the same unlabelled mixture of 11111, ψ and R with probabilities

    u = 8(1−a⁻²),    t = 2u+4(a−1),    1−u−t,    1 ≤ a ≤ 1.01.

Then c = a⁻², so V stays **exactly one** by the preparation and channel formulas. Use slopes per unit a−1 at one. The preparation derivative is 16 times the change to 11111 plus 36 times the change to ψ. The [outer and inner odd rates](stationary_pair.md) on unprobed copies give o′ = −16/3 and i′ = 20/3.

Measure the three regional **rest** entropies Hⱼ on separate copies without the extra read at 291. Keep the selected ticket, basis and all answers, including skips. These are the conditional entropies of the [eight-slot protocol](contact_tensor.md). The single joint entropy of the first visit in the marked study is a different register. With j = 1,2,3 the three proposed radius indices, the measured slopes give

    Dⱼ = (2400 j / ln 2) Hⱼ′
       = (6,96,366)ⱼ o′ + (12,84,204)ⱼ i′
       = (48,48,−592)ⱼ.

The test checks the three slopes directly from colour probabilities and the opposite slopes from the independent remote pulse and tag tables. A repeat-rate error ε per preparation costs at most 4(16+36+52)ε in either odd slope, hence less than 24 on D₃ at ε = .0001. This checks the sign under exact settings. Finite precision alone does not establish exact volume matching.

## 2b · One area calibration

Try identifying the **same fractional** A,V at each of three nested proper balls with Euclidean reference radii jL. On this curve V′ = 0 and A′ = −2. [Fixed-volume stationarity](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) would require Hⱼ′ + η 4π(jL)² A′ = 0. In units of ln(2)/4800, the three required values of η 4πL² are

    Dⱼ / j³ = 48, 6, −592/27.

The third sign alone rules out a positive coefficient there, even allowing each radius its own positive area gain. This is a first variation. A finite entropy difference would test a different comparison.

**Changing how volume is read.** On any stationary tangent shared by the three volume constraints, one common fractional area slope and one calibration require D₂ = 8D₁ and D₃ = 27D₁. The two differences are 48o′−12i′ and 204o′−120i′. They vanish together only at o′ = i′ = 0. This holds even if the volume is chosen by an independent instrument. For example, retaining a fraction λ of the outer gain change, c−1 = λ(b−1) with b = (1+3o)/2, gives at fixed V and unit a slope

    D = (16+8/λ, 112−16/λ, 272−216/λ).

Every positive uniform retention up to the sharp-reader bound 1/4 fails the outer sign. At zero retention use one part 11111 to two parts ψ as the unlabelled admixture into R. Both A and V stay one while D₁ = 2/3.

This excludes reusing this single fractional survey under the stated identifications, including the assumption that it reads the unprobed material despite the measured disturbance. Genuine spatial surveys may give different fractional areas or different fixed-volume directions at different radii. There is no independent proper ruler, physical area conversion or gravitational strength in the test.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_marked_rings"
~~~
