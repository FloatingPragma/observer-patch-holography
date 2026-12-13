# Does a moving group of three positives carry a unit charge?

**The strongest compact signal in this launch is neutral.** After 84 counts the three positive reports fit in seven consecutive holders with probability .773564. Require those holders to give a net charge of +1 and the probability falls to .161244. Moving the negative return 175 sites away at preparation gives .161334 on the charge test. A detector resolving each probability to ±.001 sees the large effect on the first comparison and cannot resolve the small difference on the second.

[A launch bound for twelve sweeps](sweep.md) · [The measured direction and centre](phase.md) · [Separated preparations with matching delays](harmonics.md) · [Two observers record separation and return](return_mask.md) · [Prediction from a four-holder calibration](cross_phase.md)

[Plan and follow-ups](PLAN.md) · [Calculation](bound.py) · [Terminal predictions](bound.json) · [Independent checks](test_bound.py) · [Local comparison](../../SPEC.md#the-local-comparison) · [Earlier remote trial](../charged_guide/README.md)

[The separation test](split.md) bounds the price of having no compact outcomes on the thirteen-holder launch. [The first visit](pump.md) isolates a change in the exchange signs even before any stock leaves those holders. The inferred price cannot be used as a conserved breakup energy.

## A measurement on the guide

Use the [2,049-holder route](../slice202/guide.json) from Level 202, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`. The [manifest](../slice202/receipts/level202-r13952/manifest.json) has SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07` and the guide SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. The archive supplies the route and priorities. The trials below are calculated follow-ups with a supplied coherent source.

Centre the launch at guide index 1025, holder 1375516533. The receipt gives all thirteen launch addresses from index 1019 to 1031 in order. Guide zero is 9,000 contacts from observer 0. Choose nine sites first, then thirteen as a wider check. Prepare singles 1, 2, 3 and 5, giving three positive replies of +1/3 and one lower reply of −1 in units of e. Allow each possible order on four distinct sites. Elsewhere use vacancies. Take zero exterior and each forward link equal to the signed prefix in thirds. Enrol every guide contact. Each observer counts its continuing records, including waits, from an agreed release, seven per priority sweep. Alignment and the ability to repeat the comparison are supplied. There is no measurement in flight.

At each of 0, 7, …, 84 counts on fresh copies compare the signed terminal charges. Keep every attempt. A seven-site event allows any interval of at most seven consecutive holders, chosen after comparing the reports. Use three detectors.

* **Positive** requires the three positive reports inside, ignoring the lower.
* **Unit charge** requires +1 in the interval. The lower must lie outside the span of the positives. The difference of the signed boundary readings also measures this charge.
* **Guarded** additionally requires at least one vacant holder separating the lower from the positives.

For a separate compactness test require all four inside seven. For **compact right**, also require both the positive centroid and the lower at least two sites right of 1025. These are joint terminal events, without following a particular constituent. Each comparison starts from the same launch centre.

| Preparation at count 84 | Positive | Unit charge | Guarded | All four | Compact right |
|---|---:|---:|---:|---:|---:|
| Nine, symmetric, +π/8 | .641117 | .129198 | .022717 | .632838 | .473963 |
| Thirteen, symmetric, +π/8 | .773564 | .161244 | .029462 | .765144 | .587028 |
| Thirteen, alternating minimum, +π/8 | .103853 | .011890 | .002888 | .098960 | .093973 |
| Thirteen, same symmetric amplitudes with alternating colour signs, +π/8 | .042158 | .005344 | .001505 | .039708 | .037750 |
| Thirteen, return moved right at launch, +π/8 | .161334 | .161334 | .161334 | 0 | 0 |

At thirteen sites the symmetric launch starts with all-four probability .841292 and compact right .030658. With +π/8 the all-four probability stays above .723 at all thirteen sampled stops. The final positive centroid and lower move on average +2.8414 and +2.8432 sites. With −π/8 the compact right probability is .00647 and compact left .57514. The rapid phase control π gives only .00758 for all four. A ±.01 error per frequency easily resolves the direction and phase contrasts. Separate releases do not give a trajectory or an all-time bound.

The remote control translates each possible lower position 175 sites right, preserving the amplitudes with their corresponding return labels. The initial positive aperture is .846211 on both. The initial local electric readings and the later availability of contacts with the lower change together. The positive and remote cones remain disjoint at indices 997–1056 and 1170–1230. In those cones the electric price separates as in the [remote calculation](../charged_guide/README.md#why-the-calculation-covers-all-colour-assignments). Hence the remote evolution factors and summing the final return outcomes is equivalent to propagating one orthogonal column per initial lower position. The earlier .251 upper bound covered a five-site positive launch with a remote lower. Neither new width is covered by it.

## What the electric readings alone constrain

Let the four occupied sites in ascending order be x₀,…,x₃, with consecutive spacings a,b,c. Put D = a+b+c. Let h equal a when the lower is first, c when last, and zero otherwise. In thirds the squared prefixes in the three gaps are (9,4,1), (1,4,1) or (1,4,9). Consequently, for every joint reply,

    108 V = Σ E² = D + 3b + 8h.

At the same positions the electric term charges more for an exterior lower. This remains a measurement identity under arbitrary coherent colour rearrangements. With U and G the unit and guarded events, their two indicators sum to at most h. Independent means on fresh copies therefore give

    Pr(U) + Pr(G) ≤ (108 ⟨V⟩ − ⟨D⟩ − 3⟨b⟩)/8.

For the wider positive kick the right side at count 84 is .237266. A lower separated by at least one vacancy costs at least two units of h. The direct sum .190706 obeys the bound. If the mean errors are δV, δD, δb, add (108δV + δD + 3δb)/8 to the upper bound. This constrains the aggregate charge measurement without an assumption that V is conserved.

## Choosing a launch without fitting the flight

Use the minimum mean of the seven registered matching generators on the launch interval,

    H̄ = V + (g/7) Σₑ (I−Sₑ),    g = π/4.

On fresh copies this uses link squares and calibrated full-exchange signs. Compress the generator to the launch support, retaining the diagonal g/7 for a stock at either outer edge that could exit the interval. This minimum is a preparation choice. No averaged generator is used after release. No mechanism selecting or creating this launch in the archive is presumed.

The unrestricted minimum must be symmetric in the three colours. On the full position and label basis the off-diagonal entries are nonpositive. Adjacent exchanges connect every arrangement inside the interval. Subtract the compressed matrix from a sufficiently large scalar identity and apply Perron–Frobenius. The lowest vector is unique and strictly positive. Permuting the three colour names commutes with the generator and preserves positivity, so fixes the vector. This proves the symmetry given the preparation rule. It supplies no colour singlet.

Also minimize with amplitudes alternating under colour permutation. In either case retain four positions and the lower rank. Each of the six positive permutations carries the reduced amplitude divided by √6, with the chosen sign. A colour pair contributes zero or 2g/7 to the mean generator. Its actual contact contributes 1 or −i after removing the electric phase. Reversing the sign at fixed symmetric amplitudes keeps all initial sharp positions, colours and link probabilities unchanged. The large difference in the table cannot be attributed to initial sharp profiles alone.

For exchanges with vacancies or between a colour and the lower, let Δ be the change of V from the first word to the second. Use the exact block

    diag(1, exp(iΔ)) exp(−i [g(I−swap) + diag(0,Δ)]).

Restore exp(−iV) on every output once per count. Only the exchanged link changes. Disjoint contacts thus factor even when the lower changes rank. Propagating the exterior limits one active edge at a time gives 999–1050 for the nine-site launch and 997–1056 for thirteen. No guide end is touched.

## A calibrated first response

Give the launch phase exp(ik Σⱼ(xⱼ−1025)). For every pair of words joined by a move one site into a vacancy, let u,v be the real unphased amplitudes in left, right order. Count each such pair once. Their exchange sign contribution is 2uv, accessible with the calibrated sign reader resolving spectator and unordered pair labels on separately prepared copies. The two alternatives must remain indistinguishable within the pair. All occupied swaps preserve the phase. It follows that

    ⟨H̄⟩ₖ − ⟨H̄⟩₀ = (2g/7) Σ uv (1−cos k).

For the first matching only, put w² = g²+(Δ/2)². Up to a common phase the outgoing right amplitude is

    i g sin(w) u/w + [cos(w) − i Δ sin(w)/(2w)] v exp(ik).

The odd part of its probability changes the four-site centroid X by a quarter of the right-probability change. Summing disjoint contributions yields

    (⟨X⟩ₖ − ⟨X⟩₋ₖ)/2 = (g/2) Σ_first uv sin(w) cos(w)/w · sin k.

For the wider symmetric launch the two coefficients are .47785837 and .08029892. At π/8 the mean price increment is .0363748 and the first odd shift is .0307291 sites. Direct propagation gives +.0145807 and −.0468774 sites at opposite kicks. The odd part removes a directional offset already present at zero kick. Reversing the colour signs alone gives exactly the same first response while the later compactness changes sharply. The calibrated launch price and first recoil therefore cannot by themselves identify a bound carrier. Switching work, a breakup threshold and physical mass calibration remain separate.

## Scope and checks

For [OW-13](../row_13/README.md) this supports finite transport of a screened group. No persistent isolated positive triple, flavour assignment or measured binding threshold follows. For [OW-14](../row_14/README.md), sum the charges within one, two and three sites of each outcome's four-site centroid. The wider positive kick gives means −.358303, −.267857 and −.125804 e at count 84. The centre was already negative at release. These readings do not supply the required pair of profiles, a physical radius or a mass ordering.

The [receipt](bound.json) orders kicks as 0, +π/8, −π/8, π. Each series starts at release. The sign keys 1 and −1 use the corresponding minima. For `reversed`, the preparation eigenvalues belong to the original symmetric minimum. Numerical results are double precision. The test compares every reduced column against full 120-word exponentials on an asymmetric path through two cycles, the two preparation eigenvalues per sign, the unrestricted minimum, both response formulas and a separate remote calculation. Replay checks the stored values to absolute tolerance 2 × 10⁻¹¹. This is numerical agreement, without a statistical error model.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$m.bound"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_bound"
~~~
