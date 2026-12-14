# Can a local pulse supply the energy inferred from strain?

**The alternative energy from the [momentum and work calculation](momentum_work.md) cannot have a common three-holder reading of work at the end of these two guides.** Either its response depends on a phase invisible to launch measurements of the three local marker colours, or the same local preparation changes its response when the two far holders are removed. One of the discrepancies exceeds .05618 in the proposed pressure units, even with independent constants for the two energy branches. The existing score Q passes this test.

[Endpoint records](strain_probe.json) · [Calculation](strain_probe.py) · [Independent mode and derivative checks](test_strain_probe.py)

## 2a · Which comparisons decide this?

Use the [standing-wave releases](standing_strain.md) on 288–291–290–481–483–480, numbered 0 to 5, and on the first four alone. Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups with supplied coherent preparations. Keep the exterior and equal charges. A sweep F uses A then B and takes two continuing records including waits. Remove the common electric phase.

Let eⱼ denote the marker at j. Prepare one of two differences d and let observer 288 set a local marker phase −φ before release,

    near d = e₂−e₁,      remote d = e₃−e₄,
    z(φ) = [exp(−iφ)e₀ + (1+i)d/2] / √2.

Use fresh copies at φ=0 and π. For an energy assignment H write its mean as E(φ). The contrast E(0)−E(π) equals **−2 E′(π/2)** exactly for any fixed Hermitian H, since the interference is a single harmonic. It equals Re[(1+i)e₀†H d]. Call the near contrast Lₙ on n holders and the remote contrast J₆. This actuator varies phase. It does not displace a physical wall.

For the [local source score](action_probe.md), compare adjacent colours at release in a common random basis from the four specified bases. Each p=1−2 Pr(match). Sum twice the end odds and at each interior holder add the upcoming odd probability plus twice the other link's odd probability after turning the upcoming pair alone. These isolated turns are supplied terminal analysers. The six-holder test independently checks the same sum from ordinary stops 0,1,3 on the whole guide.

| Guide and preparation | Q(0) | Q(π) | Contrast |
|---|---:|---:|---:|
| Six, near | 4 | 2 | 2 |
| Four, near | 4 | 2 | 2 |
| Six, remote | 3 | 3 | 0 |

A per-match absolute error ε gives at most 2(3n−2)ε per score, hence 64ε for J₆ and 104ε for L₄−L₆. This sensitivity is for Q only. The alternative energy has no calibrated work meter here.

## 1 · An identity for every sweep-conserved energy

Require a mean linear in the preparation probabilities, represented by a fixed observable on each guide, and conservation on every one-marker input after a whole sweep. Then its one-marker block H commutes with F. No particular energy is assigned to the uniform and alternating modes.

Use the three measured pitches k=π/3, π/2, 2π/3 in order, on 6,4,6 holders. Let ω=acos((1+cos k)/2), s=sin ω. Sweep phases are π/2±ω. Put M=(E₊−E₋)/(2s) using the respective mode energies. Then

    M₁=L₆+J₆,      M₂=L₄,      M₃=L₆−J₆.

To see this, take q=π−k and list the sites as 0,1,3,5,4,2 or 0,1,3,2. In list position ℓ write u=cos(qℓ), v=sin(qℓ). The two matchings reflect ℓ about 0 and 1/2 respectively. On (u,v), A acts as diag(1,−i) and B as αI+β times the reflection, with α=(1−i)/2, β=(1+i)/2. The first row of F is (α+β cos q, −iβ sin q).

Normalize each mode to component one at site 0, writing it u+b₊ v or u+b₋ v. Their eigenvalues differ by −2s, so the mode difference divided by 2s equals −(1+i)v/sin q. In site order this is (1+i) times the near difference plus, respectively, +1, 0, −1 times the remote difference inside the same factor. All sweep eigenvalues are distinct on this sector. The remaining one-dimensional harmonics have eigenvalues 1 and −i. Thus H acts on each mode by its energy. Apply row zero of H to the normalized difference and take the real part to get the identities. The [checks](test_strain_probe.py) also vary the mode energies freely and compare direct phase derivatives.

## 2b · What fails for the alternative energy?

The local hypothesis is that the mean work contrast at 288 is determined by a fixed observable of the marker colours on sites 0,1,2 at launch, with the same calibration on both guides. Observer 288 knows the chosen phase. We exclude actuator settings, preparation labels and guide-size metadata from this proposed material work reading. This holds for a fixed sum of terms on adjacent triples if those involving 288 are unchanged. The remote phase gives identical local statistics because the other marker location lies outside that set. The near inputs agree across lengths. Hence J₆=0 and L₄=L₆ are necessary. A later reading after signals return from outside the triple need not obey this restriction.

Continue the measured pressure relation through the pitch interval and impose the smooth group and adiabatic work equations in [the preceding test](momentum_work.md#what-energy-would-obey-the-relations). They imply, in work units,

    s M = 2s−ω+δ,

where δ is half the difference of the two arbitrary integration constants. Even a separate common offset on each guide cancels. Let t=(s₃−s₂)/(s₃−s₁), so s₂=t s₁+(1−t)s₃. Eliminate δ by the same interpolation. This requires

    L₄−L₆ + γ J₆ = [tω₁+(1−t)ω₃−ω₂]/s₂ = .08377677…,
    γ = [(1−t)s₃−t s₁]/s₂ = .49106840….

The sign is strict by convexity of arcsin on this positive interval. Divide by 1+|γ| for the lower bound on the larger discrepancy. At the common zero of the earlier calculation J₆=.134336. Choosing δ to cancel it gives L₆=.059432 and L₄=.143209. In contrast the measured Q gives M=2 at every pitch and agrees with both local checks.

This rules out **one combination** of a proposed strain energy and a short local work law. It does not exclude longer support, a size-dependent boundary contribution, work exchanged with additional variables, or a different continuation of the pressure. No proper strain, independently weighed energy or gravitational response has been recovered from this phase operation.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.strain_probe"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_strain_probe" "$m.test_momentum_work"
~~~
