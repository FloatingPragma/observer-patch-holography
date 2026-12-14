# A single receiver and a common action scale on both bridges

**One addressed pulse and a terminal colour reading suffice.** On both charged contacts the same action difference gives the same change in hit frequency, **.13660030**. The receiver needs the electric readings to choose the sampling probabilities. Applying exactly the same probabilities on both bridges fails. No observed entropy or trial gain enters that choice.

[Replay](charged_gain.py) · [Frequencies and weights](charged_gain.json) · [Independent checks](test_charged_gain.py) · [Unpulsed comparison](charged_words.md)

## 2a · Which measurement changes?

Use the two [colour and vacancy releases](charged_words.md), separately, on the Level 4 chart of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The first owner is 481 or 480 and its partner is 483. In CV the first holds the colour. In VC it holds the vacancy. Keep the same field write and fixed exterior. These are simulated follow-ups on the recorded wiring.

Use fresh copies and choose one column of the following table. If signed, just before release apply **one** [π/6 setting](../row_27/port_pulse.md) to the first address. Use a uniform choice among the twelve native ports, acting on the colour, leaving a vacancy unchanged. Do not check which is present. At the stated number of matched visits from release the first owner reports its letter. A hit means any colour. Count every trial. For the joint entropy check, also read the partner at that stop.

| First owner | 0 idle | 1 minus | 2 idle | 3 plus |
|---|---:|---:|---:|---:|
| 481 | .147510 | .354633 | .143640 | .354217 |
| 480 | .044177 | .456260 | .043307 | .456257 |

Use the full probabilities in the receipt. Idle means no pulse. Single-site coherent addressing, common axes, timing and selected preparations are supplied. The [retained booking](../../../reciprocal_seam/SPEC.md#material-repair-and-booked-measurements) has one setting on its enrolled support. If only a common exposure of both owners is available, this particular calibration fails.

Take the same three input phases z in (√3 |CV⟩ + z |VC⟩)/2 with the colour chosen uniformly. The independent action check uses the earlier electric and odd sign readings on **unpulsed** copies.

| First owner | Hit, z = 1 | Hit, z = −1 | Hit, z = i | Difference with common pulse | Difference with other bridge's weights |
|---|---:|---:|---:|---:|---:|
| 481 | .433327 | .569927 | .501627 | .035502 | .165745 |
| 480 | .431932 | .568533 | .500232 | .005100 | .107235 |

The difference is minus less plus. The i trial has the midpoint price despite a distinct response at each signed setting. The inferred difference on each bridge is √3 π/4 radians per comparison. Absolute errors .0001 per hit rate cost less than .001 radian per inferred mean given the declared units, exact settings and sampling weights. A total variation error ε in the lottery adds at most 9.96ε radians.

## Derive the sampling rule

Let g = π/4, d = (E_CV²−E_VC²)/216, μ = g + (E_CV²+E_VC²)/216, w² = g²+d². The two field pairs (4,3) and (1,0) give d=7/216 and 1/216. In each colour block the generator is H = μI + dZ − gX with the usual Pauli matrices and Z positive on CV. The omitted exterior is fixed. Use these readings and constants before seeing the trial data.

The [three-colour register](contact_words.py) gives the benchmark entropy slope ln 2/(8g) per radian at uniform product. The [charged register](charged_words.md#the-conditional-entropy-balance-and-its-limit) at I/6 has a first-letter slope ln 3 times the hit change. Thus set ν = ln 2/(4 ln 3). The required pooled hit probability a must satisfy

    2a − 1 = (ν/g) ⟨H−μI⟩.

Each setting preserves the uniform reference. The six complete words remain equiprobable there. At each known setting the completion count is three on vacancy and one on colour. Its mean log change cancels the first-letter entropy slope. The comparison uses slopes conditional on settings, averaged with their prescribed probabilities.

For n visits and launch sign s = 0,−1,+1 put

    A = 2dg sin²(nw)/w²,     B = g sin(2nw)/w,     C = 1−2g² sin²(nw)/w²,
    u + iv = (2 + exp(i s π/6))/3.

The unpulsed twice-hit-minus-one effect has diagonal C,−C and upper off-diagonal −A+iB. The twelve rank-one port projectors average to I/3. Pulling through the pulse multiplies the off-diagonal by u−iv and leaves the diagonal unchanged. Thus its X,Y,Z coefficients and normalization are

    (x,y,z,1) = (−uA+vB, −uB−vA, C, 1).

Solve for the four probabilities whose weighted sum of these columns is (−ν,0,νd/g,1). This operator equality covers arbitrary input coherences on all six labels. The [checks](test_charged_gain.py) also propagate the actual contact and colour projectors and reconstruct the bulk entropy derivative independently. A common pulse commutes with the release and cancels.

## How short can this comparison be?

Restrict to one fixed receiving end, no early record, no intervention during release and a uniform native port at launch with either sign or idle. Allow any nonnegative lottery over 0 through 3 visits. The target is the specified common gain on **every** input.

* For 0 ≤ d ≤ 7/216 all four probabilities exceed .01. Without (1,−) every available column has x+.09y > −.132. Without (3,+) each has x−.09y > −.132. The target gives −ν < −.157 for both. Hence both signs and the third visit are necessary.
* On each of the two actual links no three settings suffice. The ten distinct columns include one for stop zero. Appending the target to each of the 120 triples gives an absolute determinant above .000002. Directed interval arithmetic checks these inequalities and uses Cramer's rule on 28 subintervals for the continuous range above.
* Every nonzero-stop x at d=1/216 exceeds its counterpart at 7/216 by more than .033. No single fixed lottery through three visits can hit the same nonzero target x on both. The **rule** transfers, using the local field. This minimality does not cover another detector or a modified reference.

**Scope.** This constructs an action reader with a predetermined normalization. The calibration was chosen to reproduce the colour conversion. It supplies no independent derivation of a universal coupling. The measured target is the initial unpulsed material generator, excluding work by the pulse apparatus. The comparisons supply neither a field-mediated scattering law nor a conversion from this generator and the completion counts to stress and proper area on the same regions.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.charged_gain"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_charged_gain"
~~~
