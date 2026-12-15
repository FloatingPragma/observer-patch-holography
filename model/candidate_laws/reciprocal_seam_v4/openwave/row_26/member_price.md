# A missing neutral can raise the price without changing any first-sweep charge count

**Every sharp replacement of an upper U by a vacancy V on a closed repair tree leaves the complete distribution of lower L reports unchanged through the first sweep.** Yet the active price can increase by π/4 radians per matched count. This rules out inferring that price from any entropy or volume computed solely from those L reports. One further visit can reveal the replacement to a single charge reader.

[Rates and observer addresses](member_price.json) · [Calculation](member_price.py) · [Full-sector checks](test_member_price.py)

## 2a · Count the same visits

Use the [three linked examples and field panels](member_correlation.md) of the Level 202 radius 13,952 catalogue, release 20261203-electric-seams-v1, campaign 20261213-v4-r13952-01, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. The archive fixes initial letters and local priorities. These predictions use fresh copies, supplied incoming field f = 0 or −1, unchanged exterior and the [registered release](../../SPEC.md). One matched count includes waiting holders. A sweep visits every internal edge once. No conversion to elapsed seconds is assumed.

On the control copies replace any fixed subset of the original U labels by vacancies. U and V both have zero charge. Leave all lower labels and fields untouched. On separate runs stop just before each comparison and measure the active odd signs and the electric readings as in [the price test](neutral_control.md). Compare with an intact run. Also take terminal charge reports on independent copies at each stop. All attempts count.

## Why the price changes

At any first-sweep prefix, tally each label on either side of an edge. Only that edge can change the tally, and only once. From a final word of labels one can therefore recover each exchange of unlike labels. There is no interference between different paths to the same word. Before an edge is used its field is fixed and its two components evolve independently, with sharp total inventories on each side. A swap of unlike endpoints would change those inventories, hence contributes zero to the mean swap. Equal labels contribute one. In particular twice the odd probability equals the probability of unequal labels just before that visit.

L exchanges with U and V with the same probability. Any U–V exchange leaves the charge word intact. Summing over the neutral labels therefore gives the same charge law at every stop and the same electric law, since edge fields follow the changes in charge tallies. This covers the entire word of lower reports, including every member count derived from it. At an active edge the price difference, substituted minus intact, is exactly

    Δ = (π/2) ΔPr(odd) = (π/4) Pr(UV or VU).

Sum over disjoint edges in a visit. A single removal gives at most π/4 because there is only one vacancy. Replacing all U gives zero. These are differences in current active means. They do not count the cost of procuring the substitutes or operating the detector.

**Stronger equality for coherent neutrals.** Keep the initial L locations sharp and allow an arbitrary common preparation on the other slots at fixed vacancy count. At a first-sweep stop the final L word uniquely fixes every previous L transfer by the same tally argument. Along that path each untouched neutral pair undergoes a unitary and each selected stay or transfer at an L–neutral pair transports neutral labels by an isometry times a scalar independent of them. The norm for the word therefore does not depend on the neutral input, even with entanglement. On an unused edge an L–neutral swap still changes a sharp component L count. Only the odd answer of a neutral–neutral pair can give extra price, and it remains nonnegative. Its probability can now depend on coherence. The sharp substitution formula and table below require a definite assignment or a classical mixture.

## All sharp assignments in one pass

Start each neutral home with its own unit row in a table p and each L with a zero row. At a fresh edge a→b, let x,y be its endpoint rows and u,v their respective sums. Let t₋ and t₊ be the [registered transfer probabilities](member_correlation.md#why-a-change-is-visible-for-either-field) for changes −3 and +3 of that edge field. Move fractions

    r = (1−v) t₋ + v/2      s = (1−u) t₊ + u/2
    pₐ′ = (1−r)x + s y       pᵦ′ = r x + (1−s)y.

For any selected subset, summing the corresponding columns gives its vacancy probabilities. Indeed the opposite component is independent. A neutral trades places with L at the stated transfer rate. Two different neutrals exchange with probability 1/2. Assigning that same probability to equal neutrals changes no measured label. The table thus works simultaneously for every sharp subset without assuming observers can track individuals.

The symmetric pair weights before the update are xᵢ yⱼ + yᵢ xⱼ. Sum the weights crossing from the chosen subset to its complement to obtain Δ in units π/4. Summing all single-deletion answers gives 2uv. Any fixed pair contributes on at most one contact in the sweep. The two starting homes must lie in different previously connected components, which merge irreversibly at that comparison. With positive stay and transfer probabilities, the weight is positive exactly when the path from both homes increases in visit order towards that contact. This follows by following the positive coefficients in the table. The receipt lists the three unordered pairs in lexicographic order of neutral homes and the single-deletion readings in trillionths.

| Group | Replaced home index | First change | Excess in units π/4, f = 0 | f = −1 |
|---|---:|---|---:|---:|
| 4077605815 | 0 or 2 | Visit 1, link 02 | 1 | 1 |
| 4077605815 | 3 | None in this sweep | 0 | 0 |
| 4078072624 | 4 or 5 | Visit 2, link 45 | .500302 | .500034 |
| 4078072624 | 1 | Visit 3, link 24 | .187349 | .187282 |
| 4078970365 | 1 or 2 | Visit 3, link 02 | .250000 | .250000 |
| 4078970365 | 3 | None in this sweep | 0 | 0 |

The index is zero-based in each receipt's list of named homes. The checks compare the table against all eight assignments per group and field, using the complete generators and counting every charge word.

## A held check at the first repeated visit

In 4078072624, observer 1359747482 (index 3) reports L after visits (01,35), (02,45), (24), (01,35). Compare intact copies with vacancy at 1359747481 (4). On a control keep an unread copy of the L answer at 3 after visit one.

| f | Intact | Vacancy at 4 | With first copy, either |
|---|---:|---:|---:|
| 0 | .065075 | .135178 | .375226 |
| −1 | .099091 | .126525 | .375226 |

Here is an independent reduction. Let G(E) be the two-place evolution with L first, generator diag(E²,(E+3)²)/108 + (π/4)(I−swap). Orient from 3 to 5 and from 5 to 4. Set e = −f−3, (a,b) the first column of G(e), and r the first diagonal of G(−f). For a return of L at 3, it can stay at 3 or go to 5 and back. A transfer from 5 to 4 cannot return by count four. The 24 turn acts away from the final 35 exchange and drops out of the comparison after summing spectators. Keeping the intervening electric phases gives the two amplitudes up to common phases,

    X = a² exp(−2i(e² + f²)/108)
    Y = b² r exp(−i(2(e+3)² + f²)/108).

On the stay path, the 45 neutral comparison leaves overlap c with its input. It is 1 on UU and (1−i)/2 on VU. Any orthogonal outgoing part contributes to the stay probability only. The result is |X|² + |Y|² + 2 Re(conj(Xc) Y). The first copy removes this cross term. A .005 total error per measured probability resolves both contrasts. The independent numerical checks agree within 10⁻¹². No finite-shot accuracy is presumed.

### Calibrate the fourth answer from the second price

Keep that charge layout and allow arbitrary coherence of the neutral labels on 1,4,5 at fixed vacancy count. Write p for the initial odd probability of 45. On the stay path the even and odd parts acquire relative factors 1 and −i, so c = 1−(1+i)p. On the return path the label from 5 comes back and 4 is unchanged at their encounter. Any subsequent operation on 4 and spectators acts identically on both interfering paths and preserves the overlap. The second comparison has a neutral pair at 45 with probability |a|². Its other active edge 02 always has L at 2. Therefore the second active price increment and the fourth L change relative to intact are

    Δ₂ = (π/2)|a|² p
    δ₄ = 2 Re[(i−1) conj(X) Y] p.

The ratio δ₄/Δ₂ for nonzero price is .178407 at f = 0 and .069855 at f = −1. The coefficients are fixed before the fourth reading. A vacancy only at 1 gives zero on this comparison, one at 4 or 5 gives p = 1/2, and an antisymmetric combination on 45 gives p = 1. The [test](test_member_price.py) compares the full response matrices on all four vacancy-count sectors.

The field calibration matters. In an extra supplied control f = −2, the 35 detuning changes sign relative to f = −1, leaving |a|² and the second increment identical. The ratio changes to **−.041065**. Removing just U at 4 now reduces the fourth L probability by .016127. The same price can predict opposite changes under different fields.

**2b · Scope.** Even the full first-sweep L distribution fails to determine the active price across these preparations. The fourth visit shows why time and the chosen measurements matter. The equality does not cover a load reading, coherence between different initial L locations or repeated edges. Nor does the price difference define a positive individual rest energy. It measures a comparison between neighbours. A gravitational source, proper volume and their calibration still require a separate implication on these records.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.member_price" | diff - model/candidate_laws/reciprocal_seam_v4/openwave/row_26/member_price.json
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_member_price"
~~~
