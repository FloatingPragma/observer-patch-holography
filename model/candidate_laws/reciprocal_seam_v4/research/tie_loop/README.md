# Can two routes reveal a charge that a path misses?

**Yes.** On a shortest enrolled loop, observer 1 recovers a neutral upper with probability **13/32**. A colour or lower returns with probability **9/32**. Those two charged reports look alike until the holders compare the signed link readings. A complete turn leaves a circulation even when the returning stock is unchanged.

[Replay](study.py) · [All seven histories and controls](result.json) · [Tests](test_study.py) · [Funded tie on an open path](../tie_code/README.md) · [Two-tag contact](../tie_scattering/README.md)

## What is supplied

Use the enrolled Level 1 graph of release `20261203-electric-seams-v1`, seed `2026120113`. The [source check](../work/source_check.py) authenticates the mounted manifest with SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` and the deposited archive with SHA-256 `7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e`. There are seven shortest cycles of length five. Among every start and orientation choose the lexicographically first, **1 → 18 → 28 → 66 → 25 → 1**.

The graph supplies the connections. Use fresh loads, funded links and the displayed visit order. The experiment extends the [coherent tie](../ties/README.md) to a loop, retaining each change of flux. It supplies one visit per link in sequence, with matched comparisons on the participants' own records. No extra phase, field step or translation from visit count to duration is used.

Start with one single at 1 and vacancies elsewhere on the rim. Read outward flux f in thirds along the arrows. The five initial readings all equal m, zero for the first comparison. Place a reserve 36−f² on each link. Every move uses the same [funded exchange](../work/rule.py) and leaves f² plus reserve equal to 36, in units of 1/18. Nine suffices for all sharp m=0 trials. The common larger budget covers the controls including |m|=|q|=3 on a link where the changes add. Every reachable move is funded.

Hold the exterior 1 → 3 → 0 → 4 fixed. The first outward reading is q, the charge at launch, followed by the partial sums including each subsequent charge. For q=+1 put charges −3,+1,+1 at 3,0,4. For q=−3 put +1,+1,+1 there. For q=0 put three neutral uppers there. Other sites are vacant and other links read zero. This balances every outward sum, including the exterior, with no circulating component forced by the held reference. Trials with different charges are separate preparations.

## Two ways home

Let a=(1−i)/2 and b=(1+i)/2 be the stay and move amplitudes on a single beside a vacancy. Two empty endpoints do nothing. For the single to finish at 1, it must stay on the first and last visits or move on every visit. The first alternative has amplitude a² and ends at circulation m. The second has amplitude b⁵ and ends at m−q. The changed link and reserve are part of every arm.

| Charge | Receiver 1 | 18 | 28 | 66 | 25 | Signed change on each link after a full turn |
|---|---:|---:|---:|---:|---:|---:|
| Upper 0 | 13/32 | 1/4 | 1/8 | 1/16 | 5/32 | 0 |
| Colour +1 | 9/32 | 1/4 | 1/8 | 1/16 | 9/32 | −1 |
| Lower −3 | 9/32 | 1/4 | 1/8 | 1/16 | 9/32 | +3 |

The table gives marginal address probabilities on sharp m=0 copies. The charged routes leave orthogonal records. Their probabilities add, giving 1/4+1/32. For the upper the amplitudes add, contributing an extra 1/8. A read of the signed change on a fresh terminal copy can separate the two charges. The complete turn itself has probability 1/32 for either charge. For the upper no such route probability is inferred from a coherent return.

In the [receipt](result.json) each sharp history lists every visit, with s for stay, m for move and a dot for an idle pair. The letters index the calculation. An observer storing those letters during the visit sequence would implement a different experiment.

## Can the route information be undone?

On fresh sharp copies make no terminal address read. Reverse the visits and apply three half visits at each step since T⁴=I. Count success only on recovering both the initial address and all five original links with their reserves. All three charges recover with probability one. If an unread pointer first copies the terminal 1–18 flux, the neutral recovery stays one and both charged recoveries become **1/2**. For either charge that link tells whether the first move occurred. It separates two orthogonal alternatives of weight 1/2. Their return probabilities now add to (1/2)²+(1/2)². This control recovers coherence by reversing the operation on the retained records. Simply discarding a distinguishing record cannot recover it.

## Which change belongs to the preparation?

Supply coherent launch amplitudes αₘ across circulation sectors, including their compensating reserves. For an N-link sweep with every alternative funded, summing the probabilities of each final circulation gives

    J(q) = Σₘ conjugate(αₘ) αₘ₊q
    P(return) = 1/4 + 2⁻ᴺ + 2 Re[conjugate(a²) bᴺ J(q)].

The price of every link is still fixed. Choose equal weights on 0 and d, testing d=1 and d=−3. The charged return stays 9/32 unless |d|=|q|. In that case a plus preparation gives **11/32**, a minus preparation **7/32**, and an unread copy of m **9/32**. For the relative phase +i at d=q the forward and reversed sweeps give 11/32 and 7/32 respectively. Reversing the sweep describes the same prepared fluxes with opposite orientation. The neutral return stays 13/32. The launch coherence and the extra pointer are supplied controls. The smallest of the stated nonzero probability shifts is 1/16, so absolute errors below 1/32 per probability would separate the corresponding readings.

**An exact ambiguity.** Use the same three-sector launch on the upper and the charged label, with (m=−d, 0, d) amplitudes (1−i, 2, 1+i)/√8 and d=q for the charged label. Now J(q)=(1+i)/2. Every forward terminal address probability for the charged label agrees with the upper. Reversing the sweep or copying the initial m gives the original 9/32 charged return again. A single address table cannot identify the charge without the preparation or the signed link reports.

The signed shift on a completed circuit is a feature of the transport rule. The length dependence in this return experiment is fixed by the number of moves, and the charge selectivity is fixed by the circulation overlap prepared by the holders. The same q predicts every scale in this test. There is no independent coupling change or onset from a lightest charged excitation. This supplies a counterexample to extending the path's position-only equivalence to loops. It changes no row grade.

## Replay

Run from the research root. Omit `--mounted` for the deposited archive alone. The tests compare the closed formula on lengths five through eight. Only the five-site sweep uses the authenticated rim.

    m=model.candidate_laws.reciprocal_seam_v4.research.tie_loop
    .venv/bin/python -B -W error -m "$m.study" --mounted
    .venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider --pyargs "$m.test_study"
