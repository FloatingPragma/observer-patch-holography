# Two central observers recover the three source changes

The [one-visit repeat experiment](one_visit.md) extends the profile inference to arbitrary layer-stationary colour preparations with a different instrument.

**290 and 481 can predict the unprobed six-holder score, its pressure and the three regional entropy slopes after just B then A.** They need two pulse settings and separate terminal measurements. The result holds on the stationary marker family. It gives an independent prediction for observer 288.

[Calculation](central_pair.py) · [Receipt](central_pair.json) · [Full colour checks](test_central_pair.py) · [Source and entropy definitions](six_radii.md)

## 2a · What to measure

Use the six-holder guide 288–291–290–481–483–480 indexed 0 to 5. This is a simulated follow-up on release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the exterior and common electric term fixed. Count continuing records including waits from a matched B origin. From an A origin allow one unprobed A first. The orientation, addressed [signed ports](../row_27/port_pulse.md), holds and terminal analysers are supplied. Pulse slots have separate timing.

On fresh trials give colour 2 at **both** 290 and 481 three pulses of the same sign, totalling φ = ±π/2, just before B. Run B (01, 23, 45), then A (12, 34). At the second count measure one of the following, keeping every result.

* **h** is 290's frequency of colour 2.
* **X** is the mean product of two local signs, compared later. Each holder reads ±1 on the normalized sum and difference of colours 1 and 2, and 0 on colour 3.

Write o,m,i for the outer, middle and inner odd-rate changes from the dephased marker. On the [six-radii launches](six_radii.md) and their mixtures, or these marker differences added to a uniform three-colour reference when positive, the off-diagonal changes at cyclic distances 1,2,3 on the list 0,1,3,5,4,2 are −o,−m,−i. The diagonal changes vanish. The reference hit r is 1/6 or 1/3 respectively.

In complex amplitudes the italic unit i denotes √−1. In the rate formulas below i denotes the real central change. The paired pulse commutes with B, which preserves the pooled input. The outgoing amplitudes at 2 and 3 are a exp(iφ) times the corresponding central amplitude plus b times the adjacent outside amplitude, with a=(1−i)/2 and b=(1+i)/2. The sign product reads twice the real part of the 23 coherence on this marker block. Entries 23 and 14 both contribute −i in source notation, while 24 and 13 contribute −o. Thus

    h = r − m sinφ                  X = −2i − 2o sinφ
    o = (X− − X+)/4                 m = (h− − h+)/2
    i = −(X− + X+)/4                ΔQ = 2X− − 3X+ + 2(h− − h+).

The [balance identities](stress_balance.md) give mirrored score changes 2o, 2o+m, o+m+i from the end inward, zero flux and sweep-mean pressure change o. Apply the [regional weights](six_radii.md) to these scores. In particular D₁ = 9(h− − h+ − X+)/2. The four measured means each within ε imply error at most 9ε on ΔQ. The inference concerns fresh unprobed copies. The pulses can change the score on the measured trials.

**Why a second count?** Through the first B the central pair is isolated. Tracing out the rest removes every outer and middle difference. No apparatus acting only there with independent ancillas can distinguish either at that stop. Skipping A or pulsing all six leaves h=r and X=−2i. The lower bound concerns the B origin. A paired pulse immediately before A works in one A visit.

**One-holder check.** Use only 290 and measure the hit at the same second count. Subtract its idle rate from each of three trials. A phase φ just before B gives (cosφ−1)o/2 − sinφ(m+i)/2 by multiplying both matchings. Immediately before A it gives −m sinφ. For π before B, π/2 before A and π/2 before B call the differences p,b,c respectively. Then (o,m,i) = (−p,−b,p+b−2c). Six signed slots suffice for π. Match any idle time with holds.

## Sharp starts and a held prediction

Use the [five-layer preparation](central_record.md) and pool every pulse setting. A sharp start at 290 gives X±=+1/3 and Q=7/3. Starting at 481 gives X±=−1/3 and Q=3. Recording the side after the first exchange gives X±=0 and Q=8/3 in either arm. The weak 481 bias t=1/128 on the full reference gives X±=−1/384 and ΔQ=1/384. For independent trials at 288 the [signed count-five difference](../row_27/echo_depth.md) predicted by (−o−4m+i)/8 is respectively −1/48, +1/48, 0 and +1/6144. The tests propagate that separate detector directly. These are exact model expectations, with no sampling precision assumed.

## 2b · Limits of the inference

Stationarity alone is insufficient. Mix equal parts of two independent-product preparations with per-site colour probabilities (1/2,1/6,1/3) and (1/6,1/2,1/3). Both are diagonal and unchanged by swaps or these pulses. All the above central means match the uniform reference. But every odd rate is (1−Σp²)/2 = 11/36 instead of 1/3, so ΔQ = −4/9. A [direct repeat](live_source.md) separates them. The central test needs the stated preparation class. Proper volume, stationarity of entropy at fixed volume, and the identification of this score with gravitational stress remain open.

### One extra reading resolves stationary diagonal backgrounds

Allow any positive preparation given by a diagonal three-colour background plus one of the marker contrasts above, with the background unchanged by each layer. Its diagonal weights are equal across permutations of each word. Indeed each adjacent transposition has a nonzero entry of its layer between the corresponding words, and a stationary diagonal matrix commutes with that layer. The adjacent transpositions generate all permutations. This leaves 28 possible occupation triples and their mixtures. The receipt lists the response of every one of them.

The background contributes zero sign product and a common hit probability at both phase settings. The paired equations therefore still give the marker contributions o,m,i. On separate unprobed copies measure the [ordinary four-basis repeat](live_source.md) at 290 across B. If its frequency is r₀ then p₂₃=3−4r₀. Relative to the uniform tracial reference the common odd offset of the diagonal part is δ=p₂₃−1/3−i. Add δ to each of the three inferred changes. In particular

    ΔQ = 10o+4m+2i+16δ = 6X−+X++2(h−−h+)+16(p₂₃−1/3).

Each measured frequency or mean within ε gives ΔQ within 75ε. The diagonal control above is now correctly assigned −4/9. The background restriction matters here. The [shared visit](one_visit.md) uses three other comparisons to remove it.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.central_pair"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_central_pair"
~~~
