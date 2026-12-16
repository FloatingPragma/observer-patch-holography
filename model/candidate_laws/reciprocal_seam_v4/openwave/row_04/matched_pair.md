# Which private answer survives a matching arrival?

**2a · Four continuing writes.** Two positives can meet, separate and still deliver either of two complementary signs perfectly by comparing local records. At twelve writes even a joint colour reader after a sharp placement report must sometimes miss their original order. Their other sign survives every visit. These are predictions for a prepared pair, with no claim of binding or an individually traced trajectory.

[Registered visits](../../SPEC.md) · [Single-positive comparison](rail_tag.md) · [Opening and results](matched_pair.json) · [Replay](matched_pair.py) · [Tests](test_matched_pair.py)

## The appointment

The particle team's 16 December 2026 identity-openings survey supplies the ten rows and branch from 1597177451 to 1597177540. The [extract](matched_pair.json) pins both input files and the two Level 202 manifests for shot 0, release `20261203-electric-seams-v1`, radii 3,000 and 13,952. The team tested the positive frequency at 7540 with equal and orthogonal inputs. Here we independently replay the registered generator and test which joint answers follow. The archive supplies the registration, load and charge. The colours, release, held exterior and calibrated terminal instruments are simulated follow-ups.

Omit the prefix 159717. Start with positives at **7451** and **7540**. Both holders and their partners count continuing writes including waits from the aligned release. No intermediate reading or routing occurs. Use the first four rows once, or repeat on fresh trials to a later appointment.

| Write | Active pairs |
|---|---|
| 1 | 7448–7540, 7453–7445, 7461–7463 |
| 2 | 7451–7448, 7450–7453, 7461–7469 |
| 3 | 7453–7455, 7450–7461 |
| 4 | 7450–7451 |

Use the recorded fields in thirds, +3 on 7461–7469 and zero elsewhere, then separately +1 on 7450–7453 with its matched exterior. At the stop compare the full charge and load word, preserving colour within each answer.

## Four writes and two local settings

A positive missing at 7540 certifies a meeting at write 2. Indeed its first transfer to 7448 has charge change +4, probability

    p = (g sin ω / ω)² = .499046265305,   ω² = g² + (16/216)²,   g = π/4.

7540 has no later visit this sweep. On this branch B = 7448 stays positive and the other positive A ends at 7451 or 7450. The latter joint arrival has probability .24910647 over **all** trials. The colour map in order A,B is U = [(1−i)I + (1+i)Swap]/2 at the meeting. Later transport acts identically on the two colours. Otherwise B = 7540 retains the incoming colour and A elsewhere carries the first colour unchanged. Thus each sharp word multiplies U or I by a scalar independent of colour. Both branches count.

Use opposite colours in the order 12 or 21 at launch. Take Z positive for 1, X interchanging 1 and 2, Y taking 1 to i times 2.

* For order (12 positive), read Z at 7540, Y at 7448 and X at 7450 and 7451 wherever positive. If 7540 is positive use −Z there. Otherwise use −XₐYᵦ. On a meeting the two orders give the orthogonal outputs proportional to 12+i21 and 21+i12. Each single colour is completely mixed. An unread terminal Z mark at 7448 keeps all sharp positions and turns this order test into a fair guess on meetings, giving total error p/2.
* For the normalized sum or difference of 12 and 21, read the product of both X signs. This works **at every age** because interchanging colours 1 and 2 globally commutes with every visit and every charge and load report. These two preparations require coherent joint control.

## An independent random competitor

Instead let 7451 send one fair bit in 1,2 and 7540 independently supply the equal mixture of 1,2,3. At four writes each terminal word still reports the branch without revealing the bit. Outside the meeting read A. On a meeting an incoming 3 is distinguishable locally and the remaining colour gives the bit. First test membership in the 1,2 plane without copying its internal answer.

Within that plane the two output density matrices differ by Δ = U(Z ⊗ I/2)U†. For any binary effect F implemented on the two colours by local operations with classical communication and no shared entanglement, both effects are sums of positive products. Hence 0 ≤ Fᵀᴮ ≤ I for transpose on B alone. Δᵀᴮ has only two nonzero eigenvalues, ±1/√2. Thus tr(FΔ) ≤ 1/√2. Reading X at A and sending its sign x to B to measure (Z−xY)/√2 attains equality. This requires terminal storage and communication beyond the free clock. With equal priors the error is (1−tr(FΔ))/2 within this case. Including its probability 2p/3 gives

| Terminal instrument after placement | Error over all launches |
|---|---:|
| Both sharp colours, optimal guess | p/6 = .08317438 |
| Best local with classical communication | p(1−1/√2)/3 = .04872242 |
| Coherent joint inverse U† on meetings | 0 |

The last instrument is supplied. Absolute errors below .017 per rate suffice to separate the first two predictions.

## The later obstruction from one receiving home

Return to the fair opposite orders. For each terminal word w, the colour map is aI+b Swap in a fixed receiver order since all histories just permute the two positives. Write n = |a|²+|b|² and c = 2 Re(a b*). The orders have equal probability n and unnormalized overlap c. The best joint binary decision after the sharp report has error Σ(n−√(n²−c²))/2 from the two eigenvalues of the difference on each word. Equal colours give n+c. Thus Σc = 0. If the positive frequency at 7540 changes by δ under equal versus opposite preparation, Σ|c| ≥ 2|δ|. Concavity of √(1−x²) with weights n gives

    order error ≥ (1−√(1−4δ²))/2.

At write 12 the frequencies .65388614 and .71880159 force error above .00423 in both fields. For an absolute uncertainty ε on each frequency use max(0, |δ|−2ε). The full numerical optima are .04494648 and .04428111 respectively. This loss assumes a terminal placement record. Undoing the whole evolution before that record is a different test.

From the repository root the embedded source suffices.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m "$m.matched_pair"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_matched_pair"
~~~
