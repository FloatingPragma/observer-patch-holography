# The same two reports locate the change in exchange

**Two ordinary frequency contrasts recover the whole six-site source profile.** The class entropy alone sees only the total. The exterior letter supplies the missing comparison without receiving the class.

[Exact calculation](bin_profile.py) · [Response table](bin_profile.json) · [Independent forward test](test_bin_profile.py)

## 2a · Scores from the retained trials

Use the [class C and exterior letter E](blind_bins.md) from entry 1235, Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The six holders read 23,45 before B, then 12,34,56 one continuing write later and terminal occupations 1,5,6 before A. These are simulated follow-ups with supplied sharp analysers and preparation. Compare high minus low over all trials,

    S = Δ[Pr(C=1) + 2 Pr(C≥2)],     T = Δ[Pr(E=0) − Pr(E=1)].

T uses the unconditional exterior frequencies. On the [full matched space](crossing_bit.md) of steady differences with unchanged 1256 marginals at both unprobed cuts, let c and b be changes in the unprobed odd rates on 34 and 23. Contracting the effects with an integer basis of all four differences gives exactly

    32 S = 9 ΔQ,    ΔQ = 2c + 4b,    16 T = 161c − 87b.
    (c,b) = (16/3681) (87S + 18T, 161S − 9T).

Thus the [conserved site profile](profile_area.md) changes by (0,b,b+c,b+c,b,0). No independence of C and E is assumed. For errors ≤ ε on each score contrast, c and b each have error ≤ (2720/3681) ε and b+c has error ≤ (4112/3681) ε.

| Direction | S | T | c | b |
|---|---:|---:|---:|---:|
| F | 9/16 | 161/16 | 1 | 0 |
| R | 9/16 | −87/32 | 0 | 1/2 |
| [V₀ or U](regional_null.md) | 0 | 0 | 0 | 0 |

Entries are per unit direction. The replay uses the uniform blank plus and minus each direction divided by 4096, so actual contrasts are the entries divided by 2048.

## Held crossing counts

On separate copies the [earlier simulated counts](crossing_bit.json) resolve 00, 44, symmetric unequal and odd on either crossing at either appointment. The prediction from S and T is (c−b,c−b,b−2c,b). In particular F predicts zero change in odd and R predicts +1/4096. Across all 32 F and R label comparisons the largest absolute discrepancy is below 0.000008, within the simultaneous 99% allowance of 0.00002415. The counts never enter the inversion. This checks two instruments on the same preparation model. Only the crossing comparison uses sampled counts here.

## 2b · Why the entropy comparison remains distinct

At the blank δH(C) = −δH(E | C) = S ln 2 for infinitesimal contrasts. All [10,080 qualifying score assignments](exterior_bins.md) give this same class entropy slope, although the class-0 frequencies distinguish F and R for every one. The four possible differences and multiplicities follow by counting choices of score-zero and score-two words within each equal-response group. The exterior decoder and T identity above apply to the specified grouping.

The marginal entropy H(E) instead gives slopes of −1719/272 and +6339/4352 bits per unit F and R. These opposite signs violate even the common nonnegative weighting test in [the displaced-ball comparison](profile_area.md). It also changes by −105/4 bits per unit V₀ at fixed profile. The recovery of the source leaves the physical weights, matched volumes and independent area response open. Applying a chosen geometric kernel to the recovered profile only calculates the target.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.bin_profile` from RER.
