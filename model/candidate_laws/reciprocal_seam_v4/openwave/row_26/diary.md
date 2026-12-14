# Does a longer observer history have the required stress response?

**Every fixed length of two visits or more fails an equal-stress control.** On this instrument the lost information about one colour can be bounded exactly. The [position-resolved side answers](diary_pairs.md) recover much more about the measured source than the total entropy does.

[Calculation](diary.py) · [Rational bounds](diary.json) · [Native paths](test_diary.py) · [Single visit](contact_clock.md) · [Any detector with a blank](blank_gain.md)

## 2a · A single continuing trial

Use the [Level 4 preparation](contact_words.md) on 291–290–481–483–480, same manifest and fixed exterior. These are simulated follow-ups. Start on A with one supplied copy. Keep one of four common bases throughout and compute entropy conditional on that setting. At each visit 290 and 483 record their initial colours. Each pair then reports whether both, only the partner or only the leader holds that colour. Include the waiting colour. Alternate A and B and retain **all** replies, including failures to change.

Use the correlated reference R of the [one-stop trial](contact_clock.md). Compare two slopes at R, each for a small unreported admixture.

* The blank B has five independently uniform colours.
* For C use the symmetric five-colour sector with probability 4/9. Otherwise choose three of the five positions uniformly and use the totally antisymmetric sector there and on the complementary pair. Use the normalized projector in each selected sector. The preparation does not report its branch.

Both commute with all permutations and common colour rotations. In the second branch of C, four of ten unordered pairs lie within one of the two antisymmetric groups and have odd probability one. The six across groups have product marginals I/9 and odd probability 1/3. This gives (5/9)(4+6/3)/10 = 1/3 on **every** pair. In particular each pair has the same reduction I/9 as in B. All [eight stress readings](contact_tensor.md) agree under any unmarked evolution on the guide. The two complete launch distributions can still differ.

## Why all lengths can be checked

At a fixed basis let X be a possible five-letter launch word in a calculation of the probabilities. A recorded mismatch identifies stay or swap. Equality leaves the displayed word unchanged. Given the diary and the final word, all earlier words can be reconstructed by reversing the indicated swaps. Thus distinct initial words contributing to a fixed record finish orthogonally. Even for coherent preparations the probabilities can be calculated by taking the launch diagonal in that basis and making independent fair choices on unequal contacts. This introduces no launch census into the experiment.

Write Y for the diary and U for the number of unequal contacts. In nats,

    H(Y) = H(X) + E[U] ln 2 − H(X | Y).

An auxiliary fair swap on equal colours leaves every displayed word unchanged. The resulting permutation process is independent of X. Hence the mean of U depends only on the two-position marginals. Its contribution cancels between C and B at **every** visit. The slope difference for H(X) is −Σ (Cₓ−Bₓ) ln(243 Rₓ), where subscripts here denote diagonals. A final complete census would remove the conditional term.

For n ≥ 2 the initial colours at 290, 483 and 480 appear on A. The remaining colour from the outer pair appears either at the new leader or at waiting 291 on B. Only the original colour of 481 can remain ambiguous. If its first comparison is against k, both other colours survive as possibilities only if all of the following occur.

1. The central position faces k each time.
2. It never exchanges before the final visit. After an earlier exchange the next leader would report its colour. Either last decision is allowed.

For a pair of candidate words (a,b,?,k,e) the probability of this ambiguity, conditional on either word, is

    2^(1−n) [(1{a=k}+1{b=k})/2]^floor(n/2)
            [(1+1{e=k})/2]^floor((n−1)/2).

The factors come from staying and drawing k on each preceding outer turn. Each side keeps its original two colours until the ambiguity ends. All histories in that class have the same likelihood for the two candidate words.

Consequently the slope difference for H(X | Y) uses −Σ (Cₓ−Bₓ) ln[Rₓ/(Rₓ+Rₓ′)] for each candidate pair, multiplied by the displayed probability. The sum includes both words. The calculation encloses each logarithm by a rational series with an absolute tail. From visit four onward the ambiguity probabilities decrease, so replacing the coefficients by their absolute values at four bounds every later residual.

| Visits | Slope toward C less slope toward B, nats per admixture |
|---|---:|
| 1 | 0 by uniformity at R |
| 2 | −.000757701 |
| 3 | −.004926675 |
| 4 | −.007892311 |
| Every n ≥ 4 | between −.013682 and −.005720 |
| Any length with final census | −.009700996 |

The native test enumerates the full tree through four visits, including the electric phase. At two visits errors under .00037 nats **per slope** preserve the discrepancy. A fixed, independently selected horizon with its setting retained gives the same sign for any finite mixture assigning positive weight to a length above one.

## 2b · What this rules out

The same calibrated stress on the same region must give the same leading entropy response, up to the stated remainder. At two visits an exact identification fails even with a free common conversion. Taking the asymptotic entropy per visit gives a different failure. The [pair calculation](diary_pairs.md) gives 1 plus the mean odd probability in bits per visit. B and R have identical guide stress, yet B changes this rate by −17/3600 bits per visit. Additional correlations in the history could be valid physical observables in their own right. These results concern this full diary and the specified longitudinal source. They leave a different regional instrument or additional stress open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.diary"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_diary"
~~~
