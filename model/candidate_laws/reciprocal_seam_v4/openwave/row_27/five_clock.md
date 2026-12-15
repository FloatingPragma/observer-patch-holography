# A two-way timing signal independent of the occupied background

**By the second possible arrival, either end can distinguish a fresh choice at the other.** On the aligned test the mean chance of passing a matching filter is at least 77/192, against 1/3 without transmission. This bound is sharp for every starting visit. At the first opportunity a valid preparation erases the whole one-way message. The second opportunity gives a clock comparison even with no common basis.

[Exact checks](test_five_clock.py) · [Chart](../row_26/five_chart.md) · [First arrivals on selected preparations](../row_26/five_arrival.md) · [Variant with receiver reset](five_signal.py)

## 2a · Local experiments

Use the Level 2 occupied guide 152–288–291–290–153, indexed 0…4. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. Keep the fixed exterior and count each holder's continuing records including waits. These are calculated follow-ups. Supply matched appointments, local preparations, filters and equivalent trials.

First leave the receiver intact. The sender chooses one of the [twelve rays in four bases](../row_26/five_ends.md) uniformly and replaces its own colour by that ray. Any correlations among the other four colours and spectators are allowed. No intermediate observation occurs. At the terminal count the receiver independently chooses a uniform basis and records one letter. Compare logs later.

| Next visit | First possible 153 → 152 | First possible 152 → 153 |
|---|---:|---:|
| 12 | 6 | 11 |
| 01 | 5 | 10 |
| 34 | 4 | 13 |
| 23 | 7 | 12 |

The second opportunity adds four to each entry. Earlier than the first, no terminal outcome depends on the private choice. Pulling back any receiver effect through each visit adds at most the active partner to its support. The [test](test_five_clock.py) checks each cut. This concerns complete, unconditioned records with no other message channel.

With corresponding bases let M be the average pass probability if the terminal filter is the very ray sent. The recorded bit for **both** a matching basis and a matching letter has unconditional probability M/4. Failure to match bases contributes zero. With no transmission it reads 1/12 for every receiver background.

## 1 · Sharp bound with all four remaining registers live

Write U for propagation and W for the sum over i of the block of U with sender input i and receiver output i in the same colour frame. Each block is 81 by 81. Averaging the matching test gives the operator on the four remaining inputs

    M = I/4 + W†W/12.

Indeed the mean of the twelve double ray projectors is (I+Swap)/12. The contractions give 3I by unitarity and W†W. The numerical check applies the twelve filters independently of this identity.

Write each visit as the lower site index. Prefixes before the first sender contact act on the other four inputs, preserving the spectrum of M. Suffixes missing the receiver have no effect. With 153 sending, the remaining word through the first or second opportunity is 3210 once or twice. In reverse, after the prefix, the words are

    0321032103      = 323 (0123)     010,
    03210321032103  = 323 (01230123) 010.

Only disjoint contacts have been commuted. Removing the outside factors and reflecting the path therefore gives the same spectra. This reduction is for terminal measurements only.

For n=4,8 in the reduced word, multiply W by (1+i)ⁿ to obtain a Gaussian-integer matrix C. The [certificate](test_five_clock.py) verifies that det(xI+C†C−mI) has nonnegative coefficients and vanishes at zero, using the real representation with doubled multiplicities. No positive root is possible. Hence the minimum of C†C is exactly m.

| Opportunity | n | m | Minimum M |
|---|---:|---:|---:|
| First | 4 | 4 | 13/48 |
| Second | 8 | 464 | 77/192 |

Four identical computational letters attain both minima. At n=4 the eigenvalue 16 also has multiplicity 15. Take the uniform mixture on this eigenspace. Common colour rotations commute with every exchange and with this preparation, so the one-colour channel commutes with every such rotation. On traceless matrices it is a scalar by irreducibility under conjugation. Its mean pass of 1/3 forces that scalar to vanish. Thus every tag gives I/3. The test checks all nine channel inputs. Undo the sender-free prefix on the background for the same failure in any cut. This delay limit concerns a fresh replacement and a single terminal read with the receiver otherwise untouched.

## 2a · Two appointments, with small disturbances

Starting after 23, each end numbers its own contacts from zero. Observer 152 has contacts at counts 2,6,10,… and 153 at 3,7,11,15,… . At contact zero, just before the turn, each independently chooses a tag. Replace with probability r and discard the write flag. At its contact 2 for 152 or 3 for 153, just after the turn, each reads the incoming letter. For a basis projector P use the effect (1−h)I/3+hP. These three positive effects sum to I for 0≤h≤1.

* Both first writes can be moved back to the preparation cut on the colour registers. Neither end has yet been served, and the two writes commute. With either ordering, when the sender writes, the other write just supplies another allowed background independent of that sender's fresh tag.
* The read at 152 after count 10 cannot affect 153 by 15. The next 01 is at 14 and the next 12 after that is at 17. Pool the earlier outcomes. Conditioning on that read could change the later comparison.
* The aligned joint bit therefore exceeds 1/12 by at least **13rh/768** in both directions. Disabling writes or setting h=0 gives exactly 1/12. Error below 13rh/1536 per probability resolves the contrast against this control. The choices and settings must be private until the logs are joined.

No aligned bases are necessary. Keep stable local frames and compare the conditional receiver frequencies for each sent label to their average at the same detector setting. Let Dₗ be the receiver's three-colour output for label l minus its label average before the terminal read. The hypothetical aligned bound implies tr(Pₗ Dₗ) ≥ 13r/192 for some l. Here Pₗ denotes the sent ray expressed in the transported frame, which the receiver need never estimate. Its traceless part has squared norm 2/3. For the receiver's own complete four bases,

    Σ_bj tr(P_bj Dₗ)² = tr(Dₗ²) ≥ (3/2)(13r/192)².

Each triple of deviations sums to zero, so its squared sum is at most twice its largest absolute entry squared. Some measured difference is therefore at least (√3/4)·13rh/192 in magnitude. Absolute error ε on each conditional frequency costs at most 2ε on a difference. This test needs independent setting choices and enough copies to resolve the table. Randomizing the relative frame between trials could erase it.

Repeat after K≥4 local contact periods with fresh choices. The same bound holds given any completed earlier appointment. The intervening unobserved histories need no reset. In trace distance each unflagged write changes its input by at most r. For a square-root read, after removing the uniform amplitude the Kraus eigenvalues are between 1−h and 1+h. Acting on a purification and normalizing changes its vector by at most 2h on each possible outcome. The two writes and two reads therefore cost at most 2r+4h per appointment on the colours. The proof assumes a fixed service sequence and clock windows unaffected by these choices. Small colour disturbance alone cannot certify clock stability.

## 2b · Testing a static clock assignment

The observers identify the two pairs of appointments and count their own intervening contacts. No common time origin or common elapsed duration is used. Consider an effective description assigning static contact periods u at 152 and v at 153 in **one proposed causal time coordinate**. Let the corresponding window starts be a+ju and b+jv with arbitrary offsets. Let d₀≤u and d₄≤v bound the widths from the possible write to the possible read within one contact. The model must place a detectable influence after its private choice. For the two appointments j=0,K this gives

    −3v−d₄ ≤ (b−a)+j(v−u) ≤ 2u+d₀,
    |K(v−u)| ≤ 2u+3v+d₀+d₄ ≤ 3u+4v.

For example, a write at 153 in window j reaches 152 by its window j+2. The reverse reaches window j+3. Unknown window offsets cancel on subtraction. If each assigned start has additional uncertainty at most e₀ or e₄, add 2(e₀+e₄) to the difference bound. With equally spaced ticks and one tick per contact window, d₀=u/4 and d₄=v/4 suffice. A fixed pair of rates valid over arbitrarily separated appointments with uniformly bounded uncertainty must have u=v.

This tests the relative coordinate rates of these **service records**. It assumes identified appointments, fixed repeated windows, private choices and causal propagation in that description. The local period counts four continuing records. The comparison supplies neither a proper second nor a common conversion from those records to proper time. A delay within the allowed windows, a nonstatic assignment or compensating local clock calibration remains possible.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_27/test_five_clock.py
~~~
