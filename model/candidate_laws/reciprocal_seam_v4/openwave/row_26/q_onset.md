# When can the two exterior teams read both trits?

**2a · With three hidden pulses, the two arrays separately identify
the sharp word at visits six and nine at the stated precision. With
four pulses neither array alone suffices through visit eleven.
Together they can do it at visit eight.** The dates count continuing field records after the
[Q closure](q_release.md). Only one visit is used in each test.

[Registered arrays](q_exterior.md) · [Response columns](q_snapshot.py) ·
[Exact checks](test_q_onset.py) · [Two trits](q_joint.md)

Use the DE background and one repeated sharp word, relative to AD.
Stocks stay parked. Allow arbitrary phase differences on nine specified
links before **each** of the first k writes. Use the same pulse history
or the same ensemble for both teams. In electric thirds the vector of
differences from AD at visit n has form

    y = N z + B (u,v)ᵀ,        X = v−u,        Y = 1−u−v.

Here u,v are the indicators for B and C being lower, respectively.
Relative to AD this adds 4u on AB and −4v on CD. N contains the
9k phase responses, B the two electric responses. Early visits include
only the pulses already sent. A fourth pulse on the same links has
shorter reach, so the same chart suffices. The sharp-word decision
allows multiple scores. On mixed means u,v become frequencies. Both
are ½ throughout the balanced family, leaving Pr(X≠0) undetermined.

## Exact readings

Write the two ranks as rank N and the extra rank from adjoining B.

| k | Visit | Array 0 | Array 1 | Both |
|---|---:|---:|---:|---:|
| 3 | 3 | 23,0 | 15,0 | 23,0 |
| 3 | 4 | 27,0 | 24,0 | 27,0 |
| 3 | 5 | 27,2 | 27,1 | 27,2 |
| 3 | 6 | 27,2 | 27,2 | 27,2 |
| 4 | 4 | 32,0 | 24,0 | 32,0 |
| 4 | 5 | 36,0 | 33,0 | 36,0 |
| 4 | 6–11 | 36,0 | 36,0 | 36,2 |

A permanent electric offset drives the same response here as a phase
of 1/54 times that offset on every write. The arrays omit the direct
electric link. CD and BC have identical oriented face incidence.
Neither AB nor CD contributes at lag one, so through visit k+1 all
visible signal terms can be copied by the hidden pulses. On array 1
AB also vanishes at lag two. At k=3, visit five the only surviving
coordinate there is v, giving X−Y = 2v−1. Neither X nor Y alone is
identified. With four pulses, full row rank on one array permits
every reading to be imitated. Pooling works only if the hidden inputs
are common. The checks use rational ranks or maximal minors certified
by reduction modulo 1000003 after clearing denominators.

## First robust visits for sharp words

Allow independent worst-case errors up to 2ε per contrast, ε=10⁻⁵
per signed mean including the reference. For each pair of words take
their difference d in the two indicators and project Bd orthogonally
off the nuisance columns, giving r. The score rᵀy/‖r‖₁ ignores every
pulse and separates this pair by ‖r‖²/‖r‖₁. Above 4ε the midpoint
decision is safe. The true word wins all its comparisons. The test
checks the four possible d up to sign.

| k | Team | First robust visit | Minimum certified gap in ε |
|---|---|---:|---:|
| 3 | 0 | 6 | >4.089 |
| 3 | 1 | 9 | >12.463 |
| 4 | Both | 8 | >4.851 |

For the earlier nonzero ranks, compare AD with BD. With three pulses,
at visit five even the joint residual has maximum magnitude below 2ε.
On array 1 this also holds at six and seven. At eight a different
pulse fit brings every component below 3.367ε, checked by exact
interpolation on 28 rows and substitution on all 36. With four
pulses at visits six and seven even the joint residual is below 2ε.
Each witness leaves overlapping allowed contrast boxes. These lower
bounds permit the nuisance to vary between alternatives. A restricted
alphabet of kicks, known raw background, correlated errors or a second
visit can change the result. No achieved measurement precision, common
proper time or physical area is assumed.
