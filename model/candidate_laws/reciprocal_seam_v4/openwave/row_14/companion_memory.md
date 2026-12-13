# Can one holder remember the early charge?

**Yes for a specified preparation.** Ask the last holder whether its charge is positive. Answer P₁ on yes and N₁ on no. With the two early labels balanced, this beats chance at **every count from 0 through 86**, including the interval where reading the three triples again favours the opposite label. At 87 the advantage reverses. For an unknown input there is a sharp limit. Even a receiver collecting every subsequent charge history can face identical releases for the two labels.

[Joint frequencies](companion_memory.json) · [Calculation](companion_memory.py) · [Checks](test_companion_memory.py) · [Earlier triple test](charge_anchor.md)

## One electric cut

Repeat the [early charge preparation](charge_anchor.md#record-the-charge-first) on the same twelve holders. The simulated follow-up uses Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep zero exterior, parked faces, all writes and the same four continuing records per sweep.

Start with a uniform mixture of six low A inputs. The first minority position and three even colour comparisons qualify a neutral nine N₁ with upper companion or a positive nine P₁ with lower companion. Both have zero total charge. Keep the companion's two possible addresses coherent. Record the early label, project back into A and require the four passes as before. Balance labels among releases and hide all source records, timing and failures. This preparation is supplied. The projection and filters can change who carries the charge.

At the chosen count, including waits, holder 1557806862 asks whether the cut from 1557806850 reads −1 in thirds of e. With zero exterior this is exactly +e/3 at the endpoint. No terminal selection or second copy is needed. The answer means a positive rank has reached a possible companion seat. Neither kind of companion is itself positive. Only the third visit in each sweep touches that holder, so the stored probabilities at 0, 3, 7, …, 119 cover every count through 120. All other visits commute with this question.

| Count | Yes given N₁ | Yes given P₁ | Balanced accuracy |
|---:|---:|---:|---:|
| 0 | .41234 | .61799 | .60282 |
| 52 | .71954 | .73119 | .50583 |
| 64 | .73741 | .77540 | .51899 |
| 80 | .73193 | .75753 | .51280 |
| 87 | .73181 | .72623 | .49721 |

Accuracy is one half plus half the P₁ minus N₁ difference. It exceeds .5058 for matching ages through 86 or any common classical distribution on them. Even if the two ages vary independently within 55–80, N₁ gives less than .7375 and P₁ more than .7438. Replacing the returned preparation by an independent A mixture gives exactly half accuracy at matching ages. Pooling all three minority positions before release reverses the sign by 80.

## Keep the companion address in the source record

Repeat the early measurement while recording which of the two end seats holds the companion. Occupancy distinguishes an upper from a vacancy. Hide this record from the receiver. With both addresses included, accuracy exceeds .502 at every matched count through 80. Recording an address changes the preparation. At 52 the yes rates conditioned on the inner and outer addresses are .70495 and .76336 on P₁, against .71954 for either address on N₁. The inner address alone reverses the prediction. On the outer address alone accuracy exceeds .5215 through 86. The same rule was then checked through 120 on that selected arm. It still works at 94 and fails at 95.

| Early comparison | N₁ releases | P₁ releases |
|---|---:|---:|
| Coherent addresses | 101.005 | 29.208 |
| Recorded, inner | 25.251 | 12.167 |
| Recorded, outer | 25.251 | 5.699 |

These are per million A attempts. Add the last two rows for the recorded experiment. The address itself would leak information after conditioning on release. The main question and guess never use it. Choices of terminal cut and comparison intervals are exploratory.

For an early projector T write G = A†TA and let Y be the same four-pass map on A. A returned input x contributes the unnormalized release YGx. Thus the uniform prior gives YG²Y†/6. Add G before squaring for coherent alternatives, add the squares for a record. On N₁ the inner and outer G coincide exactly. For each admitted interior, interchanging the upper and vacancy at the end preserves the uniform neutral amplitude and both zero-charge writes. There is no such symmetry for a lower and a vacancy. This explains the factor of two loss in the N₁ release rate on recording the address.

Allow 10⁻¹⁰ absolute error in each joint and release probability including rounding and calibration. For release probability r, division costs at most 2×10⁻¹⁰/(r − 10⁻¹⁰) per conditional probability, below .000036 in every arm and .000007 for coherent addresses. These are required precisions for the simulated predictions.

## Why an arbitrary preparation defeats any later receiver

The [36 early probes](../row_13/escape.md#how-36-binary-frequencies-suffice) certify G > 0 for each label in the coherent, inner and outer experiments. The integer test multiplies each rate by ten before using the usual 10⁻⁶ allowance, equivalent to 10⁻⁷ error per original rate. It proves a smallest eigenvalue above 5×10⁻⁷. Pooling minority positions adds positive operators. The [four-pass map](../row_13/filtered_split.md) has full column rank.

For any one of those settings, solve G_N x = λ G_P x. Positive definiteness gives six independent solutions by diagonalizing G_P⁻¹ᐟ² G_N G_P⁻¹ᐟ². On each such **common** input x both labels can occur and the released vectors are proportional. Every subsequent comparison, even a sequence of invasive charge readings, gives identical probabilities after normalization.

There is also a common mixture when the address is recorded but hidden. Let E denote either neutral G and L,R the two positive G. On density matrices normalize the positive map

    ρ ↦ E⁻¹(LρL + RρR)E⁻¹

by its trace. This is continuous with positive denominator on a compact convex set. Brouwer's fixed point theorem supplies a ρ with LρL + RρR proportional to 2EρE. The two labels therefore yield the same normalized release again. The test constructs a numerical example. The proof does not require the iteration to converge.

These limits assume that only the released guide is available. A retained source reference or a label-dependent success log is another experiment. The [two-minus result](../row_13/double_port.md) still applies throughout the released C space. Its persistence and this early charge memory establish neither a conserved identity for the nine nor an ordering of rest energies.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.companion_memory"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_companion_memory"
~~~
