# Replaying the signed recoil acquisition across NumPy versions

**The author replay reproduces all 755,750 signed bytes on NumPy 2.3.5 and on the repository pin, NumPy 2.5.3.** Both tests used arm64 CPython 3.12.6 and SciPy 1.18.1. Each physical probability and each original random count is regenerated. The portable reader supplies the acquisition's binomial sampling rule to the original experiment. The signed source, data and retrospective clock chart keep their original hashes. [Acquisition](../__main__.py) · [Author replay](replay.py) · [Independent regression tests](test_replay.py)

From the repository root, the first command reconstructs the acquisition, the second evaluates the installed NumPy sampler on the same probabilities, and the third returns every differing scalar with its JSON path and both values. The new tests also exercise the first divergent draw and the cold collector read directly.

```sh
P=model.candidate_laws.mamenas_visser.openwave.row_09.recoil_endpoint
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B -W error -m "$P.portability.replay"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B -W error -m "$P.portability.replay" --native
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B -W error -m "$P.portability.replay" --native --diff
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B -W error -m unittest -q "$P.portability.test_replay" "$P.test_endpoint"
```

## Which draw changed?

A trace of every multinomial call found the following first differences. Call indices start at zero within a full two-lab replay. Each pair of builds reached the listed call with identical trial counts, probability bytes and incoming PCG64 state.

| Lab | Call | Native bank | Sign word | Draw size | Recorded operation |
|---|---:|---|---|---:|---|
| 929503 | 3469 | 8 owners, incoherent | 10011101 | 16,456 | Donor selection by released donor and number of displaced spectators |
| 929521 | 5504 | 5 owners, measured address | 01100 | 4,133 | Joint daughter index, receiver index and receiver clock rung |

For example, the eight-owner donor selection splits into two copies of the eight probabilities \(\binom7j/256\). Its first differing stored admission at sign-word index 157 went from 65 to 67. A regression fixture reconstructs this categorical experiment directly from those binomial coefficients and its recorded incoming PCG64 state. It verifies all 16 original counts and the outgoing state. Across all 10,436 calls the two builds supplied **bit-identical probability vectors**. Their common digest is `24dda84c15e0b525afe5beb2ea5fb1981e25a8e62215f6b68641322b1f4b06d5`. Each vector is serialized as its length in little-endian uint32 followed by little-endian binary64 entries. The native energies, polarization rays, signed transfer ratios and rung effects also matched before JSON rounding.

The NumPy releases implement different acceptance arithmetic in the binomial BTPE sampler and different evaluation of the initial binomial inversion probability. In the corrected BTPE expression the last two Stirling terms have negative signs and the coefficient is 13,860. The former expression added the four terms and used 13,680. To replay the numerical method used at acquisition, the adapter supplies PCG64 to the published `RandomState.binomial` compatibility interface. It assigns successive categories by the conditional probabilities, skips exact zero masses as the original Generator did, and gives the final cell the remaining count. In 974 scalar draws, sequential floating-point subtraction put the last occupied conditional probability above one by at most \(5.91\times10^{-14}\). At that endpoint both implementations consume one uniform and assign the remaining trials. The full input/output digests check that behavior. The adapter calls the installed NumPy implementation under its BSD-3-Clause license. The conditional split is independently written here. [NumPy 2.3.5 distributions](https://github.com/numpy/numpy/blob/v2.3.5/numpy/random/src/distributions/distributions.c) · [NumPy 2.5.3 distributions](https://github.com/numpy/numpy/blob/v2.5.3/numpy/random/src/distributions/distributions.c) · [NumPy 2.5.3 compatibility routines](https://github.com/numpy/numpy/blob/v2.5.3/numpy/random/src/legacy/legacy-distributions.c) · [NumPy license](https://github.com/numpy/numpy/blob/v2.5.3/LICENSE.txt)

| Environment and sampler | Receipt SHA-256 | Changed numeric leaves |
|---|---|---:|
| Native 2.3.5, historical adapter on 2.3.5, historical adapter on 2.5.3 | `5effe9f00e0a906525e61c89048bacca24dadea8b35d8820416561630f91e2d6` | 0 |
| Native 2.5.3 | `0904f4746c46d4cdcd0541a0b6e8530533c522e5b2dbdfc18ddc113543cbe18e` | 5,714 integers and 204 derived floats |

The fresh 2.5.3 output has 755,746 bytes. Its differences affect 14 of 40 source/receiver arms and both labs' emitted-charge sample sizes. The numbers below count changed JSON leaves, including separately published subtotals and intervals derived from the same draws. The `--native --diff` output identifies each individual change.

| Lab and board | Changed arm and number of leaves |
|---|---|
| 929503, 5 | None |
| 929503, 8 | incoherent 306, single address 864, energy pulse 807, ordinary 255, cold 263 |
| 929521, 5 | measured address 91 |
| 929521, 8 | coherent +1 winding 71, coherent −1 winding 58, measured address 207, incoherent 822, single address 845, energy pulse 799, ordinary 256, cold 266 |
| Emitted charge cohort | 4 leaves for each lab |

The historical full draw digest is `925011b5dee790a8bb743eb60b15f9513367c5bfbbacac364896469bd41d8e88`, and the corrected-native digest is `304d1a3ca5c63c072efeed4f656c770da43c29d1a63d3f8ccc0a80beae744e49`. Each call contributes the trial count and vector length (little-endian signed int64 and uint32), the probability vector, then the little-endian int64 output cells. These digests are checked after generating the draws. A reader can verify the integer tape independently of the serialized confidence intervals.

## Physical consequences on both builds

The two unmodified samplers both give 131,000 and 131,674 zero-winding five-owner admissions, and 16,260 and 16,216 on the eight-owner boards. Every one of these products has the correct cyclic recoil sum and the measured first excited rung. Both implementations' detector recounts pass on all 40 arms, including the energy-pulse control and charge standards. The corrected five-owner charge sample size changes, with every emitted hit still at bin zero. Every unit-reference hit remains at its signed bin. [Observer recount](../verify.py)

The terminal donor-only gate also fires when the collector remains in its ground state. The two five-owner cold false-positive counts stay 262,508 and 262,427. On eight owners they change from 32,809 and 32,539 to 33,050 and 32,562 under corrected-native sampling. The independent test explicitly projects the local signed pair outputs on the registered donors and spans the full excited-collector complement. Exact cold false-herald probabilities are 1/16 and 1/128, with zero collector excited population in either case. Both builds have zero cold admissions once the enrolled donor excitation is required.

The signed 99% counting intervals assume ideal independent multinomial sampling. NumPy's historical numerical sampler contained the upstream binomial approximation error. Its recorded simulated draws, and the additional corrected-native draws, both pass the stated interval checks. The native matrix identities and exact vacuum control use no random sampling. The eight-owner zero-winding inputs used for the retrospective scale comparison are identical on both builds, as are its two conditional upper bounds on mass-squared, −8.801149 and −8.778987 in squared source-rung units. The shared cyclic distance, invariant speed and total-energy assumptions fail this test. Intrinsic free mass remains unestablished and OW-09 remains partial. [Retrospective clock comparison](../chart.json) · [Original scientific review](../CROSS_REVIEW.md)

Author replay verified 2026-11-29 UTC.
