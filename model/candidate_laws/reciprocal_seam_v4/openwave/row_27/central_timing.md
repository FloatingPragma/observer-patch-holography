# A tag that was absent until emission

**Observer 480 can time a signal from 288 with no background hits.** Both stationary central preparations give the same emission rate, earliest arrival probability and eventual delivery rate. Their measured arrival distributions differ and cross. The odd source takes .777 counts longer on average with one receiver. Changing the receiver once, after a miss at count seven, makes it .492 counts faster. A single faster or slower clock cannot explain these records.

[Integer results](central_timing.json) · [Calculation](central_timing.py) · [Full colour checks](test_central_timing.py) · [Preparation](../row_26/central_record.md) · [Local clock comparison](echo_depth.md)

## 2a · A send and a timed receipt

Use the same Level 4 guide 288–291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups with the supplied [pooled parity preparations](../row_26/central_record.md), fixed exterior and equal-charge colours in a shared basis. In the one-marker basis with colour 2 among five instances of 1, the preparations are Ω±=(I±J)/6 with J reversing the guide. The measured [scores Q](../row_26/phase_source.md) are 7/3 even and 3 odd. The mean longitudinal pressures agree.

Wait for the first B origin after preparation and align the local records there. At 288 exchange the names 1 and 3 locally, with a real change of the encoded colour. Record whether colour 3 was launched. On failure 288 held colour 2. Include all attempts. The trial requires an addressed sender and tag detector. It does not assume a new repair operation. Count every continuing record including waits. Layer B serves 01,23,45 and A serves 12,34, numbered from zero. Repeat B,A.

At 480 ask after each B whether colour 3 has arrived, stopping at the first yes. A miss preserves coherence between 1 and 2. In a second version after a miss **at count 7 only**, apply phase i to colour 2 at 480 before continuing, for example by three supplied [signed pulses](port_pulse.md). Use a matched identity slot on the plain arm. The extra operation is a receiver control with separate supplied alignment. No tag resides at 480 on that miss. All reported times count the continuing release records. The pulse apparatus has no calibration as an elapsed proper duration.

Colour 3 was absent. No tag can appear without an emission. Blocking the middle exchange gives zero hits. Both launches emit with probability 5/6. On the successful branch one 2 and one 3 persist. Emission can disturb the preparation. The unconditioned change in the initial sum Q due to the local send is identical on the two arms. Every term touched by the sender is supported on the first three holders, on which Ω± have equal reductions. This comparison gives no account of all subsequent detector work.

### What the receiver sees

The first possible hit is at five, by the unique sequence of five adjacent transfers, each with squared weight 1/2. Other simultaneous turns act unitarily on the remaining colours. This gives **5/192 per original trial** on both arms. The following are probabilities of a hit *by* the given count.

| Count | Plain even | Plain odd | Changed receiver even | Changed receiver odd |
|---|---:|---:|---:|---:|
| 5 | .026042 | .026042 | .026042 | .026042 |
| 7 | .174805 | .164388 | .174805 | .164388 |
| 9 | .327606 | .293813 | .327606 | .293813 |
| 11 | .361474 | .322982 | .378297 | .350140 |
| 19 | .473411 | .433111 | .538106 | .515113 |
| 141 | .800490 | .804948 | .808537 | .813072 |
| Eventual | 5/6 | 5/6 | 5/6 | 5/6 |

The count-7 phase leaves the next bin unchanged. At a miss no 3 is present there, and A leaves 480 untouched. On the next B a hit requires a tag on the adjacent holder and occurs with probability 1/2 conditional on it. The earlier phase at 480 commutes with that adjacent test. Later alternatives can interfere. The deadlines 19 and 141 were selected after inspection. Errors of .002 per cumulative probability preserve both orderings on the plain receiver.

### A separate test with no earlier receiver

Measure the hit at seven only, on fresh copies. Write o,m,i for changes from the dephased preparation in the outer, middle and central odd rates of the [six-holder survey](../row_26/six_radii.md). For any one-marker preparation stationary through each layer,

    3072 Pr(first hit at 7) = 441 − 132o − 246m − 96i,
    3072 Pr(hit at 7 with no earlier questions) = 721 − 132o − 246m − 96i.

Their difference is always 35/384. In particular the **odd less even** signal is −1/96 either way. The source dependence survives removing the earlier detector. On mixtures of Ω± the first expression reduces to 569−48⟨Q⟩. This is a conditional readout of the score. Changing to the middle preparation m=1/12 instead of inner i=1/6 gives the same total Q and mean pressure but changes the first-hit probability from 425/3072 to 420.5/3072.

To verify, [layer stationarity](echo_depth.md#why-1-3-and-5-generalize) forces reflection and rotation symmetry on cyclic order 0,1,3,5,4,2. The diagonal is 1/6. The three off-diagonals by cyclic separation are −o,−m,−i. Discard the failed emitter coordinate. On the five remaining launch directions compute the real part of the hit effect at seven. Along those four separations its entries summed in units of 1/4096 are 3528,176,328,128 with earlier questions or 5768,176,328,128 without. The [receipt](central_timing.json) includes both complete real matrices.

### Duration bound without a missed tail

After emission keep all 30 ordered positions of the tag and the old marker. In the unnormalized ensemble the remaining old-marker columns are |5⟩, |1⟩±|4⟩ and |2⟩±|3⟩, each divided by √6. Let M be the operator for B,A followed by a miss. Applying A before asking the question gives the same joint rates since A leaves 480 alone. Each two-count step applies five factors I+iS divided by √32 up to a common phase. Thus the numerators propagate with Gaussian integers. Direct calculation gives

    ‖M¹²⁸‖² ≤ ‖M¹²⁸‖²_F < .083.

This bound applies to **every** surviving column after the extra phase as well. It proves eventual delivery with probability one given emission. Use 1,028 checks, assigning a timeout time 2,057. If q is the probability per original attempt of emission and still missing after a uniformly selected check, the conditional capped mean is 1+2056q/(5/6). This follows by summing survival probabilities. After the fourth check there are eight more blocks of 128. Even using .1 per block, the remaining mean correction is below 256 × 10⁻⁸/.9 counts.

| Mean first detection given emission | Even | Odd | Odd less even |
|---|---:|---:|---:|
| Plain receiver | 34.61163 | 35.38837 | +.77674 |
| Phase on one miss | 29.48532 | 28.99332 | −.49200 |

Allow absolute error .00001 on q and on the emission rate. Substitution in the quotient with q<.014 gives error below .026 counts per mean including the tail and displayed rounding. The predicted signs are resolved. This precision concerns probabilities. No finite sample at this resolution is claimed.

## 2b · Is it a change of speed?

A brightness change alone leaves the conditional arrival distribution fixed. Adding any nonnegative delay to each successful flight, even one correlated with that flight, would put the two cumulative curves in one order at every deadline. A fixed positive change of time scale about emission also orders the curves. Here the order reverses. Both claims fail for the identified tag and matched release counts. A proposal with an unknown start offset, different paths or a changing response of the medium could behave differently.

The unchanged front and the sign reversal on changing the receiver distinguish the detector time from a source-independent optical travel time. This comparison concerns a colour signal passing through the centre. It neither times an exterior light ray nor supplies a clock ratio in seconds. In particular it cannot decide the conditional redshift between 288 and 291 or exclude a much smaller geometric delay.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.central_timing"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_central_timing"
~~~
