# Can observer 0 tell who influenced its second answer?

**Janus Normals · oriented service · 2a and 2b.** Yes. On 80 homes, observer 0 identifies home 8. The end collectors find sixty directed inputs forming twelve circuits. The questions, independent preparation and matching of author names across openings are supplied. The inputs link responses before sealing. Measuring the travel time remains open. The final law has not been found.

[Plan](EARLY_PLAN.md) · [Reader](early.py) · [Releases](early_trial.py) · [Counts](early.jsonl) · [Timing test](LOOPS.md)

## Two bits per home

Every home has a first signed direction. Call its second **sign** on this first page its tag. The other bit is a flag. Set it if the second signed direction is the exact opposite of the first. Withhold receipt addresses, the prepared contacts, subsequent pages and times. Use only these two bits to identify who can influence the second answer. An active home here means one whose rule permits the early input.

The [oriented service](SECTORS.md) reads the incoming signal midway only when both first tags are positive. Otherwise the second comparison tests the home's own first direction $p$. That comparison cannot give the flag. Even on the opposite question the signed answer then points along $p$.

At an active home the sender's first signed direction $v$ is uniform on the twelve choices and independent of both tags. The reason is that flipping the private pole's orientation flips both signs and preserves their product. Uniform independent opening directions make the product fair at a fixed first question, including ties. The question is itself uniform. These facts concern the preparation with independent draws. A shared hidden input could imitate a signal.

With both tags positive the first turn preserves the projection on $p$. If the second question is along the axis of $p$, the chance of returning $-p$ is $(1-p\cdot v)/2$. It averages to one half. No other question can give that signed direction. The flag probability is therefore $(1/4)(1/6)(1/2)=1/48$ at an active home and zero elsewhere.

Keep only authors other than the receiver whose tag was positive at every flag. For a wrong author these are fresh independent bits. The probability of surviving twenty flags is at most $2^{-20}$. For a true input, the number of flags in 2304 openings has the binomial distribution with probability $1/48$. Summing the wrong-author bound over 6700 ordered pairs and the chance of fewer than twenty flags over at most 100 receivers gives less than 0.00653. Dependence between nearby receivers does not affect that union bound.

## Does the direction transfer?

After identifying the inputs, reserve another 2304 openings per size. Select positive receiver tags. Let $r$ be the receiver's second signed direction. Score $v\cdot r$ separately by sender tag. For a negative tag the response uses only $p$ and the mean score is zero. For a positive tag, write $Fv$ for the turned signal. The twelve questions have second moment $I/3$, so the mean score given the input is $v\cdot Fv/3$. The reference and input are independent. Averaging the squared projection along the reference gives $1/3$. Thus the positive prediction is

$$
 \frac{1+2\cos(\pi/5)}9 \simeq 0.29089 .
$$

A reader that only receives the tag and has no information about the sender's direction predicts zero in both groups. Use the [planned simultaneous intervals](EARLY_PLAN.md) on the reserved openings. For example, on 8 to 0 there are 598 positive observations with score $0.286\pm0.176$ and 576 negative ones with score $-0.028\pm0.179$.

| Homes | First seed | Active | Inactive | Flags per active receiver | Positive lower endpoints above zero |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 51200000 | 11 | 9 | 39 to 58 | 11 |
| 80 | 51300000 | 60 | 20 | 35 to 67 | 60 |

Both collectors read the same pages. All assignments match the prepared contacts and there are no abstentions. All 142 intervals cover their predictions. The smallest positive lower endpoint exceeds 0.069. The two error budgets together give at least 95 percent simultaneous coverage under the stated model. The observed association is consistent with the transmitted page the service actually uses. Identifying a physical pathway would also require excluding common sources and readout leakage.

One recovered circuit on 20 homes runs $0\to1\to3\to4\to2\to0$. On 80 homes the circuit through 0 runs $0\to4\to12\to16\to8\to0$. The arrows start at **first** answers and end at **second** answers. No event depends on itself. The [clock comparison](LOOPS.md) keeps only circuits for which all five early reads were enabled together.

## Replay

All releases here use the [pinned kernel with the declared changes](../RESULTS.md#replay) and the [oriented service](service.py). Two collectors, 0 and the highest address, check all signed pages. The [independent replay](measure.py) compares the full journal digest and pages using ascending, descending or random enabled work by the seed modulo three. Each record lists its two digests, flag counts and survivor names by receiver, then the two score histograms for each identified input in order $-1,-1/\sqrt5,1/\sqrt5,1$.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
python -B -m "$m.early_trial" "$OPH_REPLAY_KERNEL" | diff "$d/early.jsonl" -
python -B -m "$m.early"
~~~
