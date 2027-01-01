# A second reading at W predicts a later payment at Z

**2a and 2b · Two bounded Level 202 runs.** W (32670721) predicted where Z (33358343) would send a later payment in **2,304 of 2,304 comparisons** on each mounting. W used only the clock marks it received from N (33358336) during a fixed inquiry. No donor list, command labels or access to N’s or Z’s book entered its prediction. Z can check the prediction by counting on its own book.

The experiment also resolves the communication ambiguity in the [two consecutive receipts](../BATCH.md) test. When W receives N's clock marks, it detects every change of order. That makes it possible to compare histories that looked identical at W under the earlier registration. The duration of a receipt remains uncalibrated.

**What if nobody has been paid before the choice?** In [the first-receipt test](phase/README.md) W’s first mark distinguishes two preparations with identical counts on another setting. A third setting rules out a single qubit. In [ordinary service](free_release/README.md) W can identify all 81 four-door settings by its tenth receipt. Both tests use fresh sources.

**Do ordinary job bills show the two decays?** [Six buyers](bills/README.md) pay for four jobs from deposits. Which jobs they can finance predicts both correlations. The total stays fixed.

The [repeated drive](periods/README.md) tests a different prediction using those jobs, the spacing between successive payments. [Facing sources](choice/README.md) show when exterior observers can recover only one of two answers.

In a [separate free release](two_returns/README.md) with two repeating branches, local contacts predict the second frequency, the travel of an observer’s mark and the work paid over a matched interval. A single grant changes the phase after both branches have started.

## What travels

The original preparation designated registers 0 and 7. Here we designate N and W before the flight. The [registration](acquire.py) preserves physical addresses, lanes, installed doors, receipt priorities and funding. In [each native receipt](../../../../../../../../../SPEC.md#observer-notebooks-and-agreement), a designated reader records the latest credit it has learned from its peer. In this laboratory all W arrivals after commissioning are from N. Thus W knows how many payments N had received when it paid W. Neither observer needs to know the time of the other's first entry.

On the [original orders](PLAN.md) the registered runs reproduce every operation code. The longer tour delivers 27,948 N marks to W after commissioning. Changing the order of one pair at N changes one delivered mark. On the long tour we tried zero, one, eight odd, eight even and all sixteen eligible changes on each mounting. A fixed window of **24 marks** finds every change at the changed receipt, with no false alarms. For a detected mark m the next four are m, m, m+3 and m+4. The fifth can be m+5 or m+6. Both occur. [How the detector works](DETECTION.md) · [Why sixteen distinctions matter](INTERVALS.md)

## What stays hidden

Each ordinary command costs 14 receipts at N. N's two readings A and B each take three values. W recovers A from marks received early in each command. W can also recover B by [comparing records with P](RESULTS.md), using a single yes/no answer when needed. Reversing these answers preserves A but gives 992 wrong payment predictions at Z. This comparison assumes the two readers can pool those answers.

W alone can miss a difference. Starting with the same commissioned doors, WZ then NP and WP then NZ give identical W door codes and marks when begun at the same credit. Both end at the same setting. Midway the answers are (1,2) and (1,0). At the first, Z is ready to pay buyer 33358340. At the second, Z is ready to pay N.

## Ask the same question after every command

The [new experiment](PROBE_PLAN.md) interleaves a fixed inquiry with the original sequence. Give one grant at a time to P,N,N,W,W,P,N,N,W,P. Clear each before the next. For all nine settings this returns the four workers to their prior holdings and doors. The six buyers keep the deposits. The inquiry adds five N receipts and three W receipts, and both books grow.

W uses the delivered N counts relative to the start of the inquiry, initially N credit 16 and then every 19 N credits. In the example W sees interior marks 1,4 versus 2,3. All nine possibilities are resolved. Even when an answer needs a closing mark, that mark arrives in an actual payment. Changing only the order of the same grants to N,N,N,N,W,W,W,P,P,P leaves **five** distinguishable lists. [Exact lookup, cost and controls](PROBE.md)

W's answers match all 144 short and all **2,305 long** detector reports on each mount. Both second-lag correlations, 49/256 and 1/256, survive. They now span **38** N receipts in place of **28**. The command order, weights and additional inquiry are supplied. Reading a fixed physical energy from a decay per receipt would depend on the measurement procedure.

## What Z can check without a laboratory clock

W names a lifetime receipt number at Z and predicts the recipient of the fifth issue after that receipt. The [scorer](read_probe.py) can check those two numbers on Z’s uninterrupted local book.

* At the decisive W receipt, W has counted i arrivals after commissioning. The inquiry table tells it how many of the three W arrivals remain. Call that number h.
* Since commissioning N issues cyclically to P, Z and W. At the restored end it is ready to pay W exactly when A=2. In that case Z is one arrival ahead of W. Z had one lifetime receipt before the series. Thus the named Z receipt is **1 + i + h + [A=2]**.
* The inquiry gives Z no direct grants. Its last receipt therefore causes its last issue of that inquiry. The fifth subsequent issue repeats the direction of the first issue after clearance, since Z cycles through three doors. It goes to 33358340 for (0,0), (1,2) or (2,0), and to N otherwise.

The first issue after clearance matches in every case, but a signed path from W’s decisive receipt reaches Z before that issue only 1,536 times out of 2,304. In the other cases one or two Z issues can come first. The [plan](PROBE_PLAN.md) allowed taking the same position a turn later. For all **2,304** comparisons, the W receipt precedes a W payment to N, then an N payment to Z, then the scored Z issue. The predicted split is 1,536 to N and 768 to the buyer. The last inquiry has no following command and supplies no scored issue. This establishes precedence of the information. No message containing a bet was transmitted to Z.

For example, W receives N mark 12,142 on its own credit 9,694. It names Z receipt 9,694. Z’s fifth following issue is its lifetime issue 9,911, to the buyer. In the other example W receives mark 15,734 at credit 12,573 and names Z receipt 12,572. Z’s issue 12,951 pays N. These are the two different B answers at A=1. Across the 2,304 comparisons each pair occurs 256 times. Even the best fixed choice of recipient for each A alone gets at most 1,536 right. That bound concerns a decoder given only A.

## What this says about physics

A reader can actively expose a distinction while leaving A fixed. The distinction already has an ordinary explanation in the funding and payment order. N can record B on its own earlier book. This is not evidence of relative quantum phase. The [separate free-release test](../../../../../../../families/chiral_count/flavour/product_command/shutter/second_pass/first_release/README.md) shows why an earlier witness matters. The two decays still admit [classical diffusion](../../MODES.md). No shared proper time, autonomous oscillator, independent energy or particle identification follows.

## Replay

From this directory run the following with Python 3.11 or later.

```sh
python3 -IBS detection.py
python3 -IBS answers.py
python3 -IBS read.py
python3 -IBS probe.py
python3 -IBS read_probe.py
```

The [registered marks](marks.json.gz) contain differences of successive delivered credits on both books. The [inquiry records](probe.json.gz) include all ten operation books from the commissioned cut and both histories of delivered marks. The latter archive stores one copy after confirming equality between mountings. With the reference dependencies and C compiler, run `python3 -IB acquire.py` and `python3 -IB run_probe.py` to regenerate both experiments and check the deposited records.
