# Which contact could first have carried the message?

**The first pass can be silent. Five terminal frequencies distinguish that case from a later start, for every background on this occupied guide.** A second protocol with a fresh receiving colour needs only two frequencies once the first positive excess is located. This is a relative contact index in the receiver's own record.

[Exact checks](test_five_epoch.py) · [Two-way signal and control](five_clock.md) · [Separate source reconstruction](five_signal.md)

## 2a · The two hypotheses

Keep the [Level 2 guide](../row_26/five_chart.md) and fixed exterior, seed 2026120113, release `20261203-electric-seams-v1`, level manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. These are calculated follow-ups. Either 152 or 153 sends a fresh independent ray chosen uniformly from the four complete bases. The receiver independently chooses a uniform basis in the agreed frame and records its letter. Count the joint event of matching basis and matching letter, with every attempt included. Multiplying its frequency by four estimates the matching-ray rate used below. Multiply absolute errors by four too. Use repeated matched trials for the different terminal counts. Keep the same distribution of backgrounds, cut and relative offsets throughout the scan. Do not read the intervening colours.

The receiver numbers its own successive active contacts four continuing records apart, including waits in that count. The scan covers every consecutive receiver contact from an identified earlier blank through at least three contacts after the first detected positive excess. Compare the logs after the experiment. Let y be the mean pass rate less the measured prearrival rate. Allow a common unknown positive gain g and fixed additive offset. In ideal detector units the blank is 1/3. Let k be the first receiver contact with strictly positive y.

Before the first causal opportunity the expected excess is zero. By the [second-opportunity bound](five_clock.md) the second excess is at least 13g/192. Thus the first possible contact is k or k−1. A decision based on k alone fails because the first possible contact can carry no visible contrast.

## 1 · Exact separation with the incoming receiver left alone

Take the scalar product of

    (8, −10, −9, 27, −11)  with  (y[k−1], y[k], y[k+1], y[k+2], y[k+3]).

**Positive means k. Negative means k−1.** For each choice the absolute margin exceeds .117g.

Let Bⱼ be the aligned excess effect on the four other inputs at opportunity j. In the reduced left-going word repeat 3210 j times, with each number the left index of an exchange. Write Cⱼ for the sum over matching endpoint indices of the unnormalized product of I+i Swap. Then

    Bⱼ = (Cⱼ† Cⱼ − 2^(4j) I) / (12 · 2^(4j)).

The [certificate](test_five_epoch.py) checks the following strict matrix inequalities on all 81 inputs, in a common denominator.

    −10 B₁ − 9 B₂ + 27 B₃ − 11 B₄                 > .117 I
      8 B₁ − 10 B₂ − 9 B₃ + 27 B₄ − 11 B₅         < −.117 I

The coefficients were chosen by numerical separation, then verified with integer arithmetic. After shifting and choosing the required sign, all coefficients of det(xI+A) are positive on the real representation. Hermiticity excludes a nonpositive eigenvalue. The test verifies that the entire list shares the **same** sender-free prefix in each physical cut. In the reverse direction commute disjoint contacts to expose a common 323 prefix, repeated 0123 blocks and a 010 suffix. The suffix misses the receiver. The prefix just conjugates every effect by the same background unitary. Reflection then gives the displayed word. Thus both inequalities hold for both senders and all four cuts, even with correlations among the remaining colours.

## 2a · When both ends receive fresh colours

In the [two-end procedure](five_signal.md) use the specified cut after 23. Trace the actual excess effects over the incoming uniform receiver and divide by three. For the resulting three-register effects A₁,A₂,A₃ the exact checks give, separately in both directions,

    .41 A₂ − A₁ > .001 I,     A₂ − .41 A₃ > .001 I.

So y[k] − .41 y[k+1] is negative for k and positive for k−1. This particular two-sample rule assumes the chosen cut and fresh blank. Replacing the receiver changes its correlations.

## 2b · What the agreement buys

For an absolute error ε per raw rate, including the baseline, use the first excess above 3ε. Require 13g/192 > 5ε so only the two stated hypotheses remain. The five-sample decision is safe for 130ε < .117g, the fresh-blank one for 2.82ε < .001g. A single shared baseline improves the two error costs to 70ε and 2ε by summing its signed coefficients before taking the absolute value. An independently justified lower bound on g suffices. These are frequency requirements. The comparison assumes the relative offset repeats on the trials and the window covers the required contacts.

The two ends can now compare the opportunity index assigned to the sender's identified write without treating the first visible pulse as the first opportunity. A shared frame, matching appointments and the service order are supplied. A varying offset within a contact, a change of physical duration per record or a change of distance can all escape the test. It establishes no proper delay, light path or gravitational redshift.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_five_epoch"
~~~
