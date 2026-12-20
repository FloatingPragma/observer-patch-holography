# Is the port 5 discrepancy in the probability rule?

The [first comparison](read.json) has signed mean 0.18125 on
1,280 driven trials against 0.11903 predicted. The work meters
imply 0.09553 at the fitted sample means. At port 5 and positive
drive, $-AB$ averages 0.28125 with standard error 0.05373 against
0.12392 from the opening. Keep these results separate.

## 2a · Two checks before interpreting the discrepancy

1. Run **one** fresh panel on the two full drives at port 5.
   Use the identical [protocol](PLAN.md) with 320 trials per
   sign, indices 321 to 640. Keep all signs, appointments,
   transfers and failures. Report both contrasts and uncertainty.
   Score against the original predictions, without changing the
   coefficient. No additional sample chosen from these results.
2. Locate the three independent detector thresholds for all five
   original settings. Keep the original phase analysers, use
   stream 641, a fixed uniform at 12 and bisect that at 3. Then
   use uniforms 1/4 and 3/4 at 3 to select either sign and
   bisect at 12. Run 16 full L0 settlements per threshold.
   With additive allowance $10^{-9}$ check the conditional tables,
   marginal and joint correlation against the analytic predictions.
   This diagnostic uses the sampler order. The controlled uniforms
   are outside the natural observer records.

At each origin the period is $\pi/(6\ln3)$. A failure of the
thresholds would point to the prediction or the implementation.
A match checks the simulated probabilities and leaves sampling
variation as a possible explanation of a discrepant group.
Neither check changes the law.
