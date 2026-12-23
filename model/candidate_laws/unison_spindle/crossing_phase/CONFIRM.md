# Check the single-home tail calculation on fresh detector outcomes

**2a · Observer measurements.** The original [one-home detector](SINGLE.md) missed its half-step threshold with the planned bound. A tighter [binomial comparison](TAIL.md) on the same 212 positives came close enough to justify a fixed replication.

Take all 2,048 hand streams 5000 to 7047 on Spindle L2-40234002 with the switched detector, using home 29's sign at write 21 only. Repeat full settlement and independent packet replay. Keep the angles, slope 0.149 and numerical allowance 0.000000234. Never combine with either earlier series for this decision.

Reject a mean low angle after the opening of at least π/12 if the upper binomial tail at probability 0.082954 is below 0.001 and the observed count is greater than its mean by more than two. For a confidence limit use the largest lower probability on a grid of width 0.00001 passing the same two tests. The tests are nested in the trial rate. On the same data check the ordinary opening itself. Use both tails with an error allowance of 0.0005 each, at the conservative rates 0.121959 and 0.121962 respectively. Report every comparison.

**2b · Shared events.** Keep the preparation and report identity fixed across draws, checked against the original delivery to 0 and 319. Reject any unmatched record, altered ordinary setting or missing read. This repeats a preparation on a replica. It leaves independent duration, particle identity and the final law open.

## Result

Every settlement completed and the independent packet replays matched. The ordinary reports agree with the original preparation. Of 2,048 signs, 248 were positive. Pure opening predicts a count near 249.78. At the two conservative opening rates the low and high tail probabilities are 0.469 and 0.558 respectively. This comparison leaves pure opening possible.

The [integer calculation](tails.py) gives an upper bound of $2.25\times10^{-9}$ on the tail at the half-step limit and a lower confidence bound of 0.09983 on the mean plus probability. The [recorded result](confirmation.json) gives an upper bound below 0.14854 radians on the mean angle after the opening. The [original Chernoff calculation](SINGLE.md) also excludes half a step on this fresh panel.

For the half-step test the worst-case mean can be shared unequally among the trials. The [smoothing proof](TAIL.md) only needs the count to exceed that mean by more than two. The two opening tails use the stronger fact that the opening model puts every trial probability inside the same interval. Monotonicity then suffices for both tails, including near the mean. All thresholds concern this one registered setting. Weights, angular branch and independence remain assumptions.
