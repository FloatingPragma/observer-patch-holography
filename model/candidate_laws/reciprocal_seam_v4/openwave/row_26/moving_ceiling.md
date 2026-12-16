# A moving source hides 1.4 bits through two appointments

**2a · The observer comparison.** Repeat the [six-holder sign experiment](shared_source.md) on the same three [registrations](offset_inputs.json) with fresh zero fields. The [check](test_moving_ceiling.py) verifies B = (23,45) followed by A = (12,34,56) against the registered turns. Each holder counts its own writes including waits from release before B. Use separate preparations with no earlier observation at each chosen count. These are simulated follow-ups with supplied preparations and calibrated exchange readers.

At counts 0, 1 and 2 the complete joint exterior 1256 agrees with the uniform three-upper blank. Even the complete six-letter histogram agrees. Yet two crossing odd probabilities at 0 and the probability of positive product of all three A signs at 1 change from (.3,.3,.5) to **(.2,.4,.7)**. Together they determine the full entropy in the family below. The conserved [ordered exchange](../row_23/neutral_balance.md) stays at 4.8.

**1 · Construction.** Let U complement every letter, and write b(w) for the unnormalized sum of word w and its complement. Put

    D(w,v) = b(w)b(v)† + b(v)b(w)†
    D₁ = D(004440,040440)       D₂ = D(044040,044400)
    20ρ = I + t U + a D₁ + b D₂.

Use all real parameters giving a positive table. In each pair of words and their complements, the four central 34 labels are distinct, so every cross term disappears on tracing over 34. The B turns leave each D unchanged since one contact interchanges the two words and the other sees equal letters. A acts separately on 1256 and 34 and preserves the blank. This proves the exterior match through count 2.

Each pair of complementary sums is an orthogonal two-dimensional block of U's positive space. The eigenvalues of 20ρ are 1−t ten times, 1+t six times and 1+t±2a, 1+t±2b. The three sign probabilities are .3−a/10, .3−b/10 and .5+t/5. Indeed the respective crossing swaps pair the two words, while the three simultaneous A swaps connect eight words to their complements and none of the D cross terms. At (1,1,−1) the nonzero probabilities in the spectral basis are two of 1/5 and six of 1/10. The blank minus prepared entropy is **(7/5) ln 2**. Setting a=b=0 and t=1 recovers the steady one-bit example.

If each of the three true probabilities is within .001 of the moving prediction, the spectral total variation from this example is at most .005/2 + (.01+.01)/5 = .0065. Couple the two twenty-letter distributions with mismatch δ at most this value. Reporting the mismatch flag and one of at most 19 alternatives bounds the entropy error by the binary entropy of δ plus δ ln 19, below .06 nats. This assumes the stated family and known uniform blank. The [receipt](moving_ceiling.json) gives predictions, without sampling noise.

**2b · Held failure.** At count 3 the odd probabilities on the exterior links 12 and 56 are .25 and .35 against .30 each. Monitoring the four exterior letters at release instead erases every cross term branch by branch and loses this distinction. The example exceeds one bit when steadiness is dropped. It gives no maximum over moving preparations, equality of unrestricted histories or identification of spectral entropy with area. The sign frequencies determine the spectrum here only with the preparation restriction.

Run from RER with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.moving_ceiling`.
