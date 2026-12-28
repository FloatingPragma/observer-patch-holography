# Can observers weigh a spectral line independently of its frequency?

The three receiving stations already recover [work per incident slot](README.md). To test whether an individual radiation quantum carries energy proportional to its measured frequency, its energy calibration must be independent of the oscillator used to assign that frequency. One possible comparison uses the odds of gaining one excitation at two temperatures and a separately witnessed conversion between three lines. It does not require knowing the chemical potential of the radiation.

**What to record.** At hot and cold equilibrium, compare the same two resolved populations of each line \(i\), with number differing by one and energy gap \(E_i\) independent of the reservoir. Use one separate transition of known work \(W>0\) that preserves the exchanged number. In each case divide the hot upper-to-lower population odds by the cold odds, giving \(K_i\) and \(K_W\). Degeneracies and odds-detection gains must be stable across the two baths. Show that the reference and all three lines equilibrate with the same respective baths, and that the three lines share the same number potential within each bath. A constant branching efficiency can cancel. Background counts, misclassification and extra conserved charges with unequal changes require separate calibration. The equilibrium law gives
\[
 L_i=\log K_i=dE_i+C,\qquad L_W=\log K_W=dW,\qquad
 d=\beta_c-\beta_h>0,\quad C=\beta_h\mu_h-\beta_c\mu_c .
\]
The absolute energy of a line cannot be inferred from these odds alone. Shifting all three gaps and compensating the common offset gives exactly the same observations. [Equilibrium population law](https://www.damtp.cam.ac.uk/user/tong/statphys/statmechhtml/S1.html)

**A measurement that fixes the offset.** In a separate isolated preparation, establish that one quantum from line 1 and one from line 2 can become one from line 3. Identify the same lines at input and output. Account for kinetic energy, recoil of the medium and all other energy exchanges. Let \(w\) be the independently measured net energy contributed by those other accounts to the outgoing line, so \(E_3=E_1+E_2+w\). Subtracting the measured log odds gives
\[
 \frac{E_1}{W}=\frac{L_3-L_2}{L_W}-\frac{w}{W},\qquad
 \frac{E_2}{W}=\frac{L_3-L_1}{L_W}-\frac{w}{W},\qquad
 C=L_1+L_2-L_3+dw .
\]
These are transition energies in work-reference units. The number-controlled equilibrium exposures and the isolated conversion are different preparations. Counting the three products, or assigning a frequency to the receiver that caught them, does not close the energy ledger.

**A held prediction.** At independently measured \(w=0\), if observers measure \(\nu_2/\nu_1=p/q\) on their calibrated clock and \(E_1>0\), the same energy per unit frequency at the two lines is equivalent to
\[
 (K_3/K_1)^q=(K_3/K_2)^p .
\]
For a ratio of two, the example \(K_W=2,\ (K_1,K_2,K_3)=(3/2,3,6)\) gives the two lower gaps \(W,2W\) and a nonzero chemical offset \(\log(3/4)\). The alternative \((3/2,6,12)\) gives \(W,3W\) and obeys the same conversion balance, but the held odds are 8 against 4. A frequency reading on line 3 also tests \(\nu_3=\nu_1+\nu_2\). Finite errors should be propagated jointly through the log odds and \(w\) before comparing ratios. Agreement at two frequencies tests a common slope over those lines.

**What Level 202 currently supplies.** The [ordinary emitter at 1285](../seeded_emission/README.md) paid twice after one seed receipt, once to each output. A separately funded unit already sat at the emitter. Sequential release reproduces the directed counts. This is a positive counting control for the proposed conversion instrument. Its books supply neither equilibrium population odds nor an energy balance for three identified radiation lines. The [measured signed targets](../../joint/charge_resonance/README.md) distinguish two prepared work prices under the same incident train. Those receipts also do not measure equilibrium occupations. The watch on the receiver can stay in local units throughout this comparison.
