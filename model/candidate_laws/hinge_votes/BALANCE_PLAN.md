# Can the neighbours measure a change of response in two ways?

**Hinge Votes · 1, 2a and 2b · OPH-09, OPH-11 and OPH-12.** The [lag](RELAY.md) depends on the window. Try a local comparison without fitting a pulse shape. Can the three corners reveal how the local square changed even if the absolute gain of the latest comparison is missing? The final law remains open.

## Derive before running

At one home let $X_j$ be the incoming triples on the three sides and $Y_j$ the triples its neighbours receive from it, in the sender's frame. Group numbers refer to the supplied correspondence of complete local groups as in the [contact comparison](CONTACT.md). A response at $j$ arrives at $j+1$. The sum $X_j+Y_{j+1}$ should be three copies of a common column $Z_j$. Read $s_j$ by counting the incoming square less the outgoing square since launch, dividing by the launch square and adding one. Write $A_j$ for the column sum of $X_j$ and $Q_j=(3/2+s_j^2)Z_j$. Use $K$ for the previous corner minus the next one.

Eliminating both retained words should give the following three directions for a prediction.

$$
U=Q_{j-1}+A_{j+1}+A_{j-1}-3Z_{j-1},\quad V=KZ_j,\quad
C=2s_{j-1}Z_{j-1}-(Q_{j-1}-A_{j-1})/s_{j-1}.
$$

Predict $Q_{j+1}=U+s_{j+1}s_j V+(s_{j+1}-s_{j-1})C$ from receipts through group $j+1$. First check every word of the withheld $Y_{j+2}$. Then infer $s_{j+1}-s_{j-1}$ independently of the recent balance increments from the direction alone of $Z_{j+1}$, using a determinant with $U,V,C$. Require the same answer when one recipient is corrupted and a positive gain is hidden on the recovered column. Count cases where even arbitrary real coefficients of $U,V$ cannot replace $C$. Keep every unresolved inverse and apparent zero. The test addresses this particular two-direction explanation. It supplies no direct interpretation of the square as physical energy or of the coefficients as clock rates.

## Fixed comparisons

* Run all homes on Levels 0, 1 and 2 at seeds 14130419 to 14130421 in order, root zero, with the original opening distribution. No quiet disk for these. Use ten groups. Test every $j$ from two through eight.
* On Level 3 prepare the regular disk of radius ten at 63, turn zero and colour one, from pilot seed 14130422. Compare the quiet opening and separate switches at 7 and 72. Score the same seven predictions at 63. Keep the quiet control even if the inverse has no rank.
* Use the full [repair and independent replay](kernel.py), 112 fractional bits for the execution and 48 for the delivered words. Treat first reports as exact integers. Use enclosing intervals. Report a resolved inverse only for absolute error below $10^{-6}$ and require consistency with the flux comparison. Use the same threshold for the sign of a resolved change. Compare all three choices of corrupt recipient on the prepared disk and rotate the bad address elsewhere. Check two false recipients as a failure control. All faults occur in the collected book after delivery.
* Check the field equation independently on unrounded rational deliveries from the smallest sphere. Preserve a singular case separately. Any link to effective geometry or gravity needs another measurement.

## Follow-up · Withdraw the entire balance history

The seven individual inversions worked on every trial with the earlier balance given. Repeat the same records as a stricter test. Give a second observer only the common launch triple $q$, the incoming sums $A_j$ and the three ratios of entries of $Z_j$ to the sum of their absolute values. Withhold all individual incident columns, all subsequent square readings and the outgoing triples. For the first comparison only, also allow the sum of $Z_1$ to calibrate a missing direction. Report how often that calibration is necessary.

Use $B_1=Kq,C_0=2q$. For $n=1$ through $9$ solve the direction of $A_n+s_n B_n$ for $s_n$. Choose the largest absolute two-row determinant with $B_n$ in the denominator by certified lower bound. If unresolved at one, use the allowed sum and the positive root. Compute the next retained sum by $T_n=s_n(A_n+s_nB_n)/(3/2+s_n^2)$, $B_{n+1}=KT_n+C_{n-1}$, $C_n=2T_n-B_n$. At the first unresolved reading (including a half width of $10^{-6}$ or larger), stop that home. No restart from the balance. Report lengths, all terminations and all disagreements. Repeat for the quiet and both disturbed disks. This reuses the data to test how much input was needed. It gives no independent sample.

## Resolution check

At 48 fractional bits only 112 of 420 ordinary homes completed all nine comparisons. Every termination was due to interval width. Keep those results. Run the same preparations at 176 fractional bits in both implementations. Require the same 48-bit records at every home. Repeat the history inversion with 96 fractional bits on these same releases, retaining the same angular procedure, first exception, stop rule and one faulty recipient. This measures the cost of the detector and interval procedure. It sets no lower bound for other readers. In both comparisons suppress the angular information on purpose by reporting the same direction as $B$ in a separate rank test.

## Can the 99 extra calibrations be removed?

At both resolutions 99 of the 420 homes used the first sum of the response. The launch alphabet and two shared corners per side suggest a way to dispense with it. Withhold this sum completely. At corner $i$ two incoming words have magnitude $q_i$. Write $a$ for the sum of incoming signs. Then $|A_{1,i}-a q_i|$ is zero or one and detects a different third magnitude. Recover $a$ from the unique odd multiple within one. This fixes the sum of the nine incoming squares without the individual reports. Add the square of the six retained launch words to compute $s_1$. This uses the launch norm identity once. The later inverse should still use only directions and sums.

Test all choices of three corner values, three opposite values and three signs. Repeat the 96-bit history reader on all six releases with this initial value and no response scale. Keep the original runs. Reject an inconsistent first sum. Count stops, failed comparisons and completed histories.

## When the directions really are insufficient

The successful history tests cannot establish sufficiency on all allowed preparations. Erase every opening failure so every launch is $(2,2,2)$. At home zero on Level 0 reserve a test of all nine incident and next incident signs. Recover settled signs from a pilot at seed 14130423. Use them as the new opening, then switch any subset of the three neighbours and six distinct second neighbours. Each setting must go through actual settlement and three deliveries. Check all 512 patterns, the independent rounded implementation at 112 fractional bits and the exact implementation. Score the reading at group two.

For three positive arrivals on the first group, compare second incoming rows $(6,6,6)/5$ and $(-2,14,6)/5$. Expect identical launch, both sums and both response directions but local ratios $149/125$ and $181/125$. Check whether one extra bit, the parity of the number of negative entries of the second incoming row, always fixes the ratio given the two sums. Verify the readings at 48 fractional bits. The question concerns only the uniform launch and this group. No other input or change of law.
