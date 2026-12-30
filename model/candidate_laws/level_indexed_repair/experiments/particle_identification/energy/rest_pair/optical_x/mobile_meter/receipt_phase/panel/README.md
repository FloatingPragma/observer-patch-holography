# Two receiver clocks predict a signed reading; four recover its composition

**Nineteen admissions at P and the mixture 5T + 7Y + 7N produce identical complete books at O on both mountings. They have different calibrated signed readings, −19 and −16.** A second receiver, J, resolves them on the same five-worker line. Its first clock receipt closes an intake with **one** science payment from T on the first preparation and **two** on the second. Over the calibrated cycle, the readings at O and J suffice to predict the signed reading for any mixture of the four enrolled sources. Adding the readings at N and at O on the six-worker branch recovers all four source counts, even with total funding withheld. [Native records](receipts.json.gz) · [Receipt decoder](read.py) · [Collider replay](replay.json)

### The observable · 2a, 2b

Start every preparation at the eighth paid contact on the original 1940 flight, with the arriving unit at P. Park that surplus. The unknown source mixture is a **separate input on the same arrested opening**. Clear the five enrolled workers; every other receiver stays closed for outgoing science jobs. Close this first intake with a fully funded three-job turn from K and another from Z. Subsequently admit one T per inquiry, allow the same crew to clear and repeat both pilot turns. K dates O’s receipts from R. Z dates J’s receipts from T and N’s from P. The two pilots have no contact into this working line. For the fourth reading activate N as the sixth worker on a matched copy and use K alone. Its earlier [O records](../counts.json.gz) are reused. Periods here count receipts at the named stations.

Each receiver keeps its cumulative count of science payments, including the payments before its first pilot receipt. Subtract the blank’s count at the same closing ordinal. Take the mean of this difference over a complete stable cycle, 144 closings on the line or 368 on the branch. The table gives integers obtained by multiplying these means by the respective period. Every science receipt and pilot tick has a matching issue. The reader checks a second full cycle. [Acquisition](acquire.py) · [Design](PLAN.md)

| Receiver, mount, clock payer | One T | One P | One Y | One N |
| --- | ---: | ---: | ---: | ---: |
| O (32676864), line, K (32676871) | 1 | 8 | 21 | 0 |
| J (33358338), line, Z (33358343) | 55 | 8 | 3 | 0 |
| N (33358336), line, Z | 8 | 64 | 24 | 0 |
| O, branch, K | 3 | 24 | 55 | 8 |

N’s direct admission while its line office is closed increases its own holdings. Its science counter counts only actual payments from P. On the branch its own issues can cause a later science receipt at O.

### A held measurement of the signed response

Separate outlet purchases on the eight-worker signed instrument assigned the source responses **(+1, −1, −3, 0)** in order T, P, Y, N. Let $o,j$ be the integer entries obtained from O and J, the first two lines above. On the four independent admissions their measurements give

$$Q=\frac{j-7o}{48}=3(\text{mean lead at J}-7\,\text{mean lead at O}).$$

Each coefficient can be checked against an individual source before opening the hidden mixtures. This uses just two local receipt books on one mounting. [Independent signed instrument](../../README.md) · [Calibrations and equal-gain control](../../departure_residue/README.md)

| Held preparation | Measured integer readings (O line, J, N, O branch) | Inferred counts (T,P,Y,N) | Predicted signed reading |
| --- | --- | --- | ---: |
| Nineteen P | (152, 152, 1216, 456) | (0,19,0,0) | −19 |
| Mixture | (152, 296, 208, 456) | (5,0,7,7) | −16 |
| One Y replaced by P | (139, 301, 248, 425) | (5,1,6,7) | −14 |
| Eleven admissions, first mixture | (179, 53, 424, 481) | (0,4,7,0) | −25 |
| Eleven admissions, second mixture | (140, 68, 544, 388) | (0,7,4,0) | −19 |

At the first pilot receipt N also distinguished the nineteen-unit preparations, with eight incoming payments from P versus one. The four-row calibration has determinant **497,664**. Inverting it uses only the measured numerators. Comparisons against the funding log took place after this decoding. Opposite optical circulation and collar gave identical readings in these experiments.

**Why the result extends to arbitrary finite mixtures on this menu.** Give one selected collecting receiver weight one and every other collecting exit weight zero. At each worker choose its value equal to the mean of its neighbours’ three values. A payment changes stock and advances its ready door. For the next door from $u$ to $v$, assign the door increment $h(u)-h(v)$; the three increments sum to zero. Thus the cumulative number of collected science receipts equals the harmonic value of admitted working stock plus a difference between initial and final door contributions. Initial and blank doors match. For the actual directed graphs, repeated T admissions reach a single 144- or 368-setting cycle in at most 21 inquiries from any starting doors. During a complete cycle each setting occurs once in both copies. The mean terminal door contribution cancels. The measured gains in the table satisfy this harmonic system exactly, and the reader verifies the finite orbit from every possible opening. Pilots pay only exterior offices and add no working science stock. [Orbit and payment identity](../lift.py) · [Four harmonic checks](read.py)

### The independently positive input the panel misses

Z and T both have calibrated reading +1 on the signed instrument. Place one new unit at Z on the line or on the branch and keep exactly the enrolled clock permissions. Every paid book, including setup and every pilot event, agrees with the blank. The four-record decoder returns zero. T produces (1,55,8,3). At Z on a separate copy, try a fourth job immediately after its three-job commissioning turn. The job to J **costs no fresh grant** after the Z input and **one** after the blank or T input. J recorded the actual fourth payment in all three cases.

The exact readout and additivity are qualified for mixtures of T, P, Y and N on this mounted apparatus. The independent positive control shows why a zero from this panel cannot establish electrical neutrality for an arbitrary isolated product. A calibrated electric coupling and a measurement of confined constituent responses remain open for OW-01 and OW-12. [Paid fourth-job controls](receipts.json.gz)

Run `python3 -IBS read.py` to audit the bilateral payments, all calibrations, the two-cycle forecasts, the held decompositions and the exterior input. Run `python -IB acquire.py` with the candidate’s NumPy environment to reproduce the new native books.
