# Growing surveys from Loom's version receipts

**2b · Shared order.** On the six deliveries long enough to compare every pair, each home admits an injective account of the known origins using **one first count and three differences**. Within a chosen panel the change of centre is a translation. A single four-coordinate maximum norm cannot give all observers' counts. A growing set of reports establishes increasing coverage. The tests below leave physical expansion unidentified.

[Deliveries](manifest.json) · [Decoder](inside_out.py) · [Results](inside_out.json) · [Tests](test_inside_out.py) · [Return counts](JOURNAL_RANGE.md)

## Which events are compared?

Home 0 and the last home compare their completed inboxes. We check their receipts against the manifest and independently [repack the active hash chain](journal_range.py). Header \(j\) is version 0 **at \(j\)**. Each active commitment imports the previous own and three neighbour roots. Count \(d(a,j)\) is the first version at \(a\) whose ancestry contains that header. Propagate identity sets through the verified parents until the active stop. Exclude seal and delivery steps. This reconstructs a prefix comparison after settlement. A hash alone does not disclose a distant payload during the run.

Reciprocity, the self-parent and identical imports each write make completed counts symmetric path lengths. For versions \(i,k\) in the active range, ancestry holds from \((j,i)\) to \((a,k)\) exactly when \(k-i\ge d(a,j)\), including equality for the same event. This follows by shifting the same parent recurrence. We use counts of commitments throughout. No light speed or seconds per version enter.

With four named anchors \(B\), the code of origin \(j\) is \(x(j)=(d(b,j))_{b\in B}\). The earliest version containing all four intermediate receipts at observer \(a\) is
\[
  c_a(j)=\max_{b\in B}\{d(a,b)+d(b,j)\}.
\]
Unreceived legs and sums beyond the stop stay censored. For \(n\) homes the common comparison uses \(B=(0,n-1,\lfloor n/3\rfloor,\lfloor 2n/3\rfloor)\). These IDs are a choice. No face coordinates are used.

| L2 local version | 0 headers | 0 via all four | 319 headers | 319 via all four |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 1 | 0 |
| 8 | 97 | 0 | 103 | 0 |
| 16 | 262 | 0 | 277 | 0 |
| 23 | 320 | 3 | 320 | 3 |
| 28 | 320 | 115 | 320 | 176 |
| 32 | 320 | 250 | 320 | 295 |
| 36 | 320 | 313 | 320 | 320 |
| 38 | 320 | 320 | 320 | 320 |

All four L2 settlements reach version 38. L1-6092 and L1-8092 contain all pair counts. L1-8092 stops at 18 with 76 of 80 confirmations at 0. L1-7092 and L1-9092 stop at 6 and 9. Their incomplete comparisons remain in the results. The JSON curves are cumulative and constant from the last listed index through the active stop.

## What the coordinates recover

Apply [the spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex), `thm:inside-out-ball`, and [InsideOut.lean](../../archived_laws/unison/proofs/receivers/InsideOut.lean), especially `recover_read`, `nested`, `translated` and `consistent`. Write \(y=x(j)-x(a)\) and \(v_i=y_i-y_0\) for \(i=1,2,3\). Each anchor has a positive extreme \(t=d(a,j)\) at its own coordinate. Triangle inequalities bound every other coordinate in absolute value by \(t\). We also test every non-anchor for a fixed positive or negative extreme across **all** origins. On the common L2 panel the four anchors pass on the positive side and 208 passes on the negative side.

For \(M,m=\max,\min\{0,v_1,v_2,v_3\}\), the side supplies \(y_0=t-M\) or \(-t-m\). The decoder checks recovery of every code and the nested bound \((M-m)/2\le t\). The admissible ball is a continuous envelope. Its measured samples occupy only finitely many positions. For fixed anchors, changing centre subtracts a constant vector of differences. The common panel separates all 80 and 320 origins by the three differences alone.

For every other centre \(h\) we also searched panels
\[
  (h,h-1+r,h+\lfloor n/3\rfloor+3r,h+\lfloor 2n/3\rfloor+7r)\pmod n.
\]
The first \(r\ge0\) with four distinct IDs and distinct difference triples always exists on these tables. Maximum offsets are 10 and 121. Full confirmation at every centre needs 22 and 46 versions respectively, reached by L1-6092 and the three longer L2 runs. This descriptive search uses the completed tables. Between **different** anchor sets the change is a finite lookup via the same identified origin. These bijections compose by ID. They supply no common translation, metric or smooth change of frame.

## How many coordinates are needed?

Take the star \(B=(O,N_1,N_2,N_3)\) from home 0's own parent order. Its farthest origin \(F\) has a negative extreme for every report. The star codes therefore reproduce all counts to these five observers. They can merge other origins, with just 12 distinct triples on each mesh. The seven-home witness is a search on the delivered comparisons.

| Level | \(O,N_1,N_2,N_3,F,X,Y\) | \(D,A,B',C,G\) |
|---|---|---|
| 1 | 0, 16, 3, 4, 52, 50, 56 | 11, 8, 3, 10, 1 |
| 2 | 0, 64, 3, 16, 208, 200, 224 | 23, 16, 7, 22, 1 |

Here the three neighbours are one from \(O\), two apart and \(D-1\) from \(F\), with \(d(O,F)=D\). To the five observers \(X\) reports \((A,A-1,A+1,A+1,B')\) and \(Y\) reports \((C,C+1,C-1,C-1,G)\). Both satisfy \(2(A-B')>D-C+G\) and \(D+C>G\). Part (d) of the theorem forces **at least four dimensions in any single real normed space reproducing those distances**. The star supplies four. This conclusion concerns exact counts, distinct from embedding the order by light cones.

For the entire table there are 40 and 30 pairs respectively at the global maximum, each endpoint with just one such partner. A coordinate realizing two such pairs in a maximum norm would attain its minimum and maximum at both pairs and force cross pairs at the same diameter. Thus a single exact maximum-norm chart needs at least 40 and 30 coordinates respectively.

## Two withheld checks

* **Later versions.** Freeze once 0 has ancestry through all star rows, at local count 12 or 24. Use the farthest header from 0 as source. Predict its next version's import lag to every other home \(j\) by \(D-d(0,j)\), with censoring at the actual stop. This tests the far-side complement, which already uses only one count row. Flip one bit of that later source root and propagate through the untouched later payloads. The first hash differences match all 1,376 arrivals and 58 censored cases in six eligible deliveries. Reassigning destination labels by half the list gives 1,372 errors. The changed hash is a sensitivity check on real commitments. No signal was injected in the experiment. This retrospective rule uses the observed antipodal structure and repeated fixed wiring.
* **Other receivers.** From the four common anchor rows alone predict the lag of every unordered pair outside the anchors by \(\|x(i)-x(j)\|_\infty\). This is a lower bound. The minimum summed route through an anchor gives an upper bound. Where bounds coincide the prediction is forced. The other pairs test an extrapolation. These are structural comparisons on two meshes, with no independent trial count implied by repeating a mesh.

| Level | Held pairs | Bounds agree | Exact with four | Drop fourth | Reassign IDs by half |
|---|---:|---:|---:|---:|---:|
| 1 | 2,850 | 501 | 1,678 | 1,562 | 537 |
| 2 | 49,770 | 3,442 | 20,920 | 18,609 | 5,852 |

## Static and expanding alternatives on this order

The hypotheses of `prop:shared-patch` for excluding a plane are unmet (\(A-1<2D\)). On the first six homes through \(X\), a **plane actually works**. The decoder certifies integer coordinates divided by 10,000. Every distance for count \(d\) lies strictly between \(d-1+0.0004\) and \(d-0.0004\). Thus unit light speed and equal steps reproduce the entire six-home order. Lift \(X\) alone by 0.0001 into a third direction for a nonplanar alternative. An expanding de Sitter chart at fixed comoving positions also works using conformal times \(R(1-e^{-k/R})\) and metric \((1-T/R)^{-2}(-dT^2+|dx|^2)\), \(R=10^8\). Each interval loses at most \(165^2/(2R)<0.00014\). This is a supplied example of indistinguishability.

**Adding \(Y\) excludes this chart class in any Euclidean dimension.** Assume fixed positions, a common strictly increasing time list for *all versions of all seven homes*, and that Euclidean light cones reproduce exactly their ancestry. Let \(q>0\) be the shortest step and \(m_r\) the shortest interval of \(r\) steps. A pair first related at lag \(r\) has distance at most \(m_r\) and greater than every interval of \(r-1\) steps. Write \(a,b\) for the positions of \(N_1,N_2\). The two-count gaps above give
\[
 |X-b|^2-|X-a|^2+|Y-a|^2-|Y-b|^2
 > 2q(m_{A-1}+m_{C-1}+q)\ \ge\ 4q(m_{B'}+q),
\]
since \(A-1\ge B'\), \(C-1\ge B'+1\). But the left side equals \(2(X-Y)\cdot(a-b)\). The links through \(O\) and \(F\) give \(|a-b|\le2q\), \(|X-Y|\le m_{B'}+q\), a contradiction. This uses the same seven histories throughout, including repeated imports.

This obstruction concerns treating every commitment dependency as a light cone with that common clock and fixed positions. It leaves open moving observers, different local clocks and independently measured signal cones. A physical expansion claim still needs calibrated return times or other independent readings that change for the **same** matched homes.

From the repository root run `.venv/bin/python -m model.candidate_laws.unison_loom.inside_out` and `.venv/bin/python -m pytest -q model/candidate_laws/unison_loom/test_inside_out.py`.
