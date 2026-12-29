# A second release at the same source remembers the first

**Catcher 32670726 received each release on 144 of 320 prepared ring openings. It received both on only 22.** Every second catch within three ticks followed a first miss. Every second catch at five ticks or later followed a first hit. Delaying the second admission by one or two extra ticks preserved the complete second scientific path on every opening. Solo records predicted these results before the continuing exposures. [Forecast](PLAN.md) · [Archive reader](read.py) · [Collider replay](replay.json)

### What the catcher measures (2a, 2b)

Observer 32670721 receives one externally admitted unit on each of two occasions. Allow it to pay its first eligible neighbour. Each working receiver can pay the next worker until the surplus enters one of six passive catchers. Each debit has a matching local receipt. A separate exterior motor, funded before the first admission, pays 32670726 once per complete turn. The laboratory admits the first unit after its first motor mark and admits the second after mark 15, 16 or 17 on matched copies. A complete motor turn precedes each scientific payment. Each catcher retains its deposit while the motor continues, and the science guide clears before the second admission. The two admissions, outlet gates and relative service rates are parts of the apparatus. All times below count 32670726’s own motor receipts since the corresponding admission mark.

The 320 distinct openings were each used once per program. The catcher distinguishes a science receipt from an ordinary motor receipt by its payer. Closing at motor mark 32 gives it a positive end to both windows, including trials with zero science receipts. The other five catchers record where a missed payment went.

| First release at 32670726 | Second catch in 1 or 3 ticks | Second catch in 5, 7, 9, 11 or 13 ticks | Second release missed |
|---|---:|---:|---:|
| Hit | 0 | 22 | 122 |
| Miss | 122 | 0 | 54 |

On a freshly commissioned guide with the first grant omitted, the later release reproduces the original one-grant distribution. The powered blank gives 32 motor marks and zero science issues. Each of the three continuing exposures yields the table above. Two independent draws with replacement from the same initial roster would give a joint catch fraction of $(144/320)^2=81/400$. The measured fraction is $22/320=11/160$. The source and catcher retain the same identities in both pulses. These are exact counts for the chosen openings. [Level 202 books](level202.json.gz) · [Complete Level 1 books](level1.json.gz) · [Native acquisition](acquire.py)

### An independent forecast and its spectral scope

Six separate [single-grant comparisons](../reflection/README.md) give the initial next door at every ring station. Only the first release is needed for the forecast. Advance the local door through its measured cycle once per paid issue, look up that six-door menu in the separate one-grant survey, and take the surveyed path from the original source. It predicts the second full paid path on all 320 continuing openings at each delay and on both levels. Conditioning on receipt of the first grant changes the availability of the second one. A possibly hidden time-dependent phase that leaves those paid paths and catch times unchanged is unconstrained.

The isolated first-grant catches occur at ticks 1, 3, 5, 7, 9, 11 and 13, in counts **88, 34, 13, 5, 2, 1, 1**. These seven populated bins come from different preparations. Each individual pulse pays precisely one outlet. A path from 32670721 to its own catcher makes an even number of ring steps followed by one outward step. With the specified timing this predicts the perfect odd-even contrast. On a previously tested slower motor schedule the same paid paths have an absolute odd-even contrast of **11/36** among deliveries, down from one. [Clock comparison](../README.md)

The first-grant count sequence for this catcher has finite support. Its generating function in the delay variable is a polynomial of degree 13. Thus attributing these counts to an observable persistent pole would require another channel or another measurement mapping. A phase-sensitive detector or a different preparation could detect a bound excitation that these work receipts miss. OW-31 still requires a repeatably prepared bound system and a transition prediction.

### Move the absorbing boundary on a freely released pulse (1, 2a)

Even outside the 320 timed preparations, at most two local jobs per ring worker can avoid its outward door before the next job there must use it. There are six workers. The **thirteenth contact** is therefore the latest possible first exit to a near collector. The source can receive at most two returns before its third departure uses the exterior door. With all six first neighbours able to forward, each can return the pulse inward at most once before its own next issue goes to a vacant exterior worker. Enumerating the 729 internal door settings and the 64 effective combinations of those exterior choices gives an exact maximum of **38 contacts and five source returns**. These are causal contact counts. No far-boundary motor duration was measured.

One ordinary, unrestricted release attains each ceiling. In both, every initial ring job points to the preceding ring station and every first exterior door points back to the ring. Only the six exterior holdings change. The near flight ends at 32670726 after 13 contacts. The far flight ends at 32670723 after 38. Every contact is present at both ends on complete Level 1 and both bounded Level 202 collars. This directly demonstrates how delaying absorption extends a return train from the same source. [Free release books](limits.json) · [Reacquisition](limits.py)

Run `python3 -IBS read.py` for the forecasts, bounds and receipt checks. Run `python3 -IB acquire.py` and `python3 -IB limits.py` with the reference-law dependencies to reproduce the archives.
