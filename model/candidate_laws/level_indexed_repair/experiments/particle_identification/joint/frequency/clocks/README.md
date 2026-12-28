# Which clock measures the flight?

**2a and 2b.** On the same angular emission, reversing only observer 160’s intake priority changes the dial sector it assigns to the signal by **one third of a turn**. The emission, every upstream journal and the task at observer 162 agree. On a separate repeating source, the same five emitted pulses have a fixed three-credit spacing on the emitter’s clock while the last interval shrinks from three independent pilot receipts to one. These two preparations test which physical reading a claimed frequency follows. [Scoring plan](PLAN.md) · [Single-flight books](../../../photon/crossover/books.json.gz) · [Repeating-source books](../books.json.gz)

## A single flight and an order control

Fund the registered optical source 1940 once. Its pulse travels 30 contacts. The last payer, 417, issues to 160 on credit 1. A separately funded pilot travels to 160 through payer 167, which also issues on credit 1. At pilot length 30 the two arrive in one intake. With ascending priority, 160 records pilot then signal. With descending priority it records signal then pilot. The installed increasing three-sector hand therefore dates the science receipt at **sector 2 or sector 1**, with zero winding in both cases. At pilot lengths 28 and 32 both priorities agree on the ordering, and the direction of that ordering reverses across those settings. At 162 the task arrives on credit 1 and its closing witness on credit 2 after either priority. Adding a source mark changes the task’s payload under both priorities.

The reader checks both priorities on the optical flight and four donor flights. On **all ten matched-pilot pairs** (five sources, mark off or on), every recorded word outside 160 is unchanged under the priority switch. At 160 the relevant evidence is the decoded payer order, since reversing the priority changes the meaning of its raw slot numbers. Any *one* priority-independent incident phase used to explain both raw science dates must be at least **1/6 turn** from one of them in circular distance. The midpoint attains the bound. The relative unwrapped signal-minus-pilot stamp changes from +1 to −1 credit. This calibrates an order-dependent error that arises when interpreting an arrival stamp as incident phase. A detector correcting for its own priority can give a common answer; the records here supply no independent value for that incident phase. [Original flight, marker, timing and work controls](../../../photon/crossover/README.md)

## The same pulse tickets on three local clocks

At 2035 (W), match each pulse received from 2044 (S) to its issuing credit, and the most recent pilot received from 2038 (R) to its own issuing credit. The pilot count increases only on R→W. It differs from R’s local clock, which increases when R receives. Three initial door settings at W give this same table on the primary divider.

| S→W pulse number | S credit at issue | Pilot count at W | R credit when issuing that pilot | W credit at science receipt |
|---:|---:|---:|---:|---:|
| 1 | 1 | 2 | 1 | 3 |
| 2 | 4 | 5 | 6 | 8 |
| 3 | 7 | 8 | 12 | 14 |
| 4 | 10 | 11 | 18 | 19 |
| 5 | 13 | 12 | 19 | 21 |

The three intervals between the first four emissions span three S credits each. At W they span 5, 6 and 5 credits. The least possible worst error of a single affine fit of W credit against pulse number on these four shots is **1/4 credit**, even with the origin and rate chosen freely. The second difference of the first three dates is one; an affine approximation with error at most \(e\) permits a second difference at most \(4e\). The dates \(11/4+(11/2)k\) for \(k=0,1,2,3\) attain the bound. In a different funding control two distinct S emissions share the *same full source credit* while W registers them two credits apart. Thus these dates alone cannot assign one completed source-clock cycle per pulse. [Repeated-source and backflow controls](../README.md)

There is an exact frequency test for a proposed *constant-phase emission marker*. For integer dates \(t_j\) on **one** clock, a uniform oscillator with rate \(f\) turns per tick has equal phases on every pulse if and only if \(f d\) is an integer, where \(d=\gcd_j|t_j-t_1|>0\). Necessity follows from Bézout's identity; sufficiency follows since every difference is a multiple of \(d\). For the first four rows the four columns of dates give \(d=3,3,1,1\). Including the fifth gives **3, 1, 1, 1**. A one-third-turn source rate remains compatible with the emitter’s own records. A one-third-turn rate per pilot count fails on the held fifth pulse. Integer turns between samples remain invisible. Source-locked emission at a common phase is a hypothesis; the pulses provide no optical phase sample. A phase-insensitive arrival and work meter gives the same predicted records for any uncoupled carrier frequency, including one that varies between trials.

Run `python3 -I -S -B check.py`. It uses the archived native words and the candidate’s installed modular-dial function. No new flights were acquired. To assign frequency to the excitation, test a phase-sensitive response to a controlled delay on the same emission with the receiving priority and dwell fixed, a separately calibrated phase reference, and a work measurement on identically enrolled flights. [Two-window prediction and losses](../../../photon/gateways/time_bins/README.md)
