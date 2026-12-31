# Can a later signal tell where a payment went?

On a prepared Level 202 sphere under [level-indexed repair v0.1](../../SPEC.md), observer 115318 receives one report from 115315. Its first report in each of two releases suffices to count earlier passages through four selected stations and locate preset doors. This requires repeating the same preparation and changing the reader as specified below. The answer can leave six different locations of the passages tied. One misplaced unit can imitate four passages.

The readings detect a memory left in the apparatus. The experiment establishes neither the presence of the original units at measurement nor a mass, a change of proper time or gravitational focusing. The final law remains open.

[Native experiment](passages.py) · [Readings and fingerprints](passages.json.gz) · [Address list](paths.json) · [Tests](../../test_interval_balance.py)

## 1 · Keep the supply and outlet fixed

Start from the [two signals](README.md) sent by 114405. Keep the 80 stations. Each selected station has a register \(u\) on the route and two neighbours \(x,y\) arranged in a chain. Ordinarily the pulse would take the excursion \(u\to x\to y\to x\to u\) before continuing. Install a separate pair \(q,p\) beside each such chain. Add one unit per selected station, for six spare units in all. Each of the four choices is independent.

| Preparation | Where its extra unit goes | What the later pulse does | First payer and first payee at \(x\) |
| --- | --- | --- | --- |
| Control | \(q\to p\to q\), then to the drain | full excursion | \(u,y\) |
| Passage | \(y\to x\to y\), then to the same drain | returns from \(x\) | \(y,y\) |
| Preset | as in the control, with the first door at \(x\) aimed at \(u\) | returns from \(x\) | \(u,u\) |

A passage turns the hand at \(x\) so its next payment goes to \(u\). The preset gives it that same door from the start. In both cases the later pulse saves one return. The loading payments have already gone to collectors when the pulse reaches their respective stations. The first selected station is seven contacts down the test route with three preceding returns, and its loading route takes eight contacts. All others lie at least 41 contacts down the route and need at most 22 for loading. Each loading path starts on the same lane as its control. Beyond the loading pairs all paths to drains are disjoint from the other stations and both signal paths.

## 2a · What the outside reader can count

Use either list of station indices below, numbered from zero. The second list moves one station beyond the last adjustable straight station. In each list the four places in order have bit values 1, 2, 4 and 8.

| Index | Station \(u\) | Witness \(x\) | Side register \(y\) |
| ---: | ---: | ---: | ---: |
| 3 | 113334 | 113331 | 113340 |
| 20 | 126010 | 126015 | 126008 |
| 40 | 125948 | 125951 | 125946 |
| 55 | 121846 | 121843 | 121852 |
| 72 | 121340 | 121343 | 121338 |

Let \(k\) count passages and presets together. Set \(a\) other stations to send straight on, using the first \(a\) entries of (10, 30, 50). All remaining stations use one short return. The test branch now takes \(4-a-k\) more returns than the reference. At the join, 115315, this predicts which branch pays first, including receipt of both before the next issue. In an ordinary release put label 1 on the test branch and 2 on the reference. The first payment to 115318 carries 1 for test first, 2 for reference first and 3 for both. Varying \(a\) alone can only identify \(k\).

In the marked release use \(a=3\). Place four labels at the selected \(y\) registers and the fifth on the reference, with value 16. In a control the pulse visits \(y\). After a passage, \(x\) has already learned the label of \(y\) when the pulse reaches it. Only a preset omits that label. If \(M\) is the sum of the bits at preset places, the test pulse therefore carries \(15-M\). The marked report includes the reference bit precisely when the reference arrives first or both arrive together.

| \(k\) | Ordinary at \(a=1\) | Marked at \(a=3\) | Predict ordinary at \(a=2\) | Predict ordinary at \(a=3\) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 2 | 16 | 2 | 2 |
| 1 | 2 | \(31-M\) | 2 | 3 |
| 2 | 2 | \(15-M\) | 3 | 1 |
| 3 | 3 | \(15-M\) | 1 | 1 |
| 4 | 1 | \(15-M\) | 1 | 1 |

The first two reports select a unique row and \(M\). Subtract the number of set bits of \(M\) from \(k\) to count passages. For four presets the marked payment has zero labels. The reader still receives it. Only the two values on the incoming payments enter this inference. Repeating the unknown preparation across releases is an experimental input. The reader cannot establish that repetition by inspecting either payment.

### Why some locations stay tied

Fix the two paths and compare first outward **masks** only. Allow any fixed placement of the five source labels on eligible working registers, with no change to the contacts, collectors, priorities or routing programs other than the stated \(a\) settings. For each nonpreset place the test pulse carries the union from \(u,x,y\) in both cases. In a passage the label from \(y\) joins earlier. Neither multiplicity nor order survives a union. At a preset only \(u,x\) contribute. No payment from the separate control pair or its drain reaches the pulse. All other contributions are fixed by the apparatus. The choice of which branch contributes to the first payment depends only on \(k\) for each setting.

Consequently any two patterns with the same \(k,M\) agree under every such reading. With \(p\) presets there are \(5-p\) possible passage counts for a given preset set. Thus the two releases recover all \(\sum_{p=0}^4 {4\choose p}(5-p)=48\) distinguishable classes of the 81 patterns. For example, with two passages and no presets all six choices of stations agree. One release cannot recover even the passage count throughout the family. Without presets, both branch masks are fixed and a single report has at most three possible values for five counts. More local journals or a different apparatus can distinguish more.

## 2b · Compare against local witnesses and challenge the preparation

Test (3, 20, 40, 55) and (20, 40, 55, 72). At each \(x\), identify the first payer and payee independently of the outside reading. The 81 preparations in each list gave five ordinary response patterns and 48 classes with the marked release. Every inferred count and preset set agreed with the four local witnesses. Both extra columns of the table agreed in every case. The records at the join preserve the contact order under relabelling. The same predictions survived reversed receiver priorities and work order. These comparisons exhaust a finite family. They give no error estimate for uncontrolled openings.

**Misplacement control.** Start with four controls. Move just the spare at station 20 from \(q\) to \(x\) instead of \(y\). In both lists 115318 now receives the four values \(1,15,1,1\) in table order, exactly the answers for four passages. At station 3 a single such change gives \(3,15,1,1\), the answers for three. In these controls \(x\) issues before it receives anything. In every admitted preparation it receives first. Checking that local entry rejects all eight single misplacements tested in the two lists. The count is specific to the three permitted preparations at each site.

Run `python -IB passages.py` here with NumPy and a C11 compiler. The native replay settles 1,296 openings for the comparison and 64 for misplaced units. The archive lists the ordinary settings in order 1, 3, 2 followed by the marked setting. The separate fault check prints the same order. Both [certified interiors](README.md#domain-and-replay) have maximum issuing distance 129 throughout, inside radii 144 and 150. The inactive exterior argument applies unchanged. The uncompressed comparison archive has SHA-256 `2eab6982c5541c27f7308f7c32ffd0fdbefcdf92373ff735c3082cb17fd94d1a`.
