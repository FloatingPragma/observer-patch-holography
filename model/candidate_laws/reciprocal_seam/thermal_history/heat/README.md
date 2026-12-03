# What ends when the Level 13 observer seals?

Observer 0 received 1,338,637,098 distinct preparation readings, including its own. Its busiest comparison delivered 42,911 new origins at version 17,732. The final productive comparison delivered one at version 49,151. At version 49,152 the observer certified that every origin reachable through reciprocal enrollment had already arrived. The measured traffic counts certify a finite history and exhaustion of fresh origins. A duration in seconds requires clock readings paired to the successive versions. [Published journal](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level13/level13-observer0-journal.npz) · [Receipt and clock coverage](../../runs/level13-observer0.json)

## Do the incoming measurements change?

Each received origin carries a sharp preparation load $q=0,1,2$. Each origin enters once, on its first arrival. Equal intervals in the named observer's journal yield the following census. [Measured cohorts, ingress controls and 96-bin series](history.json)

| Productive journal versions, including preparation at zero | Newly recorded origins | Vacant or double | Shannon bits per sharp reading |
| --- | ---: | ---: | ---: |
| 0–12,287 | 183,618,697 | 28.56749% | 1.14874 |
| 12,288–24,575 | 484,488,119 | 28.57350% | 1.14888 |
| 24,576–36,863 | 482,255,104 | 28.57303% | 1.14887 |
| 36,864–49,151 | 188,275,178 | 28.56574% | 1.14870 |

The endpoints differ by −0.00175 percentage points. This falls 0.38 standard deviations from the expected difference under uniform permutation of the load labels **within each incoming slot**, holding the native arrival counts and slot marginals fixed. In a sensitivity control, swapping 918,093 early single readings with late vacant readings from the same slot gave −0.9894 percentage points. This permutation comparison describes a single fixed journal. A cosmological temperature or thermodynamic entropy would need a calibration relating the measured labels to energies, accessible occupations or an equivalent thermometer. The Level 202 central prefix through version 3,000 also retained a similar composition across its four windows. [Journal reconstruction](readout.py) · [Level 202 receipt](../../runs/level202-r3000/level202-central.json)

## Which local gradients survive?

At an enrolled contact, a vacant and a double endpoint both record a single. Every other pair keeps its sharp loads. Define the dimensionless recorded imbalance as the sum of $(q-1)^2$ at the endpoints. Each strict contact conserves their total load and reduces the imbalance by exactly two. Once an endpoint records a single, every later primary comparison retains it. Thus a final opposite-extreme pair across an enrolled seam would have had these same extreme values when that seam was served, forcing a strict contact. This contradicts the proposed final readings. This proves local arrest for the registered primary comparison on every finite complete Book. [Recorded operation](../../coupled/coupled_run.cpp) · [Archive census and endpoint copies](contacts.json)

On the whole Level 13 sphere, 57,481,380 strict contacts reduced the number of nonunit readings from 383,479,781 to 268,517,021, or from 28.57147% to 20.00608% of all observers. The terminal count is the native no-single-stock booking count. Its input digest appears in the central journal receipt. Even within observer 0's own component, at least 267,504,790 nonunit readings survived, by subtracting twice the **whole sphere's** strict count from the extreme preparations that actually reached observer 0. [Whole-sphere reconciliation](contacts.json) · [Exhaustive v3 material identity](../../../reciprocal_seam_history/coupled_v2/level13-material-identity.json)

| Recorded contacts within geometric radius 64 | Level 13, observer 0 | Level 202, safe-zone center |
| --- | ---: | ---: |
| Observers | 5,249 | 6,241 |
| Enrolled seams with opposite terminal extremes | 0 | 0 |
| Declined seams with opposite terminal extremes | 18 | 33 |
| Single-load observers that recorded both extremes at two enrolled neighbours | 208 | 246 |
| Distinct two-contact paths joining those extreme neighbours | 237 | 277 |

For example, Level 13 observer 10 read a zero from observer 13 and a double from observer 57, through its own enrolled contacts. Opposite endpoints at 73 and 268435590 recorded a decline on their direct seam. The contact audit replays each owner's sharp records in local order, verifies agreement at both ends and checks the final sharp reading against its booking. The Level 13 center lies near a fivefold junction, which changes the size of its disk. These counts concern native local histories around each named receiver. The central tagged journal forwards preparation values. [Verified contacts, witnesses and source digests](contacts.json) · [Contact audit](contacts.py)

These records establish local irreversible equalization, exhaustion of directly enrolled extreme pairs, persistence of measured differences nearby, and eventual closure of the tagged history. Thermodynamic heat death additionally requires an operational sense in which no useful work is available to the observers across their admissible processes. The measured imbalance has no work calibration. Distinct endpoint loads separated by a decline or by two hops could test an extended coupling, if observers were given that operation.

## Reproduce

Run with the published complete Level 13 NPZ, its authenticated archive manifest/sibling summary and native material shards, and the radius-3,000 Level 202 material inputs. The Level 202 central journal and the input receipts are in the candidate's [runs directory](../../runs/).

```sh
python3 -B readout.py /path/to/level13-observer0-journal.npz --verify
python3 -B contacts.py --level13-shards /path/to/shards --level13-manifest /path/to/level13/manifest.json --level202-material /path/to/l202 --verify
```
