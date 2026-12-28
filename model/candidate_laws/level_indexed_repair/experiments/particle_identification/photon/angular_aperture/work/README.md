# What work can the counted angular signal do?

One captured signal from source 1940 reduces the price of a witnessed task at receiver 160 by **one unit of local funding**. With the aperture blocking the signal, or with the source dark, the task costs two. The same one-unit reduction occurs with a known local deposit in place of the whole flight. The result holds for all six launch sectors and both senses of circulation. A second experiment releases twice from 1940 without resetting a hand. Two different spacings, distinguished by an independent pilot, pay the same task. [Registered test](PLAN.md) · [Scores](readings.json)

## The price of one witnessed task

The selected shutter admits or absorbs the ordinary payment. On a pass it reaches initially empty 160 from 417. Let the bank settle. Only then offer 160 a challenge grant of zero, one or two units. Its fixed first ready side leads to 167. If activated, 167 pays **162**. Another payer, 185, supplies an independent closing credit to 162. The observer who confirms that the task was performed is thus separate from 160, where funding is admitted. On its own clock, 162 receives `03 04` on success and `04` on failure. The final `04` is the receipt from 185. It closes both possibilities with a positive record. Every score matches the issue and receipt at both ends.

| Preparation before the challenge at 160 | Grant 0 | Grant 1 | Grant 2 | Least grant paying the task |
| --- | ---: | ---: | ---: | ---: |
| Source dark, no local deposit | 0 | 0 | 1 | **2** |
| Source dark, one known local deposit | 0 | 1 | 1 | **1** |
| Angular source released, selected entrance blocked | 0 | 0 | 1 | **2** |
| Angular source released, selected entrance open | 0 | 1 | 1 | **1** |

Here 1 is the confirmed 167→162 task. The calibrating deposit enters 160 directly and settles before the challenge. In the optical trials the flight supplies the deposit, with the original paid contacts verified against the [earlier angular-aperture books](../books.json.gz). The first arriving unit fills the vacancy. At rest it issues nothing. Adding one more unit then permits the task. The challenge alone requires two units at an initially empty station. Thus one captured emission substitutes for precisely one grant in the funding cost of this particular load. This measures recoverable funding in units of a calibrated local task. It supplies neither a conversion to joules nor a calorimetric measurement of all work spent by the apparatus. [78 native exposures](books.json.gz) · [Acquisition](acquire.py)

## Two pulses from a continuing source

The first emission follows the earlier sector-2, positive-circulation route. Its sixteen paid contacts end at 417→160. An independent funding signal travels eight or twenty contacts to 1940, arriving from 1947. The next ordinary payout at 1940 takes its next ready side. Its second pulse travels twelve contacts to 1601→160. The first and second corridors share only the emitting and receiving endpoints. An independent pilot travels 26 contacts to 167→160. Its corridor is disjoint from both up to 160. The opening places funding at the three selected source sites in the same service lane. No grants are admitted during the clock measurement. The two pulses use different, fixed source exits and remain identifiable by their final payers at 160.

| Refueling corridor | Actual paying order on 160's receipt clock | Completed tasks with one pulse, pilot absent | Completed tasks with two pulses, pilot absent |
| --- | --- | ---: | ---: |
| 8 contacts | First pulse, second pulse, pilot | 0 | 1 |
| 20 contacts | First pulse, pilot, second pulse | 0 | 1 |

The source itself records **`00 04 01`** in both double releases. The first and last words are payouts on two different sides. The middle word is the refueling receipt. In the full clock comparison 160 records **`04 05 00 03`** in the short setting and **`04 03 00 05`** in the long setting. The `00` is an issue, so the three other words give the payer orders above. First-pulse-only, pilot-only and two-pulse runs without the pilot calibrate their identities. The physical lengths explain the ordering: the two signals require 16 and either 20 or 32 contact services from the common preparation. The pilot requires 26. The measured timing statement is the order of 160's credits.

In the sibling work comparisons, 160 uses the same 167→162 task and closing credit as in the price table. These exposures have no pilot or challenge grant. At either refueling delay two pulses let 162 confirm one task; the first pulse by itself leaves only the closing credit. These unmarked timings and work readings come from independently fixed readout settings. The pilot and its task replacement are never counted as optical energy. [Twelve native exposures](cadence.json.gz) · [Corridors and acquisition](cadence.py)

The clock distinguishes two inter-emission spacings under external refueling. There is no established repeating cycle within an individual pulse or proper-time calibration in seconds. Combining the two measurements therefore gives a work reading and a pulse-spacing comparison on the same source, with the optical carrier frequency and any relation between that frequency and single-quantum energy still open.

## Domain and replay

All 90 exposures match across physical collars of radii 15 and 16 on the prepared Level 202 sphere. Other working sites are parked at one unit. The original signal, delayed funding and pilot propagate on their specified paid paths. The registered sources and later local grants account for all spendable units, including the separate closing credit. No exterior register initiates payments. The full finite prefixes therefore apply to this preparation of the complete sphere.

Run `python3 -B acquire.py` and `python3 -B cadence.py` from this directory to reproduce both native acquisitions. Run `python3 -I -S -B read.py` for independent verification of the bilateral records, funding thresholds, transport corridors and order of the readings. [Scorer](read.py)
