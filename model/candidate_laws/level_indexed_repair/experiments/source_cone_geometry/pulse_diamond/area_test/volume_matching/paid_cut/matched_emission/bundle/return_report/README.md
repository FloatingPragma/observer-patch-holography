# A “no” that both pulse observers can read

**2a and 2b · Bounded Level 202, opening 1501.** Observer 444 sees the mark from 434 on its chosen receipt in placement 10. On 11 it sees an unmarked receipt. Silence could mean a lost report. Here 444 sends a positive code for **each** answer. Both pulse observers record the answer alongside 434’s independent identification of the source setting.

| Observer | Event | Local journal entry | Receipt count | Placement 10 | Placement 11 |
|---|---|---:|---:|---|---|
| 434 | Send (434,1,689) | 4131 | 2064 | Marked | Marked |
| 434 | Read the next action after a receipt from 381 | 4133 | 2066 on 10, 2065 on 11 | Receive from 371 | Issue to 381 |
| 444 | Receive (381,1,683) | 4098 | 2048 | Yes | No |
| 66 | Issue (66,2,656) | 3933 | 1965 | 11 | 21 |
| 45 | Receive (66,2,656) | 3870 | 1934 | 11 | 21 |
| 45 | Issue pulse 9, (45,0,646) | 3873 | 1935 | 11 | 21 |
| 66 | Receive pulse 9 | 3934 | 1966 | 11 | 21 |

In every control, 45 first hears each enabled answer from 66, then returns the combination on pulse 9. Each observer counts one new receipt between its two entries. [The sixteen direct payments](CLOCKS.md) test how finely those clocks can date the exchange. The shared payment identifies the comparison between 45 and 66. Its word carries the emission bit 1, one of 434’s source codes (8 or 16) and one of 444’s answers (2 or 4). Both pulses carry bit 1. Reading that bit alone at 66 would miss the difference at 444.

| One intervention at a time | Pulse word on 10 | Pulse word on 11 |
|---|---:|---:|
| Both reports enabled | 11 | 21 |
| Exchange the yes and no codes | 13 | 19 |
| Mute 434’s source report | 3 | 5 |
| Mute 444’s detector report | 9 | 17 |
| Remove only the emission mark | 12 | 20 |

Without the emission mark, 444 answers no twice even though 434 still distinguishes the settings. All ten trials preserve every paid operation. The [earlier single launches](../../README.md) and [independent reports](../../../README.md) predict every combined word. This is a delivery test on an emission already identified by the [six-launch survey](../README.md). The coding and enrolment are supplied. Different copying routes already explain these records. Converting them into a measurement of transverse area remains open.

Check the [stored books](books.json.gz) with `python3 -I -S -B report_pair.py`. Repeat the ten native trials with `python3 -I -B report_pair.py --native` in a Python environment with NumPy. [Readings](readings.json) · [Protocol](PLAN.md) · [Reader and experiment](report_pair.py)
