# Can observer 160 recover the sign at 1940?

**Yes. On its 147th receipt, observer 160 receives a signed report from 1601 equal to $-5/59049$ times the opening value at 1940.** Reversing that value reverses the answer, and a zero author gives zero on the same paid ticket. Replacing the entire incident flight with the one local 417→160 payment gives exactly the same answer. The instrument reads the distant author's opening value when 160 sends an inquiry into the guide. This report does not identify which source paid for the original capture. [Native tickets](books.json.gz) · [Independent decoding and channel prediction](read.py)

**2a · One positive-sense guide with mouth 2.** Both exposures reproduce their entire [archived pre-inquiry books](../../README.md). The first receipt at 160 is the same unmarked payment from 417. Grant 120 units at 160 alone after capture and read through its 250th receipt. The genuine launcher's first issue to 2035 is at its own credit zero. In the local substitute, 1940 stays quiet until the inquiry comes back, then makes its first issue to 2035 on its first credit. All issues and receipts used by the reader match at both ends. Every unpaired outgoing payment hits a physical collector. Two physical collars (89 and 101 contacts) with opposite traversal orders give identical books.

The supplied [three-door signed-return rule](../../../../../../../../../signed_returns/replay.py) assigns each even author its opening value and propagates reports over actual bilateral payments. A relay must first hear from all three doors. With 1940 as the only nonzero author, 160 receives 17 completed reports in each arm through credit 250. Sixteen have value zero. The signed one rides the 49th payment from 1601 to 160, recorded on credit 147 at each end. A nearer +1 author at 320 gives a separate earlier answer of $-1/3$ from 417, on credit 12 after the flight or credit 10 after its substitute. The source sign, arithmetic and reporting rule are supplied. The native words determine which reports can arrive and where they fall on the observers' clocks.

## Why only one incoming stage can carry the remote sign

In the fixed working graph a completed stage $k$ at $u$ depends on opening authors within $k$ contacts. Its three prerequisite branches visit every station within $k$ contacts, so reaching a collector prevents completion. Once a stage fails this geometric prerequisite, every later stage of the same parity also fails. This is a necessary bound on eligible reports, independent of the inquiry schedule. The exact rational score at an eligible stage is fixed by the signed rule; actual bilateral tickets decide whether the report is sent and received.

| Payer to 160 | Shortest working distance to 1940 | Distance to nearest collector | Eligible odd stages | Nonzero coefficient of 1940 |
|---|---:|---:|---|---|
| 417 | 13 | 10 | 1–9 | none |
| 167 | 13 | 12 | 1–11 | none |
| 1601 | 11 | 12 | 1–11 | stage 11, $-5/59049$ |

The recurrence gives the coefficient on the actual 1601→160 door before scoring the tickets. Through credit 51 the [shorter inquiry](../README.md) had no nonzero remote report. The longer inquiry completed the required stage on the genuine flight and its substitute. This comparison is specific to the signed reader, the physical contacts and the prepared opening value. A change to the reporting rule or a signed author introduced later requires a separate calibration.

Run `python3 -IB read.py` with NumPy in the full checkout. Run `python3 -IB acquire.py` to regenerate and compare both native histories with a C compiler available.
