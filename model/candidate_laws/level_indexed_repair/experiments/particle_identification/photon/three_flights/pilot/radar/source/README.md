# One receiver reads the return direction and time after a weighed source changes

Observer 160 asked one tagged question on its own local pilot clock. The return door identified which of two directions the answer came from. Its date gave the round-trip duration. Before the question, the laboratory independently priced a holding at 1940 and sent a separate unmarked stimulus there. Changing the earlier holding switched the door at 160. The duration change depended on which guides were available. [Frozen reading and control](PLAN.md)

| Contacts on the science return branch | After a previously vacant 1940 caught the stimulus | After a previously occupied 1940 responded |
|---:|---|---|
| 16 | door from 417, 23 periods | door from 1601, 23 periods |
| 18 | door from 417, 24 periods | door from 1601, 23 periods |
| 22 | door from 417, 26 periods | door from 1601, 23 periods |
| 24 | door from 417, 27 periods | door from 1601, 23 periods |

**What 1940 and 160 record.** A vacant 1940 needs two external grants to issue its next payment. The occupied station needs one. The common stimulus from 1947 is then either caught or answered through 2035. Two further ordinary payments restore 1947’s issuing direction. The laboratory fills remaining vacancies before interrogating. At this point both preparations have the same working holdings and 1940 needs one grant in either case. Its next native door still records whether it issued the earlier response. All optical return directions were installed before the source preparation. No hand is reset at launch. [Acquisition](acquire.py)

On pilot mark 2 or 5, 160 pays its neighbour 167. A local shutter forwards the tagged question onto the outgoing rail. From 1947 it runs through 1940 and returns along a passive guide, with each ordinary signed issue following the preceding receipt. On the formerly occupied arm the next door at 1940 leads through 1943 onto the 16-contact reference guide. On the formerly vacant arm it leads through 2035 onto the science guide. The final payment through 417 or 1601 is the same event that 160 dates on its closing 167 pilot mark. The counting interval begins at the launch pilot mark. Suppressing the question prevents all tagged optical answers, even though the pilot keeps running. Both collar widths and launch dates reproduce each prediction. In the control with no stimulus, directly equalizing the holdings leaves the same science return in both arms.

**A ray that avoids the source.** At 1950 the bypass guides the paid question around 1940 and 1947. Observer 160 hears the answer through 1601 after 23 pilot periods for either prior source holding. Its entire new notebook agrees across holdings on matched controls. The response on the through-going route therefore measures a contact with the prepared station's retained door history. The receiving port is a direction that 160 can distinguish. Calibrating a bending angle, detecting a delay outside the source and tying them to an independent mass or stress remain open for OW-27. [Bypass prediction](BYPASS.md) · [Native bypass exposures](bypass.py)

Run `python3 -IBS read.py` to pair the signed paths, confirm both source assays and recover the 48 through-going and 12 bypass trials. In the model environment run `python -IB acquire.py` and `python -IB bypass.py` to regenerate both archives on both Level 202 collars. [Through-going books](source.json.gz) · [Bypass books](bypass.json.gz)

A [four-way off-path control](retained/README.md) preserves an independently priced source throughout detection and separates its amount from the route taken to form it.
