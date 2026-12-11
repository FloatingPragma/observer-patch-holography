"""Read the deposited strict birth, six flight addresses and both control peers."""
import argparse
import hashlib
import json
import time
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import urlopen


HERE = Path(__file__).resolve().parent
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r7904"
MANIFEST_SHA = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
RECEIPTS_SHA = "c80d9ec92c4e657ee8752350096a06a4112456f6d8b08d70f6d9ca743ff4d298"
CF = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}/observations/"
API = f"https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/{RUN}/observers/"
PEERS = (1557806859, 1557806887)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def get(url):
    for delay in (1, 2, 4, 8, 16):
        try:
            with urlopen(url, timeout=30) as response:
                return response.read()
        except HTTPError as error:
            if error.code != 429 or delay == 16:
                raise
            time.sleep(delay)


def frozen(law, live=False):
    run = law / "runs" / RUN
    manifest = (run / "manifest.json").read_bytes().replace(b"\r\n", b"\n")
    require(sha(manifest) == MANIFEST_SHA, "wrong local manifest")
    center = (run / "level202-central.json").read_bytes().replace(b"\r\n", b"\n")
    expected = json.loads(manifest)["files"][f"{RUN}/level202-central.json"]["sha256"]
    require(sha(center) == expected, "wrong offset-base receipt")
    base = int(json.loads(center)["key_offset_base"])
    wiring = json.loads((law / "openwave/row_30/collective-wiring.json").read_text())
    require(wiring["manifestSHA256"] == MANIFEST_SHA, "wrong wiring run")
    birth = (wiring["source"]["a"], wiring["source"]["b"])
    rim = tuple(wiring["faces"][1])
    owners = (*birth, *rim, *PEERS)
    if live:
        require(sha(get(f"{CF}{RUN}/manifest.json")) == MANIFEST_SHA, "wrong live manifest")
        raw = b"".join(get(f"{API}{base + offset}?round=2") + b"\n" for offset in owners)
    else:
        raw = (HERE / "receipts.jsonl").read_bytes().replace(b"\r\n", b"\n")
    require(sha(raw) == RECEIPTS_SHA, "archive reply bytes differ from the frozen acquisition")
    return base, birth, rim, [json.loads(line) for line in raw.splitlines()]


def compare(base, birth, rim, responses):
    rows = {int(r["observer"]) - base: r for r in responses}
    require(len(responses) == len(rows) == 10 and set(rows) == {*birth, *rim, *PEERS},
            "expected one native response from each owner")
    for r in rows.values():
        require((r["release"], r["run"], r["record"]["cut"]) == (RELEASE, RUN, 2),
                "mixed acquisition")
        require(r["electric"]["unit"] == "e/3" and
                r["electric"]["reference"] == "change from the prepared seam flux" and
                r["electric"]["cohort"] == "sharp electric comparison on a matched preparation",
                "mixed electric instrument")
        e = r["electric"]
        require(sum(s["outward_change"] for s in e["seams"]) == e["primary_charge"] - e["initial_charge"],
                "inconsistent local charge budget")

    def seam(a, b):
        matches = [s for s in rows[a]["electric"]["seams"] if int(s["peer"]) - base == b]
        require(len(matches) == 1, "missing or ambiguous peer seam")
        return matches[0]

    def paired(a, b):
        s, t = seam(a, b), seam(b, a)
        require((s["slot"], s["peer_slot"], s["outward_change"]) ==
                (t["peer_slot"], t["slot"], -t["outward_change"]), "nonreciprocal primary reading")
        return s, t

    birth_charge = []
    birth_books = []
    for a, s in zip(birth, paired(*birth)):
        r, e = rows[a]["record"], rows[a]["electric"]
        book = [k for k in r["book_receipts"] if k["slot"] == s["slot"]]
        require(len(book) == 1 and book[0]["status"] == "strict" and
                r["formed_partner_slot"] == s["slot"] and r["final_home_load"] == 1 and
                r["payload"] == "formed_weak_singlet_half", "wrong formation or custody")
        birth_books.append((book[0]["self_prepared_or_carried_load"], book[0]["peer_prepared_or_carried_load"],
                            book[0]["book_dependency_depth"]))
        birth_charge.append([e["initial_charge"], e["primary_charge"], s["outward_change"]])
    require(birth_books == [(0, 2, 49), (2, 0, 49)], "different preparation or source booking")
    require(birth_charge == [[0, -3, -3], [-3, 0, 3]], "wrong charged birth")
    for a, b in zip(rim, (*rim[1:], rim[0])):
        require(paired(a, b)[0]["outward_change"] == 0, "primary charge crossed a flight seam")

    def control(sender, receiver):
        source, dest = rows[sender], rows[receiver]
        s, t = paired(sender, receiver)
        terminal = source["record"]["terminal"]
        require(terminal["status"] == "acquired" and terminal["route_slot"] == s["slot"] and
                terminal["dependency_certificate"] is True,
                "clock belongs to another operation")
        copy = [c for c in dest["record"]["terminal"]["receiver_comparison_copies"]
                if c["slot"] == t["slot"]]
        require(len(copy) == 1 and copy[0]["stock"] == source["record"]["payload"] and
                [copy[0]["raw_sender_read"], copy[0]["corrected_sender_read"]] == terminal["joint_plus"],
                "receiving copy disagrees with sender")
        exposure = terminal["clock_exposure_pi_over_six"]
        require(len(exposure) == 2 and all(isinstance(n, int) for n in exposure) and
                0 < exposure[0] < exposure[1], "missing paired local exposures")
        qs, qr = (r["electric"]["primary_charge"] for r in (source, dest))
        signed = []
        for r, k, shift in ((source, s, qr - qs), (dest, t, qs - qr)):
            idle = r["electric"]["idle_exchange_and_return"]
            require(idle is not None and idle["slot"] == k["slot"], "unpaired idle exchange")
            observed = [idle["outward_after_exchange"], idle["outward_after_return"]]
            require(observed == [k["outward_change"] + shift, k["outward_change"]],
                    "charge difference fails to predict forward or return flux")
            signed.append(observed)
        return dict(sender=sender, receiver=receiver, exposure_pi_over_six=exposure,
                    charges_thirds=[qs, qr], loads=[r["record"]["final_home_load"] for r in (source, dest)],
                    forward_and_return_thirds=signed, compared_sign_bits=terminal["joint_plus"])

    path = (rim[4], rim[5], rim[0], rim[1], rim[2], rim[3])
    terminals = {a: rows[a]["record"]["terminal"]["status"] for a in (*birth, *path)}
    return dict(birth=birth, birth_initial_final_outward_thirds=birth_charge,
                path=path, path_initial_charge_thirds=[rows[a]["electric"]["initial_charge"] for a in path],
                path_primary_charge_thirds=[rows[a]["electric"]["primary_charge"] for a in path],
                path_final_loads=[rows[a]["record"]["final_home_load"] for a in path],
                terminal_statuses=terminals, controls=[control(rim[1], PEERS[0]), control(PEERS[1], rim[3])])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--law-dir", type=Path, default=Path("model/candidate_laws/reciprocal_seam"))
    parser.add_argument("--live", action="store_true", help="recover and verify the same acquisition from the public API")
    args = parser.parse_args()
    print(json.dumps(compare(*frozen(args.law_dir, args.live)), indent=2))
