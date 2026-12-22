"""Extract the published input rows and the complete gas-profile/lensing intersection."""

import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path
import re
import tarfile
from tempfile import NamedTemporaryFile
from shutil import copyfileobj
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
URLS = {
    "xcop-release.tar.gz": "https://drive.switch.ch/index.php/s/j3WUOYXWgv9Jbnz/download?download=1",
    "clens": "https://arxiv.org/src/1912.04414v1",
    "xgas": "https://arxiv.org/src/2401.17308v3",
    "dragon": "https://arxiv.org/src/1802.02583v1",
    "clump": "https://arxiv.org/src/1606.05657v1",
    "lensgal": "https://arxiv.org/src/2406.09685v1",
}
EXPECTED = {
    "xcop-release.tar.gz": "0edf5038b419b70d070b73b22f4801e27f318b0854db61eec52142c27c140d94",
    "clens": "234a28ace97f0c0ac01804f2f4de97a782e1b9518833dd8e58735ea88c9d5cbc",
    "xgas": "8e0a030592d587031863a95e4645582f6463c9adb5495b804605447f663d46bf",
    "dragon": "e8d56900473c517878e900e7e6b9f1b81c2ddc73a89767a83f0b477f6bfe4eed",
    "clump": "4c455eb8c5320a57abefe17d915a22d05d0143c3dbbf6482b587e69d2535abeb",
    "lensgal": "4a3ae0518cefddcb2aae64bed7c4fdf0eff1f8d6bcccbb8a55327081f87959e0",
}
ID_ALIAS = {"ZWCL1215": "ZW1215"}


def cached(folder, key):
    path = folder / key
    if not path.is_file():
        folder.mkdir(exist_ok=True, parents=True)
        with NamedTemporaryFile(dir=folder, delete=False) as out:
            temporary = Path(out.name)
            try:
                with urlopen(URLS[key], timeout=120) as source:
                    copyfileobj(source, out)
                out.flush()
                with temporary.open("rb") as check:
                    if file_digest(check, "sha256").hexdigest() != EXPECTED[key]:
                        raise ValueError(
                            f"Downloaded bytes differ from the registered {key} source"
                        )
                temporary.replace(path)
            finally:
                temporary.unlink(missing_ok=True)
    with path.open("rb") as check:
        if file_digest(check, "sha256").hexdigest() != EXPECTED[key]:
            raise ValueError(f"Cached bytes differ from the registered {key} source")
    return path


def article(path, name):
    with tarfile.open(path) as archive:
        return archive.extractfile(archive.getmember(name)).read().decode()


def uncertainty(field):
    hit = re.fullmatch(r"\$(\d+\.\d+)_\{-(\d+\.\d+)\}\^\{\+(\d+\.\d+)\}\$", field)
    if not hit:
        raise ValueError(field)
    return list(map(float, hit.groups()))


def sexagesimal(text, ra):
    h, m, s = (
        text.replace(r"\hspace{1.5pt}", "")
        .replace(r"\hspace{0.5pt}", "")
        .replace("--", "-")
        .split(":")
    )
    value = abs(int(h)) + int(m) / 60 + float(s) / 3600
    return value * (15 if ra else -1 if h.startswith("-") else 1)


def match_clusters(tex, names):
    coord, mass = {}, {}
    for line in tex.splitlines():
        if not re.match(r"^\s*\d+\s*&", line):
            continue
        cols = [v.strip() for v in line.split("&")]
        if len(cols) not in (8, 13) or not re.fullmatch(r"\d+\.\d+", cols[2]):
            continue
        name = ID_ALIAS.get(cols[1], cols[1])
        if len(cols) == 13 and ":" in cols[3]:
            coord[name] = dict(
                redshift=float(cols[2]),
                ra_deg=sexagesimal(cols[3], True),
                dec_deg=sexagesimal(cols[4], False),
            )
        if len(cols) == 8 and r"\pm" in cols[3] and "_{" in cols[5]:
            mass[name] = (cols[5], cols[6])
    all_lenses = sorted(mass)
    cluster = {}
    for name in sorted(set(names) & set(mass)):
        radius, reading = mass[name]
        cluster[name] = dict(
            **coord[name],
            radius_mpc=uncertainty(radius),
            aperture_mass_1e14_msun=uncertainty(reading),
            author_fields=[radius, reading],
        )
    return all_lenses, cluster


def cgm_rows(tex):
    table = tex.split(r"\label{tab:betamodel}", 1)[1].split(r"\end{tabular}", 1)[0]

    def three(prefix):
        line = next(line for line in table.splitlines() if line.startswith(prefix))
        return [
            list(
                map(
                    float,
                    re.search(r"([\d.]+)_\{-([\d.]+)\}\^\{\+([\d.]+)\}", x).groups(),
                )
            )
            for x in line.split("&")[1:]
        ]

    betas, cores = three(r"$\beta$"), three(r"$r_{\rm c}")

    def line_start(k):
        return next(
            line for line in tex.splitlines() if line.replace(" ", "").startswith(k)
        )

    bins = ["10.5&11.0&", "11.0&11.25&", "11.25&11.5&"]
    selected = [line_start(tag).split("&") for tag in bins]
    frac = re.search(r"= 0.12\\pm0.06, 0.07\\pm0.02, 0.06\\pm0.01", tex)
    vir = re.search(
        r"taken as \$1.3\\times10\^\{12\}M_\\odot\$, \$4.2\\times10\^\{12\}M_\\odot\$, and \$1.2\\times10\^\{13\}M_\\odot\$",
        tex,
    )
    assert frac and vir
    rows = {}
    for i, (gal, f, err, mvir) in enumerate(
        zip(
            ("MW", "M31", "2M31"),
            (0.12, 0.07, 0.06),
            (0.06, 0.02, 0.01),
            (1.3e12, 4.2e12, 1.2e13),
            strict=True,
        )
    ):
        col = selected[i]
        a, b = re.search(r"([\d.]+)\\times10\^\{(\d+)\}", col[2]).groups()
        rows[gal] = dict(
            beta=betas[i],
            core_kpc=cores[i],
            median_stellar_mass_msun=float(a) * 10 ** int(b),
            redshift=float(col[8]),
            mean_virial_mass_msun=mvir,
            stars_plus_hot_fraction=[f, err],
        )
    return rows


def run(folder, write):
    paths = {k: cached(folder, k) for k in URLS}
    raw = HERE / "data"
    if write:
        raw.mkdir(exist_ok=True)
    with tarfile.open(paths["xcop-release.tar.gz"]) as arch:
        files = {
            p.name.split("/")[0]: p
            for p in arch.getmembers()
            if p.name.endswith("_density_L1.fits")
        }
        all_lenses, clusters = match_clusters(
            article(paths["clens"], "masses.tex"), files
        )
        assert (
            set(clusters) == {"A85", "A1795", "A2029", "A2142", "ZW1215"}
            and len(files) == 12
            and len(all_lenses) == 100
        )
        for name, row in clusters.items():
            v = arch.extractfile(files[name]).read()
            dest = raw / (name + "_density_L1.fits")
            if write:
                dest.write_bytes(v)
            else:
                assert dest.read_bytes() == v
            row["density_member"] = files[name].name
            row["density_sha256"] = sha256(v).hexdigest()
    dragon = article(paths["dragon"], "Zhang_accepted_2col.tex")
    clump = article(paths["clump"], "A2142_version_accepted.tex")
    lens = article(paths["lensgal"], "lensing-BTFR.tex")
    assert r"1.4\pm0.2\times10^8" in dragon and "3:1" in dragon
    assert r"\sqrt{C}=1.18\pm0.06" in clump and r"\sqrt{C}=1.1$" in clump
    assert all(value in lens for value in ("5.414", "11550", "38.2", "0.22"))
    output = dict(
        sources={k: dict(url=URLS[k], sha256=EXPECTED[k]) for k in paths},
        optical_inventory=dict(
            radius_kpc=30, outer_stellar_mass_msun=140000000, quoted_error_msun=20000000
        ),
        A2142_clumping=dict(inner_approx_sqrt_C=1.1, R200_sqrt_C=[1.18, 0.06]),
        xcop_sample=sorted(files),
        lensing_apertures=all_lenses,
        clusters=clusters,
        cgm=cgm_rows(article(paths["xgas"], "aa49412_24corr.tex")),
    )
    path = HERE / "inputs.json"
    if write:
        path.write_text(json.dumps(output, indent=1) + "\n")
    else:
        assert json.loads(path.read_bytes()) == output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", required=True, type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    run(args.cache, args.write)
