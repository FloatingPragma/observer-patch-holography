"""Reconstruct the full atomic disk from checksum-pinned THINGS images, with independently observed light and molecular gas."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from cosmology.rar_deep_regime import rar_deep_regime_diagnostic as sparc
from cosmology.rar_deep_regime.boundary_source import maps as sky
from cosmology.rar_deep_regime.boundary_source import source as leroy

HERE = Path(__file__).resolve().parent
FINE = sky.FINE


def read(p):
    return json.loads(p.read_bytes())


def reconstruct(cache):
    inherited = read(HERE.parent.parent / "maps.json")
    raw_ledger = {n: v for n, v in read(sky.HERE / "map_inputs.json").items()}
    raw_ledger.update(
        {n: v["radio"] for n, v in read(sky.HERE / "gas_image_inputs.json").items()}
    )
    profile = {}
    for line in (sparc.DATA / "table2.dat").read_text().splitlines():
        if line.strip():
            profile.setdefault(line[:11].strip(), []).append(
                tuple(float(line[a:b]) for a, b in ((19, 25), (60, 67), (68, 76)))
            )
    sample, _ = leroy.enroll()

    def load(name):
        meta, leroy_row, table, _, _ = sample[name]
        orig = inherited["maps"][name]
        distance = meta["dist_mpc"]
        grid, info = sky.raw_map(name, distance, cache)
        assert info["raw_fits_sha256"] == raw_ledger[name]["raw_fits_sha256"]
        size = grid.shape[0]
        coord = (np.arange(size) - size / 2 + 0.5) * FINE
        offsets = ((np.arange(4) + 0.5) / 4 - 0.5) * FINE
        by_bin = np.zeros(int(np.ceil(np.sqrt(2) * size / 2)) + 2)
        for dx in offsets:
            for dy in offsets:
                bins = (
                    np.hypot(coord[:, None] + dx, coord[None, :] + dy) / FINE
                ).astype(int)
                by_bin += (
                    np.bincount(
                        bins.ravel(), weights=grid.ravel(), minlength=len(by_bin)
                    )
                    / 16
                )
        by_bin = by_bin[: np.nonzero(by_bin)[0][-1] + 1]
        h_edges = FINE * np.arange(len(by_bin) + 1)
        h = by_bin / (np.pi * 1e6 * np.diff(h_edges**2))
        assert abs(by_bin.sum() - grid.sum()) < 1e-10 * grid.sum()
        source_r = (
            np.array([float(r["r"]) for r in table])
            * distance
            / float(leroy_row["Dist"])
        )
        source_e = leroy.edges(source_r)
        np.testing.assert_allclose(source_e, orig["edges"], atol=1e-9)
        star = leroy.filled(source_r, table, "Sigma*")[0]
        h2 = leroy.filled(source_r, table, "SigmaH2")[0]
        radii, ld, lb = np.asarray(profile[name]).T
        # The orbital sample has a quality cut. All photometric radii remain usable as sources.
        assert np.all(np.diff(radii) > 0) and np.all(np.isin(orig["radius_kpc"], radii))
        assert np.all(ld >= 0) and np.all(lb >= 0)
        # Only the published outer light is used, through the last tabulated radius.
        photo_edges = np.r_[radii[0], (radii[1:] + radii[:-1]) / 2, radii[-1]]
        light = 0.5 * ld + 0.7 * lb
        edges = np.unique(np.round(np.r_[0.0, source_e, h_edges, photo_edges], 9))
        mid = (edges[:-1] + edges[1:]) / 2

        def sample_annuli(values, shells):
            return np.r_[values, 0][np.searchsorted(shells[1:], mid)]

        inner_star = sample_annuli(star, source_e)
        outer_star = np.where(
            (mid >= source_e[-1]) & (mid >= radii[0]),
            sample_annuli(light, photo_edges),
            0.0,
        )
        gas = sample_annuli(h, h_edges)
        molecular = sample_annuli(h2, source_e)
        area = np.pi * 1e6 * np.diff(edges**2)
        parts = {
            "inner_stars": inner_star,
            "outer_starlight": outer_star,
            "molecular": molecular,
            "atomic_He": gas,
        }
        old_mass = (
            np.pi
            * 1e6
            * np.diff(np.asarray(orig["edges"]) ** 2)
            @ np.asarray(orig["surface_msun_pc2"])
        )
        return name, dict(
            edges=edges.tolist(),
            surface_msun_pc2=sum(parts.values()).tolist(),
            mass_components_msun={k: float(area @ v) for k, v in parts.items()},
            atomic_beyond_original_map_msun=float(area @ (gas * (mid >= source_e[-1]))),
            original_map_msun=old_mass,
            radio=info,
            source_Galactocentric_atomic_apertures_msun=by_bin.tolist(),
            map_extent_kpc=float(h_edges[-1]),
            optical_end_kpc=float(radii[-1]),
            original_end_kpc=float(source_e[-1]),
            input_radio_url="https://www2.mpia-hd.mpg.de/THINGS/Data_files/"
            + name.replace("NGC", "NGC_").replace("IC", "IC_")
            + "_NA_MOM0_THINGS.FITS",
        )

    with ThreadPoolExecutor(3) as pool:
        maps = dict(pool.map(load, sample))
    assert set(maps) == set(inherited["maps"])
    return dict(
        annulus_width_kpc=FINE,
        maps=maps,
        source_sha256={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (
                sparc.DATA / "table1.dat",
                sparc.DATA / "table2.dat",
                leroy.HERE / "leroy_table7.dat",
                leroy.HERE / "leroy_sample.dat",
                sky.HERE / "gas_image_inputs.json",
                sky.HERE / "map_inputs.json",
            )
        },
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = reconstruct(args.cache)
    dest = HERE / "radio_maps.json"
    if args.write:
        dest.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    else:
        assert result == read(dest)
    for name, row in result["maps"].items():
        print(name, sum(row["mass_components_msun"].values()), row["map_extent_kpc"])
