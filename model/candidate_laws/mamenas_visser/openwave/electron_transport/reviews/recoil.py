"""Independent OW-02/03 referee's reader. Uses raw histograms and public bin ordering only."""
import argparse
import cmath
import gzip
import hashlib
import json
import math
from pathlib import Path


DEFAULT = Path(__file__).resolve().parents[2] / "row_02" / "charged_recoil"
Z = [cmath.exp(2j*math.pi*k/5) for k in range(5)]
SIZE = 2**21


def rows(hist):
    assert sum(hist) == SIZE and all(isinstance(x, int) and x >= 0 for x in hist)
    n = (len(hist)-1)//5
    assert len(hist)==1+5*n
    return [hist[1+r*n:1+(r+1)*n] for r in range(5)]


def halfwidth(n, width):
    return width * math.sqrt(math.log(2**21 / 0.01)/(2*n))


def generated_singletons():
    chosen = set()
    mask = (1<<64)-1
    for level in (12,13):
        for cell in range(4096):
            state = ((2026112900+level)^(cell<<9)) + 0x9e3779b97f4a7c15
            state &= mask
            state = ((state^(state>>30))*0xbf58476d1ce4e5b9)&mask
            state = ((state^(state>>27))*0x94d049bb133111eb)&mask
            word = (state^(state>>31))&0xfff
            if word.bit_count()==1:
                chosen.add(f"{level}/{cell}/{word.bit_length()-1}")
    return chosen


def complex_clear(pulse, edge=0):
    """Same normalized sharp mark; four chosen clear references in a two-dimensional plane."""
    q = math.sqrt(0.5)
    # The third basis vector denotes the actual marked ray, orthogonal to both clear references.
    material = ((0,0,1),(1,0,0),(q,q,0),(q,1j*q,0),(1,0,0))
    waves = [(1+z)*z**(-pulse)/math.sqrt(10) for z in Z]
    swap = list(range(5))
    other = (edge+1)%5
    swap[edge], swap[other] = other, edge
    overlap = 0j
    for i, a in enumerate(waves):
        for j, b in enumerate(waves):
            matrix = math.prod(
                sum(v.conjugate()*u for v,u in zip(material[(k-i)%5],material[(swap[k]-j)%5]))
                for k in range(5)
            )
            overlap += a.conjugate()*b*matrix
    assert abs(overlap.imag) < 1e-13
    return (1-overlap.real)/2


def review(path):
    primary_raw = (path/"counts.json.gz").read_bytes()
    second_raw = (path/"structure.json.gz").read_bytes()
    data = json.loads(gzip.decompress(primary_raw))
    second = json.loads(gzip.decompress(second_raw))
    assert int(data["starts"])==int(second["starts"])==SIZE
    assert data["seeds"]==[781031,781039] and second["seeds"]==[781087,781093]
    assert data["panels"].keys()==second["sources"].keys()==generated_singletons()
    assert len(data["panels"])==18
    totals = [0,0]
    refused = [0,0]
    transfers = [0,0]
    admitted = [0,0]
    signs_by_source = []
    largest_native_y = max_width = worst_alias_fraction = max_corr_error = 0
    smallest_control = 2
    comparisons = 0
    largest_signed_increment = max_two_time_sine = 0
    eigenvalues = [0.8+0.2*Z[k].real for k in (1,2)]
    for key, panel in data["panels"].items():
        source = second["sources"][key]
        level, address, start = map(int, key.split("/"))
        assert level in (12,13) and panel["cell"]["cell"]==address and panel["ring"][0]==start
        word = int.from_bytes(bytes.fromhex(panel["cell"]["cell_bytes_hex"]["internal"])[:2], "little")&4095
        assert word == (1<<start)
        best = []
        for station in range(2):
            assert panel["blank"][station] == [SIZE,0,0,0,0]
            totals[0] += SIZE
            for curves in panel["readings"].values():
                assert sum(curves[station])==SIZE
                totals[0] += SIZE
                refused[0] += curves[station][0]
            for curves in source.values():
                assert sum(curves[station])==SIZE
                totals[1] += SIZE
                refused[1] += curves[station][0]
            momentum = rows(panel["readings"]["1/momentum"][station])
            for r, bank in enumerate(momentum):
                for m, n in enumerate(bank):
                    assert not n or (m+r)%5 in (0,1)
                admitted[station]+=sum(bank)
                if r:
                    transfers[station]+=sum(bank)
            assert all(not sum(b) for b in rows(panel["readings"]["0/momentum"][station])[1:])
            sign = rows(panel["readings"]["1/first_sign"][station])
            strongest = 0
            for e in range(5):
                signals = []
                for bank in sign:
                    rolled = bank[10*e:10*(e+1)]
                    n = sum(rolled)
                    signals.append((sum(rolled[5:])/n, halfwidth(n,1)))
                strongest = max(strongest,
                                max(abs(x-y)-ex-ey for x,ex in signals for y,ey in signals))
            best.append(strongest)
            for age in data["ages"]:
                for kind in ("native","reference"):
                    recoil_bins = rows(panel["readings"][f"1/{kind}/{age}"][station])
                    sines = []
                    for bank in recoil_bins:
                        n = sum(bank)
                        y = 2*sum(c*z.imag for c,z in zip(bank,Z))/n
                        er = halfwidth(n,4)
                        sines.append((y,er))
                        if kind == "native":
                            largest_native_y = max(largest_native_y, abs(y))
                            max_width = max(max_width, er)
                            assert abs(y) <= er
                    if kind == "reference" and age==2:
                        (a,da),(b,db) = sines[:2]
                        smallest_control = min(smallest_control,a-b-da-db)
            words = rows(source["words"][station])
            assert all(len(w)==320 for w in words)
            for r,partner in ((0,1),(2,4)):
                n,m = sum(words[r]),sum(words[partner])
                er = halfwidth(n,1)+halfwidth(m,1)
                for a,b in zip(words[r],words[partner]):
                    ratio = abs(a/n-b/m)/er
                    worst_alias_fraction = max(worst_alias_fraction,ratio)
                    assert ratio<=1
                    comparisons+=1
            for age in second["ages"]:
                for bank in rows(source[str(age)][station]):
                    n=sum(bank)
                    for mode,ev in enumerate(eigenvalues,1):
                        # Final minus initial cyclic address, with no use of injected kick labels.
                        correlation = sum(count * Z[((j%5-j//5)*mode)%5]
                                          for j,count in enumerate(bank))/n
                        max_corr_error=max(max_corr_error,abs(correlation.real-ev**age))
                        max_two_time_sine=max(max_two_time_sine,abs(correlation.imag))
                        assert max(abs(correlation.imag),abs(correlation.real-ev**age))<=halfwidth(n,2)
            for bank in rows(source["velocity"][station]):
                product=sum(count * ((j//3)%3-1)*(j%3-1) for j,count in enumerate(bank))/sum(bank)
                largest_signed_increment=max(largest_signed_increment,abs(product))
                assert abs(product)<=halfwidth(sum(bank),2)
        signs_by_source.append(best)
    # Falsifier: a physically defined complex clear reference can break the real-history alias.
    clear = [complex_clear(0),complex_clear(1)]
    assert clear[0] < 0.31 and clear[1] > 0.39
    return {"file_sha256":[hashlib.sha256(x).hexdigest() for x in (primary_raw,second_raw)],
            "original_starts":totals,"aperture_refusals":refused,"momentum_admitted_by_station":admitted,
            "nonzero_recoil_by_station":transfers,"both_stations_first_sign_sources":sum(min(x)>0 for x in signs_by_source),
            "largest_first_sign_lower":max(max(x) for x in signs_by_source),
            "actual_native_density_max_sine":largest_native_y,"native_density_largest_width":max_width,
            "coherent_control_min_signed_difference_lower":smallest_control,
            "raw_history_bin_pairs":comparisons,"max_conditional_bin_difference_over_bound":worst_alias_fraction,
            "both_two_time_real_error":max_corr_error,"max_two_time_sine":max_two_time_sine,
            "max_velocity_correlation":largest_signed_increment,"native_density_eigenvalues":eigenvalues,
            "conditional_complex_clear_first_sign_0_1":clear}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study",type=Path,nargs="?",default=DEFAULT)
    print(json.dumps(review(parser.parse_args().study),indent=2))
