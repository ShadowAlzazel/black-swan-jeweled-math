"""Build the offline explorer and compare the two exact torus algorithms."""

import argparse
from itertools import product
import json
from pathlib import Path
import random
from math import dist

from kw_torus import count_pair_costs
from torus_transfer import edge_ends, grid_edges, solve_torus
from transfer_spectra import run as spectra

HERE = Path(__file__).resolve().parent


def compare_torus_algorithms():
    length, width = 4, 3
    randomizer = random.Random(561127)
    checks = []
    for diagonal in (False, True):
        costs = {e: (randomizer.randrange(-1, 2), randomizer.randrange(-1, 2))
                 for e in grid_edges(length, width, diagonal)}
        transfer = solve_torus(length, width, costs, diagonal=diagonal)
        minima = {}
        for ax, ay in product((0, 1), repeat=2):
            translated = {}
            for (x, y, direction), pair in costs.items():
                edge = x, y, direction
                ends = edge_ends(length, width, edge)
                key = tuple(sorted(v*length+u for u,v in ends))
                seam = ((ax and x==length-1 and direction!="y")
                         ^ (ay and y==width-1 and direction!="x"))
                translated[key] = pair[::-1] if seam else pair
            exact = count_pair_costs(length,width,translated,diagonal=diagonal)
            sector = f"{ax}{ay}"
            assert transfer["sectors"][sector]["minimum_cost"] == exact["minimum_cost"]
            minima[sector] = exact["minimum_cost"]
        checks.append(dict(diagonal=diagonal, minima=minima))
    return dict(length=length,width=width,checks=checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    computed = spectra()
    exact = compare_torus_algorithms()
    torus_results = json.loads((HERE / "torus_results.json").read_text())
    template = (HERE / "explorer.template.html").read_text()
    report_path = HERE / "explorer_results.json"
    lab_path = HERE / "topological_transfer_lab.html"
    if args.verify:
        saved = json.loads(report_path.read_text())
        old_spectra = saved.pop("spectra")
        assert saved == exact
        compare_spectra(old_spectra,computed)
        views = old_spectra
    else:
        views = computed
    exact["spectra"] = computed
    lab_data = dict(tori=torus_results["visual_tori"], spectra=views["views"],
                    branch=views["branch_point"])
    html = template.replace("__DATA__",json.dumps(lab_data,separators=(",",":"),
                            sort_keys=True).replace("<","\\u003c"))
    if args.verify:
        if lab_path.read_text() != html:
            raise SystemExit("The explorer differs from the saved data or template")
    else:
        report_path.write_text(json.dumps(exact, indent=2, sort_keys=True) + "\n")
        lab_path.write_text(html)
    print("Transfer counts, spectral tracks, torus cross-checks and explorer data passed.")


def compare_spectra(saved, computed):
    for key in ("cyclic_truth_tables", "coefficient_identities"):
        assert saved[key] == computed[key]
    assert abs(saved["branch_point"]-computed["branch_point"]) < 1e-12
    for model, fresh in computed["views"].items():
        expected = saved["views"][model]
        for target, loop in fresh["loops"].items():
            previous = expected["loops"][target]
            assert previous["endpoint"] == loop["endpoint"]
            assert previous["maximum_residual"] < 1e-12
            assert len(previous["path"]) == len(loop["path"])
            for old,new in zip(previous["path"],loop["path"]):
                assert dist(old,new)<1e-8
            for old,new in zip(previous["spectra"],loop["spectra"],strict=True):
                assert all(dist(a,b)<1e-8 for a,b in zip(old,new,strict=True))
        for length, roots in fresh["zeros"].items():
            old = expected["zeros"][length]
            assert old["maximum_relative_residual"] < 2e-6
            assert all(dist(a,b)<1e-8 for a,b in zip(old["points"],roots["points"],strict=True))


if __name__ == "__main__":
    main()
