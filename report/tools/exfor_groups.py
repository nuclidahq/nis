"""
The group cross sections of each EXFOR 14 MeV reaction from 13.2 to 15.2 MeV (the 1102 groups there are 200 keV
wide), for one library. It shows how fast the cross section changes from one group to the next: where it changes
much, the value of one group (a histogram) is not the cross section at the energy of the measurement.

    uv run python report/tools/exfor_groups.py --reaction-data data/jeff4.reac --decay-data data/jeff4.dec \
        --output report/build/exfor-groups-jeff4.json
"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

from nisbench.engines import NuclearData, _PynisData, cross_sections, reaction_cache  # noqa: E402
from nisbench.format import load_benchmarks  # noqa: E402

# the centres of the 1102 groups from 13.2 to 15.2 MeV
CENTRES = [13.3e6 + 0.2e6 * i for i in range(10)]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--decay-data", required=True)
    p.add_argument("--reaction-data", required=True)
    p.add_argument("--output", required=True)
    a = p.parse_args()
    cases = load_benchmarks(["exfor14"])[0].cases
    cache = reaction_cache(Path(a.reaction_data), ROOT / "build/bin/nis_cache")
    d = _PynisData(NuclearData(Path(a.decay_data), cache))
    nis = d.nis
    mats = {e: nis.core.reaction_mat(d.reaction_data, nis.core.Spectrum([e * 0.9999, e * 1.0001], [1.0]), None)
            for e in CENTRES}
    out = {}
    for case in cases:
        m = case.measurements[0]
        reaction = (m.target, m.product, m.all_states)
        try:
            out[case.name] = [cross_sections(nis, mats[e], 1.0, [reaction], d.decay_mat)[reaction] * 1e27
                              for e in CENTRES]
        except RuntimeError as error:
            out[case.name] = str(error)
    Path(a.output).write_text(json.dumps({"energies_ev": CENTRES, "mb": out}, indent=0))


if __name__ == "__main__":
    main()
