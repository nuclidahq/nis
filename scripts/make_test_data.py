"""
Make the small nuclear data files of the integration tests (src/tests/resources/mini), from the full data.

The tests must run with no downloads and no processing (the reaction data takes hours to make), so they use
a small extract of the full data:
    - reactions.reac: the reaction data of the targets only (from data/jeff4.reac)
    - decay.dec: the decay data of each nuclide that atoms can get to from the targets, with the reactions
      of the targets and all the decays (from data/jeff311.dec)

A nuclide that is not in decay.dec is stable in the tests. The results of the tests are not the same as with the
full data (no reactions of the products), but they do not need to be: the tests check that NIS gives the same
results as when the expected results were made.

    uv run python scripts/make_test_data.py --decay-data data/jeff311.dec --reaction-data data/jeff4.reac

Then make the expected results again (src/tests/resources/mini/expected.csv):

    NIS_WRITE_EXPECTED=1 ./build/bin/nistests "[integration]"
"""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "processing"))

from nisdata import endf  # noqa: E402

TARGETS = ["Al27", "Co59", "Nb93"]
OUTPUT = ROOT / "src" / "tests" / "resources" / "mini"


def split_materials(path: Path) -> list:
    """The text of each material of a tape, as a tape of one material (TPID, the material, TEND)."""
    materials = []
    lines = []
    with open(path) as f:
        f.readline()  # TPID
        for line in f:
            line = line.rstrip("\r\n") + "\n"
            mat = endf.mat_mf_mt(line)[0]
            if mat == -1:
                break
            lines.append(line)
            if mat == 0:  # MEND, the end of the material
                materials.append(endf.tpid_line("") + "".join(lines) + endf.tend_line())
                lines = []
    return materials


def keep_section(mf: int, mt: int, is_reaction_mt) -> bool:
    """The sections NIS reads: MF1 (the header), MF10, and in MF3 the reactions and the inelastic levels
    (MT 51-91, for the levels that break up). The rest (resonances, covariances, sums, heating, ...) is not used."""
    if mf in (1, 10):
        return True
    return (mf == 3) and (is_reaction_mt(mt) or 51 <= mt <= 91)


def strip_material(text: str, is_reaction_mt) -> str:
    """The material with only the sections that NIS reads (with their SEND and FEND lines)."""
    lines = text.splitlines(keepends=True)
    out = lines[:1]  # TPID
    kept_in_file = False
    previous = None
    for line in lines[1:]:
        mat, mf, mt = endf.mat_mf_mt(line)
        if mat <= 0:  # MEND, TEND
            out.append(line)
        elif mf == 0:  # FEND
            if kept_in_file:
                out.append(line)
            kept_in_file = False
        elif mt == 0:  # SEND
            if keep_section(mf, previous, is_reaction_mt):
                out.append(line)
        elif keep_section(mf, mt, is_reaction_mt):
            out.append(line)
            kept_in_file = True
        previous = mt if mt != 0 else previous
    return "".join(out)


def check_same_matrix(full: Path, stripped: Path) -> None:
    """The reaction matrix of the stripped data must be the same as of the full data."""
    import pynis
    core = pynis.core
    bounds = [1e-5 * 10 ** (i / 10) for i in range(131)]
    spectrum = core.Spectrum(bounds, [10 ** (i % 7) for i in range(len(bounds) - 1)])
    a = core.reaction_mat_from_file(str(full), spectrum)
    b = core.reaction_mat_from_file(str(stripped), spectrum)
    if a.nnz == 0 or (a != b).nnz != 0:
        raise SystemExit(f"the reaction matrix of {stripped} is not the same as of {full}")


def strip_decay_spectra(text: str) -> str:
    """The material with no decay spectra in MF8/MT457 (NSP = 0). NIS reads only the half-life, the average
    decay energies and the decay modes, which are the first 3 records of the section."""
    lines = text.splitlines(keepends=True)
    out = []
    i = 0
    while i < len(lines):
        line = lines[i]
        mat, mf, mt = endf.mat_mf_mt(line)
        if (mf, mt) != (8, 457):
            out.append(line)
            i += 1
            continue
        # HEAD: ZA AWR LIS LISO NST NSP, with NSP set to 0
        out.append(line[:55] + f"{0:11d}" + line[66:])
        i += 1
        # the average decay energies (LIST of 2*NC), then the decay modes (LIST of 6*NDK)
        for _ in range(2):
            n = endf.endf_int(lines[i][44:55])
            count = 1 + (n + 5) // 6
            out.extend(lines[i:i + count])
            i += count
        # skip the spectra, to the SEND line
        while endf.mat_mf_mt(lines[i])[2] != 0:
            i += 1
    return "".join(out)


def check_same_decay(full: Path, stripped: Path) -> None:
    """The decay matrix and the decay energies of the stripped data must be the same as of the full data."""
    import pynis
    core = pynis.core
    a, b = core.decay_mat_from_file(str(full)), core.decay_mat_from_file(str(stripped))
    if a.nnz == 0 or (a != b).nnz != 0:
        raise SystemExit(f"the decay matrix of {stripped} is not the same as of {full}")
    ea, eb = core.decay_energy_data_from_file(str(full)), core.decay_energy_data_from_file(str(stripped))
    for name in ("decay_constants", "light_particle", "electromagnetic", "heavy_particle"):
        if list(getattr(ea, name)) != list(getattr(eb, name)):
            raise SystemExit(f"the {name} of {stripped} are not the same as of {full}")


def zai_of(text: str) -> int:
    return endf.material_from_lines(text.splitlines(keepends=True)[:4]).zai


def reachable_zais(decay_data: Path, reactions: Path, targets: list) -> set:
    """The ZAI of each nuclide that atoms can get to from the targets, with the reactions and the decays."""
    import pynis
    core, data, zai = pynis.core, pynis.data, pynis.zai
    # a flat spectrum over all the energies, so all the reactions are in the matrix
    bounds = [1e-5 * 10 ** (i / 10) for i in range(131)]  # 1e-5 eV to 1e8 eV
    spectrum = core.Spectrum(bounds, [1.0] * (len(bounds) - 1))
    mat = core.decay_mat_from_file(str(decay_data)) + core.reaction_mat_from_file(str(reactions), spectrum)
    all_zais = data.ALL_ZAIS()
    n0 = [0.0] * data.ZAI_SIZE
    for name in targets:
        n0[all_zais.index(zai.get_from_name(name))] = 1.0
    return {all_zais[i] for i in core.reachable_indices(mat, n0) if i < len(all_zais)}


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--decay-data", type=Path, default=ROOT / "data" / "jeff311.dec")
    p.add_argument("--reaction-data", type=Path, nargs="+", default=[ROOT / "data" / "jeff4.reac"],
                   help="one tape of all the reaction data, or the processed files of the targets")
    p.add_argument("--targets", nargs="*", default=TARGETS)
    p.add_argument("--output", type=Path, default=OUTPUT)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    import pynis
    target_zais = {pynis.zai.get_from_name(name) for name in args.targets}

    reactions = [t for path in args.reaction_data for t in split_materials(path) if zai_of(t) in target_zais]
    missing = target_zais - {zai_of(t) for t in reactions}
    if missing:
        raise SystemExit(f"no reaction data for {sorted(missing)} in {args.reaction_data}")
    title = "NIS test data: JEFF-4.0 1102 groups, extract"
    reaction_file = args.output / "reactions.reac"
    full_file = args.output / "reactions.full.tmp"
    full_file.write_text(endf.combine_texts(reactions, title))
    stripped = [strip_material(t, pynis.core.is_reaction_mt) for t in reactions]
    reaction_file.write_text(endf.combine_texts(stripped, title))
    check_same_matrix(full_file, reaction_file)
    full_file.unlink()

    zais = reachable_zais(args.decay_data, reaction_file, args.targets)
    decays = [t for t in split_materials(args.decay_data) if zai_of(t) in zais]
    title = "NIS test data: JEFF-3.1.1 decay data, extract"
    decay_file = args.output / "decay.dec"
    full_file = args.output / "decay.full.tmp"
    full_file.write_text(endf.combine_texts(decays, title))
    decay_file.write_text(endf.combine_texts([strip_decay_spectra(t) for t in decays], title))
    check_same_decay(full_file, decay_file)
    full_file.unlink()

    print(f"{reaction_file}: {len(reactions)} materials, {reaction_file.stat().st_size / 1e3:.0f} kB")
    print(f"{decay_file}: {len(decays)} materials ({len(zais)} nuclides can get atoms), "
          f"{decay_file.stat().st_size / 1e3:.0f} kB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
