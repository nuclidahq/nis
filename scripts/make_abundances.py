"""
Make src/python/nispy/_abundances.py: the natural isotopic composition of the elements and the isotope masses,
from the periodictable package (NIST data). nispy does not need periodictable, only this script does:

    uv run --no-project --with periodictable python scripts/make_abundances.py
"""

from pathlib import Path

import periodictable as pt

OUTPUT = Path(__file__).resolve().parents[1] / "src" / "python" / "nispy" / "_abundances.py"


def main() -> None:
    lines = ['"""',
             "The natural isotopic composition of the elements (atom fractions) and the isotope masses (g/mol).",
             "",
             f"From NIST, Atomic Weights and Isotopic Compositions, through the periodictable package ({pt.__version__}).",
             "Made with scripts/make_abundances.py, do not change by hand.",
             '"""', "", "# element: {nuclide: atom fraction}, the fractions of an element sum to 1",
             "ABUNDANCES = {"]
    masses = {}
    for element in pt.elements:
        if element.number == 0:
            continue
        isotopes = [(f"{element.symbol}{i.isotope}", i.abundance, i.mass) for i in element if i.abundance > 0]
        if not isotopes:
            continue
        total = sum(a for _, a, _ in isotopes)
        body = ", ".join(f'"{name}": {a/total:.6g}' for name, a, _ in isotopes)
        lines.append(f'    "{element.symbol}": {{{body}}},')
        for name, _, mass in isotopes:
            masses[name] = mass
    lines += ["}", "", "# nuclide: mass in g/mol", "ISOTOPE_MASSES = {"]
    items = list(masses.items())
    for k in range(0, len(items), 5):
        lines.append("    " + " ".join(f'"{name}": {mass:.10g},' for name, mass in items[k:k + 5]))
    lines += ["}", ""]
    OUTPUT.write_text("\n".join(lines))
    elements = sum(1 for line in lines if line.startswith("    ") and ": {" in line)
    print(f"{len(items)} isotopes of {elements} elements in {OUTPUT}")


if __name__ == "__main__":
    main()
