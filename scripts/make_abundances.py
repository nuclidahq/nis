"""
Make src/nis/abundances.hpp: the natural isotopic composition of the elements and the isotope masses, from the
periodictable package (NIST data). NIS does not need periodictable, only this script does:

    uv run --no-project --with periodictable python scripts/make_abundances.py
"""

from pathlib import Path

import periodictable as pt

OUTPUT = Path(__file__).resolve().parents[1] / "src" / "nis" / "abundances.hpp"
PER_LINE = 4


def zai(z: int, a: int) -> int:
    return z*10000 + a*10


def natural_isotopes() -> dict:
    """{Z: [(ZAI, atom fraction, mass in g/mol)]} of the elements with natural isotopes"""
    elements = {}
    for element in pt.elements:
        if element.number == 0:
            continue
        isotopes = [(zai(element.number, i.isotope), i.abundance, i.mass) for i in element if i.abundance > 0]
        if isotopes:
            total = sum(abundance for _, abundance, _ in isotopes)
            elements[element.number] = [(z, abundance/total, mass) for z, abundance, mass in isotopes]
    return elements


def rows(items: list, indent: str) -> list:
    return [indent + " ".join(items[k:k + PER_LINE]) for k in range(0, len(items), PER_LINE)]


def main() -> None:
    elements = natural_isotopes()
    lines = [
        "#ifndef ABUNDANCES_HPP",
        "#define ABUNDANCES_HPP",
        "",
        "// The natural isotopic composition of the elements (atom fractions) and the isotope masses (g/mol).",
        "// From NIST, Atomic Weights and Isotopic Compositions,",
        f"// through the periodictable package ({pt.__version__}).",
        "// Made with scripts/make_abundances.py, do not change by hand.",
        "",
        "#include <map>",
        "",
        "namespace nis {",
        "    namespace data {",
        "",
        "        // Z: {ZAI: atom fraction}, the fractions of an element sum to 1",
        "        inline const std::map<int, std::map<int, double>> NATURAL_ABUNDANCES = {",
    ]
    for z, isotopes in elements.items():
        fractions = [f"{{{nuclide}, {fraction:.6g}}}," for nuclide, fraction, _ in isotopes]
        if len(fractions) <= PER_LINE:
            lines.append(f"            {{{z}, {{{' '.join(fractions)[:-1]}}}}},")
        else:
            lines.append(f"            {{{z}, {{")
            body = rows(fractions, "                ")
            body[-1] = body[-1][:-1]
            lines += body + ["            }},"]
    masses = [f"{{{nuclide}, {mass:.10g}}}," for isotopes in elements.values() for nuclide, _, mass in isotopes]
    lines += ["        };", "",
              "        // ZAI: mass in g/mol, of the natural isotopes",
              "        inline const std::map<int, double> ISOTOPE_MASSES = {"]
    lines += rows(masses, "            ")
    lines += ["        };", "    }", "}", "", "#endif // ABUNDANCES_HPP", ""]
    OUTPUT.write_text("\n".join(lines))
    print(f"{len(masses)} isotopes of {len(elements)} elements in {OUTPUT}")


if __name__ == "__main__":
    main()
