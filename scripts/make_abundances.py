"""
Make src/nis/abundances.hpp: the natural isotopic composition of the elements and the isotope masses, from the
primary sources (only the Python standard library is needed):

    python scripts/make_abundances.py

The sources:

- Isotopic composition: CIAAW, "Isotopic compositions of the elements" (the latest table, www.ciaaw.org), the
  "representative isotopic composition" of each element.
- For the elements where CIAAW gives only a range (H, Li, B, C, N, O, Mg, Si, S, Cl, Ar, Br, Tl, Pb, ...): the
  representative isotopic composition of NIST, "Atomic Weights and Isotopic Compositions" (physics.nist.gov). The
  center of a CIAAW range is not a good value: for Li it gives 4.85 % Li6, but natural lithium has 7.2 % to 7.7 %.
- Isotope masses: AME2020, M. Wang et al., Chinese Phys. C 45 030003 (2021), from the IAEA (massround.mas20.txt).

The fractions of each element are normalised to a sum of 1. Natural Ta180 is the isomer Ta180m.
"""

import html
import re
import urllib.request
from pathlib import Path

OUTPUT = Path(__file__).resolve().parents[1] / "src" / "nis" / "abundances.hpp"
CIAAW_URL = "https://www.ciaaw.org/isotopic-abundances.htm"
NIST_URL = "https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=&all=all&ascii=ascii2&isotype=some"
AME_URL = "https://www-nds.iaea.org/amdc/ame2020/massround.mas20.txt"
PER_LINE = 4
# the natural isotopes that are an isomer: natural Ta180 is Ta180m (half-life above 1e15 y), not the ground state (8 h)
NATURAL_ISOMERS = {(73, 180): 1}


def fetch(url: str) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": "nis-make-abundances"})
    with urllib.request.urlopen(request, timeout=120) as response:
        return response.read().decode("utf-8", errors="replace")


def plain_text(page: str) -> str:
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", page)).replace("\xa0", " "))


def number(text: str) -> float:
    """a CIAAW or NIST value as a number: "0.335 03(36)" is 0.33503"""
    return float(re.sub(r"\(.*?\)", "", text).replace(" ", ""))


# a value of the CIAAW table: a range "[0.019, 0.078]", or a number "0.335 03(36)" or "1"
_CIAAW_VALUE = r"(\[[^\]]*\]|\d+(?:\.[\d ]*\d)?(?:\(\d+\))?)"


def ciaaw_compositions(page: str) -> tuple:
    """({Z: {A: fraction}} of the elements with single values, {Z} of the elements with a range), and the year"""
    text = plain_text(page)
    year = re.search(r"Isotopic compositions of the elements (\d{4})\s*\. Available online", text).group(1)
    start = text.index(" 1 H hydrogen ")
    table = text[start:text.index(" Z E Element A Representative", start)]       # the header is also at the end
    elements = list(re.finditer(r" (\d{1,3}) ([A-Z][a-z]?) ([a-z]+) ", " " + table))
    compositions, ranges = {}, set()
    for k, element in enumerate(elements):
        z = int(element.group(1))
        end = elements[k + 1].start() if k + 1 < len(elements) else len(table) + 1
        body = (" " + table)[element.end():end]
        isotopes = re.findall(r"(?:^| )(\d{1,3})\s+" + _CIAAW_VALUE + r"(?= |$)", body)
        if not isotopes:
            continue        # no stable isotope ("[209] -")
        if any(value.startswith("[") for _, value in isotopes):
            ranges.add(z)
        else:
            compositions[z] = {int(a): number(value) for a, value in isotopes}
    return compositions, ranges, year


def nist_compositions(page: str) -> dict:
    """{Z: {A: fraction}} of the representative isotopic compositions of NIST"""
    compositions = {}
    for entry in html.unescape(re.sub(r"<[^>]+>", "", page)).split("Atomic Number = ")[1:]:
        fields = dict(line.split(" = ", 1) for line in entry.splitlines()[1:] if " = " in line)
        z, value = int(entry.split()[0]), fields.get("Isotopic Composition", "").strip()
        if value:
            compositions.setdefault(z, {})[int(fields["Mass Number"])] = number(value)
    return compositions


def ame2020_masses(text: str) -> dict:
    """{(Z, A): atomic mass in u} of AME2020 (massround.mas20.txt), only the values that are not estimates (#)"""
    lines = text.splitlines()
    start = next(k for k, line in enumerate(lines) if "micro-u" in line) + 1
    masses, mass_number = {}, None
    for line in lines[start:]:
        line = line.rstrip("\r")
        z, a_text = int(line[9:14]), line[14:19].strip()
        mass_number = int(a_text) if a_text else mass_number       # a blank A is the A of the line before
        found = re.search(r"(\d{1,3}) (\d+(?:\.\d+)?)(#?)\s+[\d.]+#?\s*$", line)
        if found and not found.group(3):
            masses[(z, mass_number)] = int(found.group(1)) + float(found.group(2))*1e-6
    return masses


def zai(z: int, a: int) -> int:
    return z*10000 + a*10 + NATURAL_ISOMERS.get((z, a), 0)


def rows(items: list, indent: str) -> list:
    return [indent + " ".join(items[k:k + PER_LINE]) for k in range(0, len(items), PER_LINE)]


def header(compositions: dict, masses: dict, year: str) -> list:
    lines = [
        "#ifndef ABUNDANCES_HPP",
        "#define ABUNDANCES_HPP",
        "",
        "// The natural isotopic composition of the elements (atom fractions) and the isotope masses (g/mol).",
        f"// Compositions: CIAAW, Isotopic compositions of the elements {year} (www.ciaaw.org); NIST (Atomic Weights",
        "// and Isotopic Compositions) for the elements where CIAAW gives only a range. Masses: AME2020.",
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
    for z, isotopes in compositions.items():
        total = sum(isotopes.values())
        fractions = [f"{{{zai(z, a)}, {fraction/total:.6g}}}," for a, fraction in isotopes.items()]
        if len(fractions) <= PER_LINE:
            lines.append(f"            {{{z}, {{{' '.join(fractions)[:-1]}}}}},")
        else:
            body = rows(fractions, "                ")
            body[-1] = body[-1][:-1]
            lines += [f"            {{{z}, {{"] + body + ["            }},"]
    entries = [f"{{{zai(z, a)}, {masses[(z, a)]!r}}}," for z, isotopes in compositions.items() for a in isotopes]
    lines += ["        };", "",
              "        // ZAI: mass in g/mol, of the natural isotopes (AME2020)",
              "        inline const std::map<int, double> ISOTOPE_MASSES = {"]
    lines += rows(entries, "            ")
    lines += ["        };", "    }", "}", "", "#endif // ABUNDANCES_HPP", ""]
    return lines


def main() -> None:
    ciaaw, ranges, year = ciaaw_compositions(fetch(CIAAW_URL))
    nist = nist_compositions(fetch(NIST_URL))
    masses = ame2020_masses(fetch(AME_URL))
    missing = sorted(z for z in ranges if z not in nist)
    if missing:
        raise SystemExit(f"no NIST composition for the CIAAW ranges of Z = {missing}")
    compositions = {z: dict(sorted((ciaaw.get(z) or nist[z]).items())) for z in sorted(set(ciaaw) | ranges)}
    OUTPUT.write_text("\n".join(header(compositions, masses, year)))
    count = sum(len(isotopes) for isotopes in compositions.values())
    print(f"{count} isotopes of {len(compositions)} elements in {OUTPUT}: CIAAW {year} for {len(ciaaw)} elements, "
          f"NIST for {len(ranges)} ({', '.join(str(z) for z in sorted(ranges))})")


if __name__ == "__main__":
    main()
