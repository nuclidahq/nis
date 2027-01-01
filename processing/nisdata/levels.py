"""
A correction of the group cross sections: (n,p), (n,d), (n,t), (n,h) and (n,alpha) are not less than the sum of their
levels.

A library gives a reaction as MT=103 to 107, and the part of each level of the product as MT=600 to 849. In some files,
the resonances are only in the levels: PREPRO RECENT then adds them to the levels but not to the reaction. In JEFF-4.0,
(n,p) of Cl35 was 1e-20 b for thermal neutrons in place of 0.4 b, and (n,alpha) of O16 was 0 below 6 MeV.

The data of github.com/nuclidahq/datasets has the same correction (complete_sums). That also corrects the total and
(n,n'), which NIS does not read.
"""

from .endf import endf_float
from .mt5 import _number

# {the reaction: its levels}
LEVELS = {103 + k: range(600 + 50 * k, 650 + 50 * k) for k in range(5)}

# smaller differences are the rounding of the library: in barns, and relative to the sum of the levels
MINIMUM_DIFFERENCE, RELATIVE_DIFFERENCE = 1.0e-3, 5.0e-3


def _fields(lines: list) -> list:
    return [line[k:k + 11] for line in lines for k in range(0, 66, 11)]


def _table(lines: list) -> tuple:
    """(the energies as text, the values) of a section of MF3: one histogram, and the last value has no group"""
    ranges, points = int(lines[1][44:55]), int(lines[1][55:66])
    if ranges != 1 or int(lines[2][11:22]) != 1:
        raise ValueError(f"MT={int(lines[0][72:75])} is not a histogram")
    fields = _fields(lines[3:])[:2 * points]
    return fields[0::2], [endf_float(v) for v in fields[1::2]]


def _section(old: list, bounds: list, values: list) -> list:
    """the section with the values of all the groups, from the first to the last that is not zero"""
    used = [k for k, v in enumerate(values) if v]
    first, end = used[0], used[-1] + 1
    if first == 0:
        end = len(values)       # as GROUPIE: a reaction with no threshold has all the groups
    points = [field for k in range(first, end) for field in (bounds[k], _number(values[k]))]
    points += [bounds[end], _number(0.0)]
    count = end - first + 1
    rows = [old[0][:66], f"{old[1][:55]}{count:11d}", f"{count:11d}{1:11d}",
            *("".join(points[k:k + 6]) for k in range(0, len(points), 6))]
    return [f"{row:66s}{old[0][66:75]}{k % 100000:5d}\n" for k, row in enumerate(rows, 1)]


def complete_reactions(text: str) -> tuple:
    """
    (the text, the changed MT) of the group cross sections of one nuclide: a reaction that is less than the sum of its
    levels gets the sum, in the groups where it is less. The text does not change if all the reactions are correct.
    """
    lines = text.splitlines(keepends=True)
    places = {}     # {MT: [first line, end]} of MF3
    for i, line in enumerate(lines):
        if line[70:72] == " 3" and line[72:75] != "  0":
            places.setdefault(int(line[72:75]), [i, i])[1] = i + 1
    if not any(mt in places and any(level in places for level in levels) for mt, levels in LEVELS.items()):
        return text, []

    def section(mt: int) -> list:
        return lines[places[mt][0]:places[mt][1]]

    # the total has all the groups
    bounds = _table(section(1))[0]
    place = {energy: k for k, energy in enumerate(bounds)}

    def values(mt: int) -> list:
        energies, found = _table(section(mt))
        first = place.get(energies[0])
        if first is None or energies != bounds[first:first + len(energies)]:
            raise ValueError(f"MT={mt} does not have the groups of the total")
        result = [0.0] * (len(bounds) - 1)
        result[first:first + len(found) - 1] = found[:-1]
        return result

    changed = {}
    for mt, levels in LEVELS.items():
        parts = [values(level) for level in levels if level in places]
        if mt not in places or not parts:
            continue
        reaction, wanted = values(mt), [sum(group) for group in zip(*parts)]
        if any(w - v > max(MINIMUM_DIFFERENCE, RELATIVE_DIFFERENCE * w) for v, w in zip(reaction, wanted)):
            changed[mt] = _section(section(mt), bounds, [max(v, w) for v, w in zip(reaction, wanted)])
    if not changed:
        return text, []

    # the index of the material (MF1/MT451) has the number of lines of each section
    for i, line in enumerate(lines):
        if line[70:75] == " 1451" and not line[:22].strip() and line[22:33].strip() == "3" \
                and line[33:44].strip().isdecimal() and int(line[33:44]) in changed:
            lines[i] = f"{line[:44]}{len(changed[int(line[33:44])]):11d}{line[55:]}"
    for mt in sorted(changed, reverse=True):
        lines[places[mt][0]:places[mt][1]] = changed[mt]
    return "".join(lines), sorted(changed)
