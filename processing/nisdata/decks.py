"""
The processing of one nuclide as one rustjoy recipe: the inputs of the UKAEA processing for FISPACT-II (from the
dpp prototype), written with rustjoy.operations (rustjoy is the Rust port of NJOY2016 and of PREPRO 2026). NJOY
and PREPRO are operations of the same recipe: the tapes stay in memory, no operation reads or writes a file, and
the PREPRO and the NJOY branch run at the same time.

    branch 1 (PREPRO):  LINEAR | RECENT | SIGMA1 | (keep & SIXPAK + LINEAR of MF9) | MERGER | ACTIVATE | MT5
    branch 2 (NJOY):    RECONR | BROADR | UNRESR | HEATR | HEATR | GASPR | MERGER (select)
    then:               MERGER (both branches) | MERGER (select) | MERGER (select) | FIXUP | DICTIN | GROUPIE

They give the same tapes, byte for byte, as the UKAEA decks run with the PREPRO programs, with one change: the
NJOY branch has no MODER steps (they only wrote ASCII copies of the RECONR and UNRESR tapes, that nothing reads).
"""

from pathlib import Path

GROUPS_FILE = Path(__file__).with_name("ukaea1102.txt")
# the number of groups (the file has the 1103 bounds)
NGROUPS = 1102

DEFAULT_TEMPERATURE = 293.6

# the smallest cross section that LINEAR, RECENT and SIGMA1 keep (b)
MINIMUM_CROSS_SECTION = 1.0e-10
# the tolerance of RECENT and SIGMA1: (energy in eV, tolerance), 0.01% below 1 eV, 0.1% above 2 eV
TOLERANCES = [(0.0, 1.0e-4), (1.0, 1.0e-4), (2.0, 1.0e-3), (2.0e8, 1.0e-3)]
# the label and the tape number of each MERGER tape (as the UKAEA decks)
TAPE = {"label": "", "tape_number": 0}

# the requests of each MERGER: ranges (MAT, MF, MT) to (MAT, MF, MT). MAT 0: all the materials.
# PREPRO (+ the MF9 of SIXPAK): all of it
MERGE_PREPRO = [(0, 1, 1, 0, 99, 999), (0, 1, 1, 0, 99, 999)]
# NJOY: all but MT 221 (the free gas thermal scattering)
MERGE_NJOY = [(1, 1, 1, 9999, 99, 220), (1, 1, 222, 9999, 99, 999)]
# the PREPRO data and the NJOY heating, damage and gas production (MF3, MT 203 to 447)
MERGE_BOTH = [(0, 1, 1, 0, 99, 999), (0, 3, 203, 0, 3, 447)]
# all but MF3/MT3 (the nonelastic)
MERGE_SELECT = [(1, 1, 1, 9999, 2, 999), (1, 3, 1, 9999, 3, 2), (1, 3, 4, 9999, 3, 999), (1, 4, 1, 9999, 99, 999)]
# the files that GROUPIE uses: MF1, MF2, MF3, MF8, MF10, MF33 and MF40
MERGE_FINAL = [(0, 1, 1, 0, 3, 999), (0, 8, 1, 0, 8, 999), (0, 10, 1, 0, 10, 999), (0, 33, 1, 0, 33, 999),
               (0, 40, 1, 0, 40, 999)]


def group_bounds() -> list:
    """The 1103 bounds (eV) of the UKAEA 1102 groups."""
    return [float(v) for v in GROUPS_FILE.read_text().split()]


def njoy(mat: int, temperature: float = DEFAULT_TEMPERATURE):
    """
    The NJOY branch: an Evaluation (the ENDF file) in, the PENDF out (reconstructed,
    broadened, with the heating, the damage and the gas production). The same as the UKAEA deck:
    RECONR, BROADR, UNRESR, HEATR (2 times), GASPR. It gives the same PENDF tape, byte for byte.
    """
    from rustjoy.operations import Broaden, GasProduction, Heating, Reconstruct, Unresolved
    return (Reconstruct(tolerance=0.001, label=f"pendf for material {mat}")
            | Broaden(temperatures=[temperature], tolerance=0.001)
            | Unresolved(temperatures=[temperature], sigma_zeros=[1e10])
            # MT 302, 303, 304, 318, 401, 403, 407
            | Heating(kerma=["elastic", "nonelastic", "inelastic", "fission", "disappearance", "proton", "alpha"],
                      local_photons=True, listing="checks")
            # MT 442 to 447
            | Heating(kerma=["photon", "kinematic", "damage", "elastic-damage", "inelastic-damage",
                             "disappearance-damage"], local_photons=True, listing="checks")
            | GasProduction())


def prepro_group():
    """
    The last PREPRO operations: Pointwise in, 1102-group Product out (FIXUP | DICTIN | GROUPIE,
    1/E weight, no multi-band parameters).
    """
    from rustjoy.operations import Dictin, Fixup, Groupie
    return (
        # the same as the FIXUP flags 10001100110001
        Fixup(reconstruct_mode=1, delete_out_of_order=False, delete_duplicates=False, create_missing=False)
        | Dictin()
        | Groupie(group_bounds=group_bounds(), band_method=0, weight_spectrum=-1, extend_low=True,
                  library_id="Groupie UKAEA-1102 groups", ranges=[(1, 1, 1, 9999, 99, 999)])
    )


class OperationError(RuntimeError):
    """A Python operation of the recipe failed (rustjoy does not tell which operation it was)."""


def add_mt5(data):
    """
    The products of MT=5 in MF10, made from MF3/MT5 and MF6/MT5 (see mt5.py), if the tape has no MF10/MT5. SIXPAK
    and ACTIVATE make MF10/MT5 for most files (the same products), and then this gives the tape as it is. The tape
    of ACTIVATE has the same MF3/MT5 and MF6/MT5 as the tape of SIGMA1, and the MERGER steps after it keep MF10.
    """
    from rustjoy import Pointwise
    from . import mt5
    try:
        text = data.to_bytes().decode()
        return Pointwise.from_bytes(mt5.add_residual_production_text(text, text)[0].encode())
    except Exception as e:
        raise OperationError(f"mt5 failed: {type(e).__name__}: {e}") from e


def prepro(temperature: float = DEFAULT_TEMPERATURE):
    """
    The PREPRO branch: the ENDF file (an Evaluation) in, the pointwise cross sections at the temperature, with the
    activation cross sections (MF10) out.
    """
    from rustjoy.operations import ALL, Activate, Keep, Linear, Merger, Operation, Recent, Sigma1, Sixpak
    m = MINIMUM_CROSS_SECTION
    return (Linear(tolerance=1.0e-4, minimum_cross_section=m)
            # PREPRO RECENT reads the tolerance table only with ranges
            | Recent(tolerance_table=TOLERANCES, minimum_cross_section=m, ranges=ALL)
            | Sigma1(temperature=temperature, tolerance_table=TOLERANCES, minimum_cross_section=m)
            # the isomer production (MF9) from the MF6 data (SIXPAK, then LINEAR at 1%), None if there is no MF6
            | (Keep() & Sixpak(tolerance=1.0e-2, minimum_cross_section=m))
            | Merger(MERGE_PREPRO, **TAPE)
            | Activate()
            | Operation(add_mt5, name="mt5"))


def recipe(mat: int, temperature: float = DEFAULT_TEMPERATURE):
    """All the processing of one nuclide: the ENDF file (an Evaluation) in, the 1102 group cross sections out."""
    from rustjoy.operations import Merger, Select
    return ((prepro(temperature) & (njoy(mat, temperature) | Select(MERGE_NJOY, **TAPE)))
            | Merger(MERGE_BOTH, **TAPE)
            | Select(MERGE_SELECT, **TAPE)
            | Select(MERGE_FINAL, **TAPE)
            | prepro_group())


# The label of each operation of recipe(), in the order of recipe().paths: for the progress, the time of each step,
# the log and the tapes of --keep. The MERGER labels are the same as in the UKAEA processing.
LABELS = ("linear", "recent", "sigma1", "keep", "sixpak", "merger 0", "activate", "mt5",
          "reconr", "broadr", "unresr", "heatr 1", "heatr 2", "gaspr", "merger 1",
          "merger 2", "merger 3", "merger 4", "fixup", "dictin", "groupie")
# the paths of the NJOY branch start with this
NJOY_BRANCH = "branch 2 /"
