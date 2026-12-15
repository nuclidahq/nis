"""
The settings of each step: the inputs of the UKAEA processing for FISPACT-II (from the dpp prototype), written
as rustjoy calls. NJOY is a rustjoy pipeline, and each PREPRO code is a call of rustjoy.prustpro (the Rust port of
PREPRO 2026): the tapes stay in memory, and no step reads or writes a file.

They give the same tapes, byte for byte, as the UKAEA decks run with the PREPRO programs, with one change: the
NJOY pipeline has no MODER steps (they only wrote ASCII copies of the RECONR and UNRESR tapes, that nothing reads).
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
# all the materials (MAT 1 to 9999) for RECENT and SIGMA1, and all the MAT/MF/MT of a tape for LINEAR and GROUPIE
ALL_MATERIALS = [(1, 9999)]
ALL_SECTIONS = [(0, 0, 0, 9999, 99, 999)]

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


def njoy(mat: int, temperature: float = DEFAULT_TEMPERATURE):
    """
    The NJOY step, as a rustjoy pipeline: an Evaluation (the ENDF file) in, the PENDF out (reconstructed,
    broadened, with the heating, the damage and the gas production). The same as the UKAEA deck:
    RECONR, BROADR, UNRESR, HEATR (2 times), GASPR. It gives the same PENDF tape, byte for byte.
    """
    from rustjoy import Broaden, GasProduction, Heating, Reconstruct, Unresolved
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


# ---- PREPRO: each function takes a rustjoy Tape (or several) and gives a new Tape

def linear(tape):
    """Linear interpolation of all the cross sections (tolerance 0.01%)."""
    from rustjoy.prustpro import linear
    return linear(tape, tolerance=1.0e-4, minimum_cross_section=MINIMUM_CROSS_SECTION, ranges=ALL_SECTIONS)


def recent(tape):
    """The cross sections from the resonance parameters."""
    from rustjoy.prustpro import recent
    return recent(tape, tolerance_table=TOLERANCES, minimum_cross_section=MINIMUM_CROSS_SECTION,
                  ranges=ALL_MATERIALS)


def sigma1(tape, temperature: float = DEFAULT_TEMPERATURE):
    """Doppler broadening to the temperature (K)."""
    from rustjoy.prustpro import sigma1
    return sigma1(tape, temperature=temperature, tolerance_table=TOLERANCES,
                  minimum_cross_section=MINIMUM_CROSS_SECTION, make_non_negative=True, broaden_unresolved=False,
                  ranges=ALL_MATERIALS)


def isomer_production(tape):
    """
    SIXPAK, then LINEAR (tolerance 1%): the production of the isomers (MF9) from the MF6 data, or None if the tape
    has none.
    """
    from rustjoy.prustpro import linearize_mf9
    return linearize_mf9(tape, tolerance=1.0e-2, minimum_cross_section=MINIMUM_CROSS_SECTION)


def merger(tapes: list, requests: list):
    """The sections of the requests from the tapes, in MAT/MF/MT order."""
    from rustjoy.prustpro import merger
    return merger(tapes, label="", tape_number=0, requests=requests)


def activate(tape):
    """The activation cross sections (MF10) from MF3 and the multiplicities of MF9."""
    from rustjoy.prustpro import activate
    return activate(tape)


def fixup(tape):
    """Checks and corrections: the same as the FIXUP flags 10001100110001."""
    from rustjoy.prustpro import fixup
    return fixup(tape, delete_mode=0, reconstruct_mode=1, make_non_negative=True, delete_out_of_order=False,
                 delete_duplicates=False, check_order=True, check_legal_mf_mt=True, create_missing=False,
                 insert_points=False, uniform_grid=False, delete_zero_sections=True)


def dictin(tape):
    """The section list (MF1/MT451) made again."""
    from rustjoy.prustpro import dictin
    return dictin(tape)


def group_bounds() -> list:
    """The 1103 bounds (eV) of the UKAEA 1102 groups."""
    return [float(v) for v in GROUPS_FILE.read_text().split()]


def groupie(tape):
    """The 1102 group averages (1/E weight, no multi-band parameters)."""
    from rustjoy.prustpro import groupie
    return groupie(tape, group_bounds=group_bounds(), band_method=0, weight_spectrum=-1, tolerance=1.0e-3,
                   sigma0_option=0, extend_low=True, output_options=(1, 1, 1, 1, 1),
                   library_id="Groupie UKAEA-1102 groups", ranges=[(1, 1, 1, 9999, 99, 999)])["tape"]
