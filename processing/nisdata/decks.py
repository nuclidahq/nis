"""
The NJOY step and the inputs of each PREPRO code. They are the inputs of the UKAEA processing for FISPACT-II
(from the dpp prototype). The NJOY step is a rustjoy pipeline (no deck and no tapes on disk); it gives the same
PENDF tape as the UKAEA deck, without the two MODER steps that only wrote ASCII copies of the RECONR and UNRESR
tapes (nothing reads them). For PREPRO, only the file names are changed, so that all the steps of one nuclide can
run in one folder.

The PREPRO inputs are fixed format: do not change the spaces.
"""

from pathlib import Path

GROUPS_FILE = Path(__file__).with_name("ukaea1102.txt")
# the number of groups (the file has the 1103 bounds)
NGROUPS = 1102

DEFAULT_TEMPERATURE = 293.6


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


def linear(source: str, output: str, tolerance: str) -> str:
    return f"""          0          0 1.0000d-10          1
{source}
{output}
     0 0  0  999999999
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.00000-00 {tolerance}
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
"""


def recent(source: str, output: str) -> str:
    return f"""          0 1.00000-10          1          1          1          1
{source}
{output}
          1       9999
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.00000-00 1.00000-04
 1.00000+00 1.00000-04
 2.00000+00 1.00000-03
 2.00000+08 1.00000-03
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
"""


def sigma1(source: str, output: str, temperature: float = DEFAULT_TEMPERATURE) -> str:
    return f"""          0          0 {temperature:<11}1.00000-10          1          0
{source}
{output}
          1       9999
                       (BLANK CARD TERMINATES MAT RANGE REQUESTS)
 0.00000+ 0 1.00000-04
 1.00000+ 0 1.00000-04
 2.00000+ 0 1.00000-03
 2.00000+ 8 1.00000-03
                       (BLANK CARD TERMINATES FILE 3 ERROR LAW)
"""


def sixpak(source: str) -> str:
    """Writes ENDFB.MF3, ENDFB.MF4, ENDFB.MF5, ENDFB.MF9, ... (the files that the data has)."""
    # request range (I6,2X,I3,I6,2X,I3): MAT 1 MT 1 to MAT 9999 MT 999. The columns matter: a line
    # that is not aligned selects nothing, and SIXPAK then writes an empty MF9.
    return f"""{source}
     1    1  9999  999
"""


def merger(output: str, sources: list, requests: list) -> str:
    files = "\n".join(sources)
    lines = "\n".join(requests)
    return f"""{output}
                                                                     0 0
{files}
END
{lines}
                        (blank line terminate request list)
"""


def activate(source: str, output: str) -> str:
    return f"""{source}
{output}
"""


def fixup(source: str, output: str) -> str:
    return f"""10001100110001
{source}
{output}

"""


def dictin(source: str, output: str) -> str:
    return f"""{source}
{output}
"""


def groupie(source: str, output: str) -> str:
    bounds = GROUPS_FILE.read_text().rstrip("\n")
    return f"""         0       {NGROUPS}         0          -1 1.00000-03           0   1
{source}
{output}
          1          1         1           1          1
Groupie UKAEA-1102 groups
     1 1  1  999999999
                    (blank line terminate request list)
{bounds}
"""


# the MERGER requests (MAT, MF and MT ranges) of each merge
MERGE_PREPRO = ["000000 1  100000099999", "000000 1  100000099999"]
MERGE_NJOY = ["     1 1  1  999999220", "     1 1222  999999999"]
MERGE_BOTH = ["000000 1  100000099999", "000000 320300000003447"]
MERGE_SELECT = ["     1 1  1  9999 2999", "     1 3  1  9999 3  2", "     1 3  4  9999 3999", "     1 4  1  999999999"]
MERGE_FINAL = ["000000 1  1000000 3999", "000000 8  1000000 8999", "00000010  100000010999",
               "00000033  100000033999", "00000040  100000040999"]
