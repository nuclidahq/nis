"""
The tables of the cases that do not agree, with the most probable cause of each (the text is written here, by hand,
from the diagnosis of report/tools/diagnose_fns.py, show_fns.py and the EXFOR and IRDFF-II results).

    uv run python report/tools/causes.py

Writes report/build/tables/fns-causes.tex and irdff2-causes.tex. It stops with an error if a case that does not
agree has no text, or a text is for a case that agrees.
"""
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "report" / "tools"))
from analysis import tex, u_cell  # noqa: E402

BUILD = ROOT / "report" / "build"
REF = "NIS (JEFF-4.0)"

# the classes of cause (see the introduction of the report)
XS, ISO, MISSING, DECAY, SLOW, NORM, EXP, OPEN = ("Data (XS)", "Data (isomer)", "Data (missing)", "Data (decay)",
                                                  "Spectrum", "Experiment (norm.)", "Experiment", "Not resolved")

FNS = {
    "Al/1996exp_7hour": (EXP, r"\nuc{Na}{24} (Al27(n,$\alpha$)) gives the heat to 13\,d: \CE{} 0.56 with all runs, but "
                         r"EXFOR Al27(n,$\alpha$) is 1.00 and the 3 Al 5\,min cases are 0.96--1.07. The 2 last points "
                         r"(24--50\,d) have almost no calculated heat: heat from impurities that are not in the sample. "
                         r"These 2 points make the case \CE{} 0.06."),
    "Au/2000exp_5min": (ISO, r"\nuc{Au}{196m2} (9.6\,h): the JEFF-4.0 file of \nuc{Au}{197} has no isomer data for (n,2n) "
                        r"(no MF6, MF9 or MF10 for MT16), so it makes none. TENDL-2025 makes 12\,mb, TENDL-2017 113\,mb; "
                        r"the \CE{} follows (0.63, 0.78, 1.29). The total (n,2n) agrees with EXFOR (1.01)."),
    "Ba/1996exp_5min": (EXP, r"Ba 2000 gives 1.02 (JEFF-4.0); the 1996 case is 0.42 of it with every run, much more than "
                        r"the usual 1996/2000 ratio (0.90)."),
    "Bi/1996exp_5min": (EXP, r"Very small heat ($\sE$ 22--140\,\%). \nuc{Tl}{206} from Bi209(n,$\alpha$): EXFOR 1.07, "
                        r"FNS 1.8. TENDL-2017 gives 3.8 with NIS and FISPACT-II alike."),
    "Bi/1996exp_7hour": (EXP, r"$\sE$ of 100--650\,\%: the case cannot test the codes."),
    "Bi/2000exp_5min": (EXP, r"As Bi 1996: \nuc{Tl}{206} \CE{} 1.8 ($\sE$ 21\,\%), \nuc{Pb}{209} with $\sE$ 650\,\%."),
    "Ca/1996exp_5min": (XS, r"\nuc{K}{44} (92\,\% of the heat) from Ca44(n,p): JEFF-4.0 (from TENDL-2023) is 2.2 times "
                        r"EXFOR; TENDL-2025 agrees with EXFOR (1.01) and gives 0.66 (1996 normalisation)."),
    "Ca/2000exp_5min": (XS, r"As Ca 1996; TENDL-2025 and TENDL-2017 give 0.92--0.94 and agree."),
    "Cd/2000exp_5min": (XS, r"\nuc{Cd}{111m} from Cd112(n,2n) and Cd111(n,n'): 7--12\,\% high in JEFF-4.0 and TENDL-2025 "
                        r"(EXFOR), plus the 2000 normalisation (about +5\,\%)."),
    "Ce/2000exp_5min": (OPEN, r"\nuc{Ce}{139m} (95\,\% of the heat) from Ce140(n,2n): EXFOR (51 sets) gives 1.00, but FNS "
                        r"gives 1.18--1.35 with every run and code. Not the code; the FNS value and the EXFOR data do "
                        r"not agree."),
    "Cl/2000exp_5min": (ISO, r"JEFF-4.0 Cl35 gives (n,2n) only to the ground state (LIP=0 in MF6): no \nuc{Cl}{34m} (32\,min), "
                        r"and after 40\,min \CE{} is 0.07. \nuc{S}{37} from Cl37(n,$\alpha$) is also 18\,\% low (EXFOR "
                        r"0.82). TENDL-2025 has \nuc{Cl}{34m} (0.64), TENDL-2017 more (1.11 with NIS and FISPACT-II)."),
    "Co/1996exp_5min": (NORM, r"\nuc{Mn}{56} from Co59(n,$\alpha$): EXFOR 0.97, FNS 0.90; TENDL gives 0.97--1.00. The 1996 "
                        r"runs are about 10\,\% lower than the 2000 runs (Co 2000: 0.97)."),
    "Cr/1996exp_5min": (EXP, r"\nuc{V}{52} \CE{} 0.89 (EXFOR 0.99; 1996 normalisation). The 2 last points (\nuc{Cr}{49}) "
                        r"are 0.3--0.4 with every run. Cr 2000 agrees (1.04). TENDL-2025 agrees (0.91) only because its "
                        r"Cr52(n,p) is 28\,\% high."),
    "Cr/1996exp_7hour": (EXP, r"\nuc{Cr}{51} (27.7\,d) from Cr52(n,2n): \CE{} 0.65--0.71 with every run, but EXFOR is 1.09. "
                         r"\nuc{Cr}{51} gives little heat per decay (36\,keV); other 7\,h cases are 0.91--0.94."),
    "Cs/2000exp_5min": (XS, r"\nuc{Cs}{132} from Cs133(n,2n) (89\,\% of the heat): \CE{} 1.35 with JEFF-4.0 and TENDL-2025, "
                        r"1.11 with TENDL-2017 (NIS and FISPACT-II). EXFOR 1.07 ($\sE$ 14\,\%)."),
    "Dy/2000exp_5min": (SLOW, r"\nuc{Dy}{165} from Dy164(n,$\gamma$) (2700\,b thermal): \CE{} 3.4 with every run. Capture "
                        r"of slow neutrons: the spectrum below 1\,keV and the self-shielding of the foil."),
    "Er/2000exp_5min": (EXP, r"\CE{} goes from 0.47 (\nuc{N}{16}) to 4.7 (\nuc{Er}{165}, $\sE$ 37\,\%) with every run, while "
                        r"EXFOR Er166(n,2n) is 0.99."),
    "Eu/2000exp_5min": (SLOW, r"\nuc{Eu}{152m} from Eu151(n,$\gamma$) (54\,\%) and Eu153(n,2n) (EXFOR 0.93): capture of "
                        r"slow neutrons in a strong absorber."),
    "Hf/2000exp_5min": (ISO, r"Isomers of JEFF-4.0 and TENDL-2025: Hf180 to \nuc{Hf}{179m} 0.40 of EXFOR, to \nuc{Hf}{180m} "
                        r"2.4 times EXFOR. TENDL-2017 gives 0.96 (NIS) and 0.92 (FISPACT-II)."),
    "I/2000exp_5min": (SLOW, r"\nuc{I}{128} from I127(n,$\gamma$): \CE{} 1.83--1.89 with every run. Capture of slow neutrons."),
    "In/2000exp_5min": (SLOW, r"\nuc{In}{116m} from In115(n,$\gamma$) (1.46\,eV resonance, 30\,kb): \CE{} 2.6 (JEFF-4.0) "
                        r"and 2.2 (TENDL-2025): slow neutrons and self-shielding. TENDL-2017 gives 29 with NIS and "
                        r"FISPACT-II alike: its In115 to \nuc{In}{116m} is 1.3\,b at 14\,MeV (other libraries: 0.4--1\,mb)."),
    "Inc600/1996exp_5min": (NORM, r"\nuc{V}{52} and \nuc{Mn}{56} (EXFOR 0.99 and 1.00): \CE{} 0.84 with JEFF-4.0, TENDL-2017 "
                            r"and FISPACT-II. Inconel 2000 is 0.93; 1996 normalisation."),
    "Ir/2000exp_5min": (OPEN, r"\nuc{Ir}{192m} (75\,\% from Ir193(n,2n); EXFOR has only all states, 1.01) gives 1.18, and "
                         r"\nuc{Os}{190m} from the EC decay of \nuc{Ir}{190m2} (Ir191(n,2n)\nuc{Ir}{190m2}: EXFOR 1.04, "
                         r"37 points) gives 1.23. After the 2000 normalisation (about +5\,\%), 10--15\,\% is not "
                         r"explained; ENDF/B-VIII.0 decay data give the same (1.19). TENDL-2017 has no "
                         r"\nuc{Ir}{190m2} production (0\,mb), so NIS and FISPACT-II give 0.58--0.59."),
    "K/1996exp_5min": (XS, r"\nuc{K}{38} from K39(n,2n): JEFF-4.0 (TENDL-2023) is 1.62 times EXFOR, FNS 1.17. TENDL-2025 "
                       r"agrees with EXFOR (1.03) but gives FNS 0.81: FNS and EXFOR differ by 0.72--0.79 for "
                       r"\nuc{K}{38} with both libraries."),
    "K/2000exp_5min": (XS, r"As K 1996."),
    "La/2000exp_5min": (EXP, r"$\sE$ of 55--70\,\% for most points; \nuc{Ba}{139} from La139(n,p) (EXFOR 1.18)."),
    "Lu/2000exp_5min": (SLOW, r"\nuc{Lu}{176m} from Lu175(n,$\gamma$): capture of slow neutrons ($\sE$ 24\,\%)."),
    "Mn/2000exp_5min": (NORM, r"\nuc{V}{52} from Mn55(n,$\alpha$) (EXFOR 1.01): FNS 1.20; the 2000 runs are about 5\,\% high. "
                        r"TENDL-2025 gives 1.35 (its Mn55(n,$\alpha$) is 1.32 times EXFOR)."),
    "Mo/1996exp_5min": (XS, r"\nuc{Mo}{91} and \nuc{Mo}{91m} from Mo92(n,2n): 0.79 (JEFF-4.0 and TENDL-2025, the same "
                        r"evaluation), 0.90 with TENDL-2017 (NIS and FISPACT-II). EXFOR (JEFF-4.0): total 1.11, "
                        r"\nuc{Mo}{91m} 0.85, \nuc{Mo}{91g} 1.02."),
    "Mo/2000exp_5min": (XS, r"As Mo 1996: 0.87 with JEFF-4.0, 0.98 with TENDL-2017."),
    "Na/1996exp_5min": (EXP, r"Na 2000 gives 0.88; the 1996 points after 10\,min are 0.21 with every run (\nuc{Na}{24}, "
                        r"$\sE$ 22\,\%)."),
    "Nb/1996exp_5min": (EXP, r"\nuc{Nb}{92m} (EXFOR 1.00): FNS 1.07--1.25 in 1996 but 0.96 in 2000, with every run. The "
                        r"only material with 1996 higher than 2000."),
    "Nd/2000exp_5min": (EXP, r"\nuc{Nd}{149} from Nd150(n,2n) (EXFOR 1.01) and \nuc{Nd}{141m}: FNS 1.3--1.7 with every run."),
    "Ni/2000exp_5min": (XS, r"\nuc{Co}{62} from Ni62(n,p): JEFF-4.0 is 1.7 times EXFOR (ground state) and 4.4 times "
                        r"(isomer). TENDL-2017 gives 1.07."),
    "Os/2000exp_5min": (ISO, r"\nuc{Os}{190m} from Os190(n,n'): FNS 1.50 with JEFF-4.0 and TENDL-2025 (9.7\,mb at 14\,MeV, "
                        r"EXFOR 0.80); TENDL-2017 has no \nuc{Os}{190m} production, so NIS and FISPACT-II give 0.55. "
                        r"Os190(n,n') has a low threshold, so the neutrons below 14\,MeV also make \nuc{Os}{190m}, and "
                        r"EXFOR does not test them: the isomer cross section below 14\,MeV is the most probable cause."),
    "Pb/1996exp_5min": (XS, r"\nuc{Tl}{208} and \nuc{Tl}{206}: Pb208(n,p) of JEFF-4.0 and TENDL-2025 is 0.31 of EXFOR. "
                        r"TENDL-2017 gives 0.85 (and 1.00 for Pb 2000)."),
    "Pb/1996exp_7hour": (EXP, r"\nuc{Pb}{203} from Pb204(n,2n) (EXFOR 1.04): \CE{} 0.73--0.77 with every run. One point at "
                         r"50\,d has \CE{} 0.05 ($\sE$ 53\,\%)."),
    "Pb/2000exp_5min": (XS, r"As Pb 1996: Pb208(n,p)\nuc{Tl}{208} of JEFF-4.0 and TENDL-2025 much too small; TENDL-2017 1.00."),
    "Pr/2000exp_5min": (EXP, r"\nuc{Pr}{140} from Pr141(n,2n) gives 99\,\% of the heat: \CE{} 1.50 with every run and code, "
                        r"EXFOR 1.04 (44 sets)."),
    "Pt/2000exp_5min": (XS, r"\nuc{Pt}{197m} from Pt198(n,2n): JEFF-4.0 is 1.22 times EXFOR; FNS with TENDL-2017: 1.19."),
    "Rh/2000exp_5min": (SLOW, r"\nuc{Rh}{104} from Rh103(n,$\gamma$) and \nuc{Rh}{103m} from Rh103(n,n') (threshold "
                        r"40\,keV; EXFOR at 14\,MeV 1.02): \CE{} 3.2--3.3 with every run. Slow neutrons in the spectrum."),
    "Ru/2000exp_5min": (XS, r"\nuc{Tc}{102m} from Ru102(n,p): JEFF-4.0 is 1.43 times EXFOR; TENDL-2025 (0.92) and "
                        r"TENDL-2017 (1.01) agree."),
    "S/1996exp_5min": (XS, r"\nuc{Si}{31} from S34(n,$\alpha$): JEFF-4.0 and TENDL-2025 are 0.64 of EXFOR (FNS with TENDL-2017: 0.70); "
                       r"S 2000 is 0.90; plus the 1996 normalisation."),
    "Sb/2000exp_5min": (EXP, r"\nuc{Sb}{120} from Sb121(n,2n) (EXFOR 0.98) gives 90\,\% of the heat: \CE{} 1.21--1.24 with "
                        r"every run and code."),
    "Sc/2000exp_5min": (XS, r"\nuc{Sc}{44} and \nuc{Sc}{44m} from Sc45(n,2n): JEFF-4.0 is 0.74 of EXFOR; TENDL-2025 and "
                        r"TENDL-2017 give 0.94 and agree."),
    "Sn/2000exp_5min": (DECAY, r"\nuc{Sn}{111} and \nuc{Sn}{123m} give the heat after 5\,min. \nuc{Sn}{111} has placeholder "
                        r"decay energies ($\bar E_\beta = \bar E_\gamma = Q/3$) in JEFF-4.0, JEFF-3.1.1 and ENDF/B-VIII.0. "
                        r"With the same TENDL-2017 cross sections, NIS gives 1.34 and FISPACT-II (its own decay data) 1.12."),
    "Ta/1996exp_5min": (EXP, r"\nuc{Ta}{180} from Ta181(n,2n) (EXFOR 0.96): 1.28--1.39 in 1996, 0.89--0.97 in 2000, with "
                        r"every run."),
    "Ta/1996exp_7hour": (SLOW, r"\nuc{Ta}{182} from Ta181(n,$\gamma$) (7\,d--400\,d): \CE{} 0.47 with every run; "
                         r"\nuc{Ta}{180} 1.37."),
    "Ti/1996exp_5min": (NORM, r"\nuc{Sc}{48} and \nuc{Sc}{50} (EXFOR 0.96--1.01): \CE{} 0.89--0.91 with every run. Ti 2000 "
                        r"is 1.01."),
    "Tl/2000exp_5min": (XS, r"\nuc{Tl}{202} from Tl203(n,2n): JEFF-4.0 is 1.24 times EXFOR; all libraries give 1.32--1.39."),
    "V/1996exp_7hour": (EXP, r"\nuc{Sc}{48} (6 points) \CE{} 0.88 (EXFOR 0.90). One point at 50\,d (\nuc{V}{49}, $\sE$ "
                        r"58\,\%) is 0.017 and makes the case \CE{} 0.45."),
    "V/2000exp_5min": (NORM, r"\nuc{Ti}{51} from V51(n,p) (EXFOR 1.04): \CE{} 1.16 with every run and code. The 2000 runs "
                       r"are about 5\,\% high."),
    "W/2000exp_5min": (EXP, r"\nuc{W}{185m} from W186(n,2n) (EXFOR 1.01): \CE{} 1.79--1.85 with JEFF-4.0, TENDL-2017 and "
                       r"FISPACT-II ($\sE$ 13\,\%); TENDL-2025 2.21 (its W186 to \nuc{W}{185m} is 1.36 times EXFOR)."),
    "Y/1996exp_5min": (EXP, r"\nuc{Y}{88} from Y89(n,2n) (EXFOR 1.00, 114 sets): \CE{} 0.51--0.58 with every run; Y 2000 "
                       r"gives 0.87."),
    "Y/1996exp_7hour": (NORM, r"\nuc{Y}{88}: \CE{} 0.83 with every run, EXFOR 1.00."),
    "Yb/2000exp_5min": (DECAY, r"\nuc{Yb}{167} (from Yb168(n,2n), EXFOR 0.98) has placeholder decay energies in JEFF-4.0 "
                        r"($\bar E_\beta = \bar E_\gamma = Q/3$: 1.30\,MeV per decay; ENDF/B-VIII.0: 0.34\,MeV). With "
                        r"ENDF/B-VIII.0 decay data the case is 1.10, and with TENDL-2017 0.99, as FISPACT-II (0.99)."),
    "Zn/2000exp_5min": (XS, r"\nuc{Zn}{63} from Zn64(n,2n): JEFF-4.0 (TENDL-2023) is 0.45 of EXFOR (90 sets). TENDL-2025 "
                        r"(1.04 of EXFOR) gives 0.98."),
}

# a case where NIS (JEFF-4.0) and the IRDFF-II calculation agree (the same evaluation) and both are outside
SAME = "Data (as IRDFF-II)"
SPEC = "Spectrum"
IRDFF = {
    "Cf252/Au197-Au196": (XS, r"JEFF-4.0 Au197 is the IRMM/LANL 2013 evaluation, not IRDFF-II: (n,2n) 4\,\% lower in "
                          r"the fission spectrum (8--12\,MeV). TENDL-2025 has the IRDFF-II value (1.005)."),
    "U235/Au197-Au196": (XS, r"As in \nuc{Cf}{252}: JEFF-4.0 Au197(n,2n) 5\,\% below IRDFF-II near the threshold."),
    "Cf252/Cu63-Cu64": (XS, r"JEFF-4.0 Cu63 (LANL 1998): (n,$\gamma$) in the fast range 8\,\% above IRDFF-II."),
    "Cf252/Hg199-Hg199m": (ISO, r"JEFF-4.0 Hg199 is TENDL-2024: (n,n')\nuc{Hg}{199m} is 0.40 of IRDFF-II. TENDL-2025 is the same."),
    "U235/Hg199-Hg199m": (ISO, r"As in \nuc{Cf}{252}."),
    "Cf252/In113-In113m": (ISO, r"JEFF-4.0 In113 (JAEA 2022): (n,n')\nuc{In}{113m} 3\,\% below IRDFF-II, which is itself 2\,\% low. TENDL-2025 = IRDFF-II."),
    "U235/In113-In113m": (ISO, r"As in \nuc{Cf}{252}; IRDFF-II gives 0.91 here."),
    "Cf252/In115-In115m": (SAME, r"JEFF-4.0 = IRDFF-II (ratio 1.00); both 4\,\% low. The evaluation, not NIS."),
    "U235/In115-In115m": (SAME, r"As in \nuc{Cf}{252} (IRDFF-II 0.979)."),
    "Cf252/In115-In116m": (XS, r"JEFF-4.0 In115 (JAEA 2022): fast (n,$\gamma$) to \nuc{In}{116m} is 0.68 of IRDFF-II. TENDL-2025 = IRDFF-II (0.985)."),
    "U235/In115-In116m": (XS, r"As in \nuc{Cf}{252}."),
    "Cf252/Mg24-Na24": (SAME, r"JEFF-4.0 = IRDFF-II; both 5\,\% high."),
    "Cf252/Pb204-Pb204m": (ISO, r"JEFF-4.0 Pb204 is TENDL-2024: (n,n')\nuc{Pb}{204m} is 0.86 of IRDFF-II (EXFOR at 14\,MeV: 0.90). TENDL-2025 is the same."),
    "U235/Pb204-Pb204m": (ISO, r"As in \nuc{Cf}{252}."),
    "Cf252/Si28-Al28": (XS, r"JEFF-4.0 Si28 (LANL 2002): (n,p) 1.27 times IRDFF-II in the fission spectrum (4--10\,MeV), "
                        r"but correct at 14\,MeV (EXFOR 1.02). TENDL-2025 = IRDFF-II."),
    "U235/Si28-Al28": (XS, r"As in \nuc{Cf}{252}."),
    "Cf252/Ta181-Ta182": (XS, r"JEFF-4.0 Ta181 (NNL 2022): fast (n,$\gamma$) 1.21 times IRDFF-II. TENDL-2025: 0.962."),
    "Cf252/Th232-Th233": (SAME, r"JEFF-4.0 and IRDFF-II within 1\,\%; both 4\,\% high."),
    "Cf252/Zn64-Cu64": (SAME, r"JEFF-4.0 = IRDFF-II; both 5\,\% high."),
    "U235/B10-H3": (SAME, r"JEFF-4.0 = IRDFF-II: both 1.585. The measured value or the B10(n,t) evaluation; not NIS "
                    r"(B10-He4 agrees, 1.02)."),
    "U235/Co59-Co58": (XS + " + spectrum", r"IRDFF-II gives 1.046 (within $2\sE$), JEFF-4.0 1.067: 2\,\% from the "
                       r"JEFF-4.0 Co59(n,2n) (1.020 times IRDFF-II), the rest from the high-energy tail of the "
                       r"\nuc{U}{235} spectrum, which is less well known (threshold 10.6\,MeV)."),
    "U235/Cu63-Cu62": (SPEC, r"JEFF-4.0 = IRDFF-II (0.859): Cu63(n,2n), threshold 11\,MeV. The \nuc{U}{235} spectrum "
                       r"above 10\,MeV (the same reaction agrees in \nuc{Cf}{252} and at 14\,MeV)."),
    "U235/Na23-Na22": (XS, r"JEFF-4.0 Na23 (CEA 2016): (n,2n) 1.14 times IRDFF-II, and 1.19 times EXFOR at 14\,MeV. TENDL-2025: 1.038."),
    "U235/Nb93-Nb92m": (SAME, r"JEFF-4.0 and IRDFF-II within 1\,\% (1.049 and 1.039)."),
    "U235/Ni58-Co58": (SAME, r"JEFF-4.0 = IRDFF-II (0.971 and 0.972), $\sE$ 1.3\,\%."),
}


def fmt(x):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "--"
    return f"{x:.2f}" if 0.01 <= x < 100 else ("0" if x < 1e-5 else f"{x:.1e}")


def fns_table(stats):
    cases = stats["fns"]["decay_heat"]["cases"]
    codes = stats["fns"]["decay_heat"]["codes"]
    bad = [c for c, e in cases.items() if not e["runs"][REF]["agrees"]]
    missing = [c for c in bad if c not in FNS]
    extra = [c for c in FNS if c not in bad]
    if missing or extra:
        raise SystemExit(f"FNS: no text for {missing}; text for cases that agree: {extra}")
    short = {"NIS (JEFF-4.0)": "J4", "NIS (TENDL-2025)": "T25", "NIS (TENDL-2017)": "T17", "NIS (JEFF-3.1.1 decay)": "J311d",
             "FISPACT-II (TENDL-2017)": "FIS"}
    shown = [c for c in codes if c in short and "decay" not in c]
    head = " & ".join(["Case", r"$\sE$"] + [short[c] for c in shown] + ["Cause", r"Evidence \\"])
    width = 9.7 - 0.9 * len(shown)
    lines = [r"{\footnotesize", r"\setlength{\tabcolsep}{3pt}",
             r"\begin{longtable}{>{\raggedright\arraybackslash}p{2.95cm} r " + "r " * len(shown)
             + r">{\raggedright\arraybackslash}p{1.85cm} " + f"p{{{width:.1f}cm}}" + "}",
             r"\caption{FNS: the cases outside $2\sE$ with NIS (JEFF-4.0), and the most probable cause. \CE: "
             + ", ".join(f"{short[c]} = {tex(c)}" for c in shown) + r".}\label{tab:fns-causes}\\",
             r"\toprule", head, r"\midrule", r"\endfirsthead", r"\toprule", head, r"\midrule", r"\endhead",
             r"\bottomrule", r"\endfoot"]
    counts = {}
    for c in bad:
        cause, text = FNS[c]
        counts[cause] = counts.get(cause, 0) + 1
        e = cases[c]
        ces = " & ".join(fmt(e["runs"][k]["ce"]) if k in e["runs"] else "--" for k in shown)
        lines.append(f"{tex(c).replace('/', '/' + chr(92) + 'allowbreak{}')} & {u_cell(e['u'])} & {ces} & {cause} & {text} \\\\")
    lines += [r"\end{longtable}", "}"]
    (BUILD / "tables" / "fns-causes.tex").write_text("\n".join(lines))
    return counts


def irdff_table(stats):
    res = stats["irdff2"]["cross_section"]
    cases, codes = res["cases"], res["codes"]
    bad = [c for c, e in cases.items() if not e["runs"][REF]["agrees"]]
    missing = [c for c in bad if c not in IRDFF]
    extra = [c for c in IRDFF if c not in bad]
    if missing or extra:
        raise SystemExit(f"IRDFF: no text for {missing}; text for cases that agree: {extra}")
    short = {"NIS (JEFF-4.0)": "J4", "NIS (TENDL-2025)": "T25", "IRDFF-II": "IRDFF"}
    shown = [c for c in codes if c in short]
    head = " & ".join(["Case", r"$\sE$"] + [short[c] for c in shown] + ["J4/IRDFF", "Cause", r"Evidence \\"])
    width = 9.0 - 0.95 * len(shown)
    lines = [r"{\footnotesize", r"\setlength{\tabcolsep}{3pt}",
             r"\begin{longtable}{>{\raggedright\arraybackslash}p{2.9cm} r " + "r " * len(shown)
             + r"r >{\raggedright\arraybackslash}p{1.7cm} " + f"p{{{width - 0.4:.1f}cm}}" + "}",
             r"\caption{IRDFF-II: the cases outside $2\sE$ with NIS (JEFF-4.0), and the most probable cause.}"
             r"\label{tab:irdff-causes}\\",
             r"\toprule", head, r"\midrule", r"\endfirsthead", r"\toprule", head, r"\midrule", r"\endhead",
             r"\bottomrule", r"\endfoot"]
    counts = {}
    for c in bad:
        cause, text = IRDFF[c]
        counts[cause] = counts.get(cause, 0) + 1
        e = cases[c]
        ces = " & ".join(fmt(e["runs"][k]["ce"]) if k in e["runs"] else "--" for k in shown)
        ratio = e["runs"][REF]["ce"] / e["runs"]["IRDFF-II"]["ce"]
        lines.append(f"{tex(c).replace('-', ' $\\to$ ')} & {100 * e['u']:.1f}\\% & {ces} & {ratio:.3f} & {cause} & {text} \\\\")
    lines += [r"\end{longtable}", "}"]
    (BUILD / "tables" / "irdff2-causes.tex").write_text("\n".join(lines))
    return counts


def overview(stats, counts):
    """One row for each benchmark, quantity and run: the cases that agree, within 10 %, and the mean C/E."""
    names = {"fns": "FNS decay heat", "irdff2": "IRDFF-II", "exfor14": "EXFOR 14\\,MeV",
             "fission_decay_heat": "Fission"}
    labels = {"NIS (JEFF-3.1.1 decay)": "NIS (JEFF-4.0, JEFF-3.1.1 decay)",
              "NIS (ENDF/B-VIII.0 decay)": "NIS (JEFF-4.0, ENDF/B-VIII.0 decay)",
              "NIS (TENDL-2017)": "NIS (TENDL-2017, sample nuclides)",
              "NIS (JEFF-3.1.1)": "NIS (JEFF-3.1.1 decay and yields)"}
    lines = [r"\begin{table}[htbp]\centering\footnotesize",
             r"\caption{All the benchmarks and runs: the cases that agree with the experiment within $2\sE$, the cases "
             r"with a \CE{} within 10\,\% and 20\,\%, and the geometric mean of the case \CE{} (EXFOR: without the "
             r"reactions that the library does not have). The first run of each benchmark is the reference run.}",
             r"\label{tab:overview}", r"\setlength{\tabcolsep}{3pt}",
             r"\begin{tabular}{l l r r r r r}", r"\toprule",
             r"Benchmark & Run & Cases & $2\sE$ & 10\,\% & 20\,\% & Mean \CE \\", r"\midrule"]
    order = [("fns", "decay_heat"), ("fission_decay_heat", "decay_heat"), ("fission_decay_heat", "beta_heat"),
             ("fission_decay_heat", "gamma_heat"), ("irdff2", "cross_section"), ("exfor14", "cross_section")]
    for b, q in order:
        r = stats.get(b, {}).get(q)
        if not r:
            continue
        label = names[b] + ("" if b != "fission_decay_heat" else f" ({q.replace('_heat', '').replace('decay', 'total')})")
        for i, code in enumerate(r["codes"]):
            v = r["runs"][code]
            lines.append(" & ".join([label if i == 0 else "", tex(labels.get(code, code)),
                                     str(v["cases"]) if i == 0 else "",
                                     f"{v['n_agree']} ({100 * v['cases_agree']:.0f}\\%)",
                                     f"{100 * v['cases_within']['0.1']:.0f}\\%",
                                     f"{100 * v['cases_within']['0.2']:.0f}\\%", f"{v['gm_ce']:.3f}"]) + r" \\")
        lines.append(r"\midrule")
    lines[-1] = r"\bottomrule"
    lines += [r"\end{tabular}", r"\end{table}"]
    (BUILD / "tables" / "overview.tex").write_text("\n".join(lines))


def main():
    stats = json.loads((BUILD / "stats.json").read_text())
    out = {"fns": fns_table(stats)}
    if IRDFF:
        out["irdff2"] = irdff_table(stats)
    overview(stats, out)
    (BUILD / "causes.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
