"""
Irradiate 1 kg of natural tungsten with 14 MeV neutrons for 1 year, then let it cool. Then look at the data of
the main nuclide, and see how much the result changes if a cross section is 10 % higher.

    pip install nispy
    python examples/python/tungsten_14mev.py

The first run downloads the JEFF-4.0 data (about 110 MB, once).
"""

import nispy as nis

# 1. the material, and the irradiation: 1e14 n/cm²/s of 14 MeV neutrons for 1 year
tungsten = nis.Material("W", mass="1 kg")          # natural tungsten: W180, W182, W183, W184, W186
result = nis.irradiate(tungsten, spectrum="14 MeV", flux=1e14, time="1 y",
                       cooling=["1 h", "1 d", "30 d", "1 y"], library="jeff4")
print(result)                       # the activity and the decay heat at each time
print()
print(result.top(5, at="1 y"))      # the nuclides with the most activity after 1 year of cooling
print()

# 2. the nuclear data of the main nuclides
lib = nis.Library("jeff4")
print(lib.nuclide("W181"))
print(lib.reaction("W182", "n,2n"))
print(lib.decay_chain("W185"))
print()

# 3. the same irradiation with W182(n,2n) 10 % higher: only the copy changes
higher = lib.copy("W182(n,2n) +10 %")
higher.reaction("W182", "n,2n").scale(1.1)
comparison = nis.compare(tungsten, {"JEFF-4.0": lib, "W182(n,2n) +10 %": higher}, spectrum="14 MeV", flux=1e14,
                         time="1 y", cooling=["1 d", "1 y"])
print(comparison)
print()
print(comparison.top(3, at="1 y"))
