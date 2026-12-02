# Small nuclear data for the integration tests

The tests that use these files need no downloads and no processing, so they run everywhere, also in CI.

| File | What it is | Source |
|---|---|---|
| `reactions.reac` | 1102 group cross sections of Al27, Co59 and Nb93 | JEFF-4.0 (CC-BY-4.0), processed by `processing/process.py` |
| `decay.dec` | decay data of the 253 nuclides that atoms can get to from Al27, Co59 and Nb93 | JEFF-3.1.1 (CC-BY-4.0) |
| `expected.csv` | the expected results of `src/tests/test_integration_mini.cpp` | NIS |
| `expected_benchmarks.csv` | the expected results of `src/tests/python/minidatatests.py` | NIS |

The data files are an extract, with only what NIS reads: in `reactions.reac` MF1, MF3 (the reactions and the
inelastic levels) and MF10, and in `decay.dec` no decay spectra. `scripts/make_test_data.py` makes them, and
checks that the reaction matrix, the decay matrix and the decay energies are the same as with the full files.

The JEFF data is from the OECD Nuclear Energy Agency data bank, under the
[CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/) licence. The files here are changed (an extract).

## Make the files again

The expected results are not physics references (the data is only an extract). They show that NIS gives the same
results as when they were made. If a change of the results is intended, make them again and say why in the commit:

```bash
NIS_WRITE_EXPECTED=1 ./build/bin/nistests "[integration]"
NIS_WRITE_EXPECTED=1 uv run pytest src/tests/python/minidatatests.py
```

To make the data files again (this needs `data/jeff311.dec` and `data/jeff4.reac`, see `processing/README.md`),
then the expected results:

```bash
uv run python scripts/make_test_data.py --decay-data data/jeff311.dec --reaction-data data/jeff4.reac
```
