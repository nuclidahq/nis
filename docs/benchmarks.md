# Benchmarks

The repository compares NIS with measurements. C/E is the calculated value divided by the measured value: 1 is
perfect agreement.

| Benchmark | Cases | What is measured |
|---|---|---|
| [fns](https://github.com/nuclidahq/nis/tree/main/benchmarks/fns) | 132 | decay heat of foils after 14 MeV neutron irradiation (FNS, JAEA) |
| [fission_decay_heat](https://github.com/nuclidahq/nis/tree/main/benchmarks/fission_decay_heat) | 44 | beta, gamma and total decay heat after the fission of U-233, U-235, U-238, Pu-239, Pu-241 and Th-232 (IAEA CoNDERC) |
| [irdff2](https://github.com/nuclidahq/nis/tree/main/benchmarks/irdff2) | 87 | dosimetry cross sections in the Cf-252 and U-235 fission spectra (IRDFF-II) |
| [exfor14](https://github.com/nuclidahq/nis/tree/main/benchmarks/exfor14) | 1162 | cross sections from 13.5 to 15 MeV, 6800 data sets of EXFOR |

## Results

These results use the JEFF-3.1.1 decay data and fission yields, and the JEFF-4.0 cross sections.

- **Fission decay heat:** all 18 cases of the total decay heat are within 10 % of the measurements.
- **IRDFF-II:** 82 % of the 87 cases are within 10 %, and 90 % are within 20 %.
- **EXFOR at 14 MeV:** for the 335 reactions above 100 mb, 45 % are within 10 %, and 65 % are within 20 %. The main
  reactions agree well, for example Fe-56 (n,p) (C/E 0.99) and Al-27 (n,α) (C/E 0.98).

For FNS, each point of this plot is the mean C/E of one case:

![C/E of all the FNS cases](../benchmarks/fns/results/fns_summary.png)

The large differences come mostly from the nuclear data, see [Limits](method.md#limits).

## Run the benchmarks

You need a copy of the repository. See the
[README](https://github.com/nuclidahq/nis#quick-start-the-benchmarks-in-4-steps) for how to run all the benchmarks, and
[benchmarks/README.md](https://github.com/nuclidahq/nis/blob/main/benchmarks/README.md) for the format of a case and how
to add a benchmark.
