# NIS

**Nuclear Inventory Simulator.** NIS calculates how the nuclides in a material change with radioactive decay,
neutron irradiation and fission. It gives the atoms, the activity (Bq) and the decay heat (W) of each nuclide
after each time step.

**Documentation:** [nispy.readthedocs.io](https://nispy.readthedocs.io)

![The fission products of U-235 on the chart of the nuclides, from 1 second to 1000 years](docs/images/fission_burst_chart.gif)

## Install

```bash
pip install nispy
```

Wheels are published for Linux, macOS and Windows (Python 3.12+).
Prebuilt `nis` CLI binaries are available on the [releases page](https://github.com/nuclidahq/nis/releases).

## Quick start

```python
import nispy as nis

tungsten = nis.Material("W", mass="1 kg")
result = nis.irradiate(
    tungsten,
    spectrum="14 MeV",
    flux=1e14,
    time="1 y",
    cooling=["1 h", "1 d", "30 d", "1 y"],
)
print(result)
result.top(5, at="1 y")
```

The first run downloads the JEFF-4.0 data into `~/.cache/nis` (override with `NIS_DATA`). You can also download data
explicitly:

```python
files = nis.data.download("jeff4")
files = nis.data.download("jeff4", parts=["decay", "nfy"])
```

## Documentation

Full guides and references live in [`docs/`](docs/) and on [Read the Docs](https://nispy.readthedocs.io):

- [Installation](docs/install.md) & [Quickstart](docs/quickstart.md)
- [Calculations](docs/guide/calculations.md), [nuclear data](docs/guide/library.md), [what-if changes & sensitivity](docs/guide/what-if.md)
- [Command-line tool](docs/guide/command-line.md) & [input files](docs/guide/input-files.md)
- [Examples](docs/examples.md) & [benchmarks](docs/benchmarks.md)
- [Method and limits](docs/method.md)
- [Developer guide](docs/developers.md) (building with CMake/`uv`, running tests, processing nuclear data, releases)
- [API reference](docs/reference/index.md)

## Development

```bash
# C++ library, CLI tools and unit tests (after running docker/setup_local_deps.sh)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
./build/bin/nistests

# Python bindings and tests
uv sync
uv run pytest src/tests/python/testsuite.py
```

## License

MIT — see [LICENSE](LICENSE).
