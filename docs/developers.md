# For developers

The code is on [GitHub](https://github.com/nuclidahq/nis). NIS is a C++17 library, `nispy` is its Python module, and
`nis` is its command-line program.

| Folder | Contents |
|---|---|
| `src/nis` | the C++ library |
| `src/python` | the Python module `nispy` |
| `src/tools` | the programs `nis`, `nis_cache` and `input_writer` |
| `src/tests` | the C++ and the Python tests |
| `processing` | the programs that make the nuclear data files |
| `benchmarks`, `scripts` | the comparison with measurements |
| `docs` | this documentation |

## Build

You need git, CMake 3.20 or later, a C++17 compiler, and [uv](https://docs.astral.sh/uv/).

1. Get the code and the C++ dependencies (all are header only, or are built with NIS):

    ```bash
    git clone https://github.com/nuclidahq/nis.git
    cd nis
    bash docker/setup_local_deps.sh
    ```

2. Build `nispy` into `.venv`. Do this again after a change to the C++ code:

    ```bash
    uv sync
    uv run python -c "import nispy; print(nispy.__file__)"
    ```

3. Build the `nis` programs and the C++ tests:

    ```bash
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build -j 4
    ```

    The programs are in `build/bin`.

The [README](https://github.com/nuclidahq/nis#build) gives another way to build `nispy`, with CMake only.

## Test

```bash
./build/bin/nistests                                          # the C++ tests, no data needed
uv run pytest -m "not slow" src/tests/python/testsuite.py     # the fast Python tests
uv run pytest src/tests/python/testsuite.py                   # all the Python tests
```

Some Python tests need the nuclear data in `data/`. A test is skipped if its file is not there. To get the data:

```bash
python3 processing/process.py bootstrap --no-reactions        # the decay data and the fission yields
```

GitHub does not make the cross sections, so it skips the tests that need them. If you change the physics, run all the tests on
your machine. The [README](https://github.com/nuclidahq/nis#tests) describes each test file.

## Build the documentation

The documentation is in `docs/`. It uses [Sphinx](https://www.sphinx-doc.org) with Markdown
([MyST](https://myst-parser.readthedocs.io)). It does not need `nispy` or a C++ compiler.

```bash
uv run --no-project --with-requirements docs/requirements.txt sphinx-build -W --keep-going docs docs/_build/html
```

Open `docs/_build/html/index.html` in a web browser. `-W` makes each warning an error, as on Read the Docs.

The [Python API](reference/index.md) is written by hand. If you add or change a function in `src/python/nispy.cpp`, change
the page in `docs/reference/` too.

## More information

- [Data processing](https://github.com/nuclidahq/nis/blob/main/processing/README.md): how the nuclear data files are
  made.
- [Releases](https://github.com/nuclidahq/nis#releases): how to make a release of NIS or of the nuclear data.
- [Issues](https://github.com/nuclidahq/nis/issues): report a problem.
