# Install

## The Python package

```bash
pip install nispy
```

You need Python 3.12 or later. There are wheels for Linux (x86_64, aarch64), macOS (arm64, x86_64) and
Windows (x86_64). `pip` also installs `numpy`, `scipy` and
`rustjoy` (NJOY and PREPRO, to [process your own library](guide/nuclear-data.md#process-your-own-library)).

Check the installation:

```bash
python -c "import nispy; print(nispy.__version__)"
```

The nuclear data is not in the package. See [Nuclear data](guide/nuclear-data.md) to download it.

:::{note}
The name of the package is `nispy`. These pages import it with a short name: `import nispy as nis`.
:::

## The nis program

The command-line programs `nis` and `nis_cache` are on the
[releases page](https://github.com/nuclidahq/nis/releases), for Linux, macOS and Windows. They do not need Python.

1. Download the archive for your system, for example `nis-<version>-linux-x86_64.tar.gz`.
2. Unpack it. The programs are in a folder with the same name.
3. Go to this folder, and check the program (on Windows, it is `nis.exe`):

    ```bash
    ./nis --help
    ```

See [The nis program](guide/command-line.md) for how to use it.

## Build from source

You need this only to change NIS, or if there is no wheel for your system.
See [For developers](developers.md).
