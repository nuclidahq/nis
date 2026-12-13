The nuclear data files of NIS, ready to use. `nispy.data.download` gets them from here:

```python
import nispy as nis
files = nis.data.download("jeff4", parts=["decay", "nfy", "sfy", "reactions"])
```

| File | What | Made from |
|---|---|---|
| `jeff4.dec`, `jeff4.nfy`, `jeff4.sfy` | JEFF-4.0 decay data, neutron induced and spontaneous fission yields | JEFF-4.0, OECD NEA |
| `jeff4.reac` | JEFF-4.0 neutron cross sections in 1102 groups, at 293.6 K | JEFF-4.0, OECD NEA |
| `jeff311.dec`, `jeff311.nfy`, `jeff311.sfy` | JEFF-3.1.1 decay data and fission yields | JEFF-3.1.1, OECD NEA |
| `endfbvii1.dec` | ENDF/B-VII.1 decay data | ENDF/B-VII.1, NNDC |
| `endfbviii0.dec` | ENDF/B-VIII.0 decay data | ENDF/B-VIII.0, NNDC |

Each file is compressed with xz. `SHA256SUMS` gives the SHA-256 of each `.xz` file.

**How they are made.** `processing/process.py` of this repository downloads the files of the publishers (the
address and the MD5 of each are in `processing/nisdata/libraries.py`) and writes them as ENDF-6 tapes for NIS.
The decay data and the fission yields are only joined into one tape, with small format fixes. The cross sections
are processed with [rustjoy](https://github.com/nuclidahq/rustjoy) and [PREPRO](https://github.com/IAEA-NDS/PREPRO)
to 1102 groups. The workflow `.github/workflows/data.yml` makes this release.

**Credit and licences.** The JEFF files are made from the Joint Evaluated Fission and Fusion (JEFF) nuclear data
library of the OECD Nuclear Energy Agency (NEA) Data Bank, under the
[CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/) licence. They are changed as given above. The ENDF/B
files are made from the ENDF/B libraries of the National Nuclear Data Center (NNDC), which are public.
