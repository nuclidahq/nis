# Python API

`nispy` has three modules:

| Module | Contents |
|---|---|
| [`nispy.core`](core.md) | the nuclear data, the matrices, the model, the solver and the results |
| [`nispy.data`](data.md) | the download of the nuclear data, and the list of nuclides |
| [`nispy.zai`](zai.md) | the names and the ZAI numbers of the nuclides |

```python
import nispy as nis

nis.core
nis.data
nis.zai
nis.__version__
```

In the signatures, a *matrix* is a `scipy.sparse.csc_matrix`, and a *vector* is a one-dimensional NumPy array of
`float64`.

```{toctree}
:hidden:

core
data
zai
```
