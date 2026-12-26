# nispy.zai

The names and the ZAI numbers of the nuclides. A ZAI is `Z × 10000 + A × 10 + I`, where `I` is the isomeric state.
See [Basic concepts](../guide/concepts.md#zai-numbers).

:::{py:module} nispy.zai
:::

:::{py:function} get_from_name(name: str) -> int
The ZAI of a name, for example 471101 for `"Ag110m"`. Capital letters are not important. A `g` at the end is the
ground state: `"Co58g"` is the same as `"Co58"`.

A name in an incorrect format, for example `"60Co"` or `"U-235"`, gives -1. The function does not check that NIS knows the nuclide.
Use {py:func}`~nispy.core.check_input` to check the names of a model.
:::

:::{py:function} get_name_from(zai: int) -> str
The name of a ZAI, for example `"Ag110m"` for 471101. An empty text if the element or the state is unknown.
:::

:::{py:function} make(z: int, a: int, i: int) -> int
The ZAI of a charge number, a mass number and an isomeric state. All three arguments are positional.
:::

:::{py:function} decompose(zai: int) -> tuple[int, int, int]
The charge number, the mass number and the isomeric state of a ZAI.
:::

:::{py:function} get_z(zai: int) -> int
The charge number (Z).
:::

:::{py:function} get_a(zai: int) -> int
The mass number (A).
:::

:::{py:function} get_i(zai: int) -> int
The isomeric state (I): 0 for the ground state.
:::

:::{py:function} META_STABLE_MAP() -> dict[int, int]
The letter of each isomeric state, as a character code. `chr(META_STABLE_MAP()[1])` is `"m"`.
:::
