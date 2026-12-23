"""Sphinx configuration of the NIS documentation (Read the Docs: .readthedocs.yaml)."""

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

project = "NIS"
author = "Nuclida"
copyright = "Nuclida"
# one version number for the programs, the package and the documentation
release = (ROOT / ".VERSION").read_text().strip()
version = ".".join(release.split(".")[:2])

extensions = [
    "myst_parser",
    "sphinx.ext.mathjax",
    "sphinx_copybutton",
]

source_suffix = {".md": "markdown"}
exclude_patterns = ["_build", "requirements.txt"]

myst_enable_extensions = ["colon_fence", "dollarmath", "fieldlist"]
# links to the headings of a page, for example guide/fission.md#spontaneous-fission
myst_heading_anchors = 3

# show compute_steps(...), not nispy.core.compute_steps(...): the page gives the module
add_module_names = False
# a long signature has one parameter on each line
maximum_signature_line_length = 80
nitpicky = True
nitpick_ignore = [("py:class", "pathlib.Path"), ("py:class", "numpy.ndarray"), ("py:class", "pandas.DataFrame")]

html_theme = "furo"
html_title = f"NIS {release}"
html_theme_options = {
    "source_repository": "https://github.com/nuclidahq/nis/",
    "source_branch": "main",
    "source_directory": "docs/",
}
