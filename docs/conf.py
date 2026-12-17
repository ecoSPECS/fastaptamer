"""Sphinx configuration for the fastaptamer documentation."""

import shutil
from pathlib import Path

import fastaptamer

# The tutorials live in tutorials/ at the top of the repository, where they are
# easy to find; Sphinx only reads files under docs/, so they are copied here.
shutil.copytree(
    Path(__file__).parent.parent / "tutorials",
    Path(__file__).parent / "tutorials",
    ignore=shutil.ignore_patterns("data"),
    dirs_exist_ok=True,
)

project = "fastaptamer"
copyright = "2026, ecospecs authors"
release = fastaptamer.__version__
version = release

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.intersphinx",
    "numpydoc",
    "sphinxcontrib.programoutput",
    "myst_nb",
    "sphinx_design",
]

exclude_patterns = ["_build", "superpowers", "**.ipynb_checkpoints"]

# One page per function, generated from the docstrings. Exceptions show only
# their own docstring, not the members they inherit from Exception.
autosummary_generate = True
numpydoc_show_class_members = False

# Notebooks and markdown pages with code cells are run on every build, and a
# cell that raises fails it.
# Names such as pandas.DataFrame link to the docs of those projects.
intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "pandas": ("https://pandas.pydata.org/docs", None),
    "matplotlib": ("https://matplotlib.org/stable", None),
}

nb_execution_mode = "force"
# The tutorials download data, so the build shows the output saved in them
# and does not run them.
nb_execution_excludepatterns = ["tutorials/*"]
nb_execution_raise_on_error = True

html_theme = "pydata_sphinx_theme"
html_title = "fastaptamer"
# The logo, icons and pictures live in assets/ at the top of the repository,
# outside the package; Sphinx copies them to _static/.
html_static_path = ["_static", "../assets"]
html_css_files = ["custom.css"]
myst_enable_extensions = ["colon_fence"]
html_favicon = "../assets/logo/favicon.ico"
html_theme_options = {
    "github_url": "https://github.com/ecoSPECS/fastaptamer",
    # No breadcrumbs: the pages are one level deep, so they only repeat the title.
    "article_header_start": [],
    "logo": {
        "image_light": "../assets/logo/logo.svg",
        "image_dark": "../assets/logo/logo-dark.svg",
        "alt_text": "fastaptamer",
    },
}
