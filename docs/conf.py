"""Sphinx configuration."""
from importlib.metadata import version as _version

project = "ThermoElectric"
author = "S. Aria Hosseini"
copyright = "2022, S. Aria Hosseini"
release = version = _version("ThermoElectric")

extensions = ["myst_parser", "sphinx.ext.autodoc", "sphinx.ext.mathjax", "sphinx.ext.napoleon", "sphinx.ext.viewcode"]
myst_enable_extensions = ["dollarmath"]
myst_heading_anchors = 3
autodoc_member_order = "bysource"
napoleon_use_ivar = True
exclude_patterns = ["_build"]
html_theme = "furo"
html_title = "ThermoElectric"
