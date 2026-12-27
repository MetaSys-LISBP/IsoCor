"""Build the HTML and printable guides from the same source."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import isocor
project='IsoCor'
author='Baudoin Delépine, Matthieu Guionnet, Pierre Millard'
copyright='2026, '+author
release=isocor.__version__
version=release
extensions=['sphinx.ext.autodoc','sphinx.ext.mathjax','sphinx.ext.viewcode','sphinx.ext.napoleon','sphinxarg.ext']
master_doc='index'
exclude_patterns=['_build','**/.ipynb_checkpoints','showcase_isocor.ipynb']
html_theme='sphinx_rtd_theme'
html_static_path=['_static']
html_title='IsoCor '+release
html_theme_options={'navigation_depth':3,'style_nav_header_background':'#125a65'}

latex_engine='xelatex'
latex_documents=[('index','isocor.tex','IsoCor','Baudoin Delépine, Matthieu Guionnet, Pierre Millard','manual',False)]
latex_elements={'papersize':'a4paper','classoptions':',openany,oneside','preamble':r"""
\setcounter{tocdepth}{1}
\setcounter{secnumdepth}{1}
\setlength{\emergencystretch}{3em}
"""}
