"""Build the HTML and printable guides from the same source."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import isocor
project='IsoCor'
author='Pierre Millard'
copyright='2026, '+author
release=isocor.__version__
version=release
extensions=['sphinx.ext.autodoc','sphinx.ext.mathjax','sphinx.ext.viewcode','sphinx.ext.napoleon','sphinxarg.ext','nbsphinx']
master_doc='index'
# Display the saved results without executing the publication analyses.
nbsphinx_execute='never'
exclude_patterns=['_build','**/.ipynb_checkpoints']
html_theme='sphinx_rtd_theme'
html_static_path=['_static']
html_title='IsoCor '+release
html_theme_options={'navigation_depth':3}

latex_engine='xelatex'
latex_documents=[('index','isocor.tex','IsoCor','Pierre Millard','manual',False)]
latex_elements={'papersize':'a4paper','classoptions':',openany,oneside','preamble':r"""
\addto\captionsenglish{\renewcommand{\contentsname}{Contents}}
\setcounter{tocdepth}{2}
\setcounter{secnumdepth}{2}
\setlength{\emergencystretch}{3em}
"""}

def setup(app):
    # Highlight notebook cells without requiring IPython.
    from pygments.lexers import PythonLexer
    app.add_lexer("ipython3", PythonLexer)