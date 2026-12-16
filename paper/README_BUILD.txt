Compile IACR ePrint LaTeX manuscript:
  python generate_figures.py   # optional: figures/*.pdf are pre-generated
  pdflatex main.tex
  bibtex main
  pdflatex main.tex
  pdflatex main.tex

Or with Tectonic (single command):
  tectonic -X compile main.tex
