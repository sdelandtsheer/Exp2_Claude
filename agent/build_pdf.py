"""Typeset final/manuscript.md (figures as PDF) and final/supplement.md with pandoc and LaTeX."""
import re
import subprocess
from pathlib import Path

FINAL = Path(__file__).resolve().parents[1] / "final"
HEADER = r"""
\usepackage{microtype}
\usepackage{booktabs}
\usepackage{caption}
\usepackage{float}
\floatplacement{figure}{H}
\usepackage{fancyhdr}
\pagestyle{plain}
\setlength{\emergencystretch}{3em}
\renewcommand{\arraystretch}{1.15}
"""


def build(src, dst, landscape_tables=False):
    text = (FINAL / src).read_text()
    text = text.replace(".svg)", ".pdf)")
    text = re.sub(r"!\[Figure (\d)\]\((figures/[^)]+)\)", r"![](\2){ width=100% }", text)
    tmp = FINAL / ("_" + src)
    tmp.write_text(text)
    (FINAL / "_header.tex").write_text(HEADER)
    cmd = ["pandoc", tmp.name, "-o", dst, "--pdf-engine=xelatex", "-H", "_header.tex", "-V", "geometry:margin=2.3cm", "-V", "papersize=a4",
           "-V", "fontsize=10.5pt" if not landscape_tables else "fontsize=8pt", "-V", "colorlinks=true", "-V", "linkcolor=black",
           "-V", "urlcolor=blue", "-V", "mainfont=TeX Gyre Pagella", "-V", "sansfont=TeX Gyre Heros", "--from", "markdown+pipe_tables"]
    if landscape_tables:
        cmd += ["-V", "classoption=landscape", "-V", "geometry:margin=1.5cm"]
    r = subprocess.run(cmd, cwd=FINAL, capture_output=True, text=True)
    tmp.unlink()
    (FINAL / "_header.tex").unlink()
    print(dst, "exit", r.returncode, r.stderr[-1500:])


if __name__ == "__main__":
    build("manuscript.md", "manuscript.pdf")
    build("supplement.md", "supplement.pdf", landscape_tables=True)
