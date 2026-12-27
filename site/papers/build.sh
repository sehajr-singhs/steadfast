#!/bin/sh
# Build the four short papers: numbers from the result files, then two pdflatex passes each.
# PDFLATEX can point at a specific binary, e.g. MiKTeX's pdflatex.exe.
set -e
cd "$(dirname "$0")"
for d in p1_continuous_scr p2_open_firmware p3_joint_certificate p4_fleet; do
  (cd "$d"
   python make_numbers.py
   ${PDFLATEX:-pdflatex} -interaction=nonstopmode -halt-on-error main.tex > /dev/null
   ${PDFLATEX:-pdflatex} -interaction=nonstopmode -halt-on-error main.tex > /dev/null
   cp main.pdf "$d.pdf"
   python -c "import re,sys; t=open('main.log',encoding='latin-1').read(); u=re.findall(r'(Reference|Citation) .* undefined', t); sys.exit('undefined refs: %s' % u) if u else None"
   echo "wrote $d/$d.pdf")
done
