#!/bin/bash
# Make the benchmark report: the diagnosis, the statistics, the tables, the plots and the PDF.
# Needs the runs in results/ (see the appendix of the report) and the data in data/.
#     report/make_report.sh            all of it
#     report/make_report.sh --tex      only LaTeX (the build files are there)
set -euo pipefail
cd "$(dirname "$0")/.."
PY="uv run python"
B=report/build
mkdir -p $B/tables $B/figures

if [ "${1:-}" != "--tex" ]; then
    for lib in jeff4 tendl2025; do
        if [ -f data/$lib.reac ]; then
            $PY report/tools/exfor_groups.py --decay-data data/jeff4.dec --reaction-data data/$lib.reac \
                --output $B/exfor-groups-$lib.json
        fi
    done
    $PY report/tools/contributions.py --decay-data data/jeff4.dec --reaction-data data/jeff4.reac \
        --output $B/contrib-jeff4.json
    $PY report/tools/analysis.py
    $PY report/tools/windows.py > /dev/null
    $PY report/tools/diagnose_fns.py
    $PY report/tools/diagnose_fns.py --scatter
    $PY report/tools/show_fns.py > $B/fns_show.txt
    $PY report/tools/exfor_summary.py > /dev/null
    $PY report/tools/exfor_interp.py jeff4 $( [ -f $B/exfor-groups-tendl2025.json ] && echo tendl2025 )
    $PY report/tools/fns_tables.py > /dev/null
    $PY report/tools/causes.py > /dev/null
fi
date +"%-d %B %Y" > $B/date.tex
cd report
latexmk -pdf -interaction=nonstopmode -halt-on-error benchmark_report.tex > build/latex.log 2>&1 || {
    grep -E "^!" -A5 build/latex.log; exit 1; }
echo "report/benchmark_report.pdf: $(pdfinfo benchmark_report.pdf | grep Pages)"
