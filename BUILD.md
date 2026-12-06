# Reproducing the working paper

From the repository root, use Python 3.10 or later. The main check uses only the standard library and runs on one CPU core.

```sh
python -X utf8 verification/writeup_checks.py
```

The expected summary is **73 PASS lines** followed by `TOTAL FAILS: 0 []`. A failed assertion recorded by the checker produces a nonzero exit status. To save the same report, supply a filename as the sole argument.

The program checks the 44-point example against all lines, the monomials in the missing-coefficient lemma, the finite-field tables, the partition bounds, and the direction multiplicities for longest secants of length 10, 9 and 8. Those three local enumerations visit 349,570, 613,613 and 930,743 vectors respectively. They test constraints deduced in the proof. The argument that these constraints apply to *every* hypothetical 43-point set is in the paper.

For separate implementations, run `sec4_check_t10.py`, `sec5_verify.py` and `sec6_verify.py` from the verification directory. The scripts whose names start with `compute_` include additional enumerations and controls; some write a text report in the working directory. The uncapped experiment in `sec13_checks.py` deliberately tests two stronger implications that have counterexamples with multiplicity at least eleven; `sec13_lemma_capped.py` includes the geometric bound. The uncapped experiment's two failures are documented negative controls and are separate from the 73 checks above.

To rebuild the English PDF with a LaTeX distribution:

```sh
cd paper
pdflatex -no-shell-escape -halt-on-error ball-m9.tex
pdflatex -no-shell-escape -halt-on-error ball-m9.tex
```

`SHA256SUMS.txt` records the distributed files, including the PDF. In a fresh clone with LF line endings, run `sha256sum -c SHA256SUMS.txt` before rebuilding the PDF. A locally rebuilt PDF may contain different timestamps or font metadata.
