# The largest 9-arc in the projective plane of order eleven

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24887311.svg)](https://doi.org/10.5281/zenodo.24887311)

[Working paper (PDF)](paper/ball-m9.pdf) · [LaTeX source](paper/ball-m9.tex) · Preprint: [doi:10.5281/zenodo.24887311](https://doi.org/10.5281/zenodo.24887311) · [中文说明](README.zh.md) · [中文证明](docs/proof.zh.md) · [Reproduce the checks](BUILD.md)

How many points can one select in the projective plane over the field of eleven elements if at most nine selected points may lie on a line? An example with 89 points was known. Ball's table left room for 90. This working paper proves that **the maximum is 89**, or $m_9(2,11)=89$. [Ball's table](https://web.mat.upc.edu/simeon.michael.ball/codebounds.html) · [Braun, Table 1 and Theorem 3.5](https://doi.org/10.61091/jcmcc124-50)

The plane has 133 points, with 12 on each line. The complement of a hypothetical 90-point example would meet every line at least three times. We rule out such a 43-point triple blocking set. A polynomial attached to the lines through each of its points has three missing coefficients. These identities constrain the intersections with parallel affine lines once a longest secant is sent to infinity. The proof eliminates each possible secant length. A 44-point construction attains the blocking-set minimum. The coding-theoretic consequence is the nonexistence of a linear $[90,3,81]_{11}$ code, including codes initially allowed to have zero or repeated projective columns.

The argument uses Ball's published lower bound of 43. The English paper and the Chinese proof give a direct final contradiction. Supplementary Python scripts check the construction and finite arithmetic, including the direction types used in the last three cases. [Sources and prior work](verification/literature.md) · [Verification scope](BUILD.md)

Shuo Zhang coordinated this AI-assisted research and releases the manuscript for independent review. GPT proposed the nonexistence argument. Claude developed the detailed Chinese exposition, organized adversarial checks and supplied additional proofs and computations. GPT reviewed the argument and prepared the English exposition. External peer review is pending.
