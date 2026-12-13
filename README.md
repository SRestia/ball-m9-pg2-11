# The largest 9-arc in the projective plane of order eleven

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24887311.svg)](https://doi.org/10.5281/zenodo.24887311)

[Working paper (PDF)](paper/ball-m9.pdf) · [LaTeX source](paper/ball-m9.tex) · Preprint: [doi:10.5281/zenodo.24887311](https://doi.org/10.5281/zenodo.24887311) · [中文说明](README.zh.md) · [中文证明](docs/proof.zh.md) · [Reproduce the checks](BUILD.md)

How many points can one select in the projective plane over the field of eleven elements if at most nine selected points may lie on a line? An example with 89 points was known. Ball's table left room for 90. This working paper proves that **the maximum is 89**, or $m_9(2,11)=89$. [Ball's table](https://web.mat.upc.edu/simeon.michael.ball/codebounds.html) · [Braun, Table 1 and Theorem 3.5](https://doi.org/10.61091/jcmcc124-50)

The plane has 133 points, with 12 on each line. The complement of a hypothetical 90-point example would meet every line at least three times. We rule out such a 43-point triple blocking set. A polynomial attached to the lines through each of its points has three missing coefficients. These identities constrain the intersections with parallel affine lines once a longest secant is sent to infinity. The proof eliminates each possible secant length. A 44-point construction attains the blocking-set minimum. The coding-theoretic consequence is the nonexistence of a linear $[90,3,81]_{11}$ code, including codes initially allowed to have zero or repeated projective columns.

The argument uses Ball's published lower bound of 43. The English paper and the Chinese proof give a direct final contradiction. Supplementary Python scripts check the construction and finite arithmetic, including the direction types used in the last three cases. [Sources and prior work](verification/literature.md) · [Verification scope](BUILD.md)

Shuo Zhang coordinated this AI-assisted research and releases the manuscript for independent review. GPT proposed the nonexistence argument. Claude developed the detailed Chinese exposition, organized adversarial checks and supplied additional proofs and computations. GPT reviewed the argument and prepared the English exposition. External peer review is pending.

## Difficulty in our project

In our project this problem is rated **76/120, layer 4-high**.

**How we score.** The score rates the difficulty of the problem itself, as it stood before it was solved; it is not lowered by later tools (including our own methods) or by how quickly we solved it. It is subjective, with an error of about ±10. One AI model proposes the score and a model from another vendor challenges and adjusts it. The scale runs from 1 to 120 in six layers of 20 points, each split into low, medium and high thirds, with Millennium Prize problems at 120. Effort grows roughly by an order of magnitude per layer. Solved famous problems are placed by their difficulty before they were solved. Calibration points: Elizalde's Conjecture 6.2 ≈ 52 and Chen–Lin's Problem 6.2 ≈ 58.

| Layer | Score | Typical effort | Reference examples |
| --- | --- | --- | --- |
| 1 | 1–20 | Textbook exercises | — |
| 2 | 21–40 | Hours to days for a strong competitor | Hard olympiad problems |
| 3 (low / medium / high) | 41–47 / 48–53 / 54–60 | Weeks to months for a strong PhD student or an expert | Problems posed at the end of papers; problem-column and Kourovka-type problems |
| 4 (low / medium / high) | 61–67 / 68–73 / 74–80 | Months to years for experts, or large computations | R(4,5) = 25; nonexistence of a projective plane of order 10 |
| 5 (low / medium / high) | 81–87 / 88–93 / 94–100 | Open for decades; breakthroughs by top teams | Sensitivity conjecture; four colour theorem; bounded prime gaps |
| 6 (low / medium / high) | 101–107 / 108–113 / 114–120 | Central problems open for 50–100+ years up to Millennium level | Mordell conjecture; Fermat's Last Theorem; Poincaré conjecture |
