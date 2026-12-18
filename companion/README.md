# Constant sums of random digit series with prescribed row laws

**Yitzchak Shmalo** · Research preprint · December 2026

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Earlier paper](../paper/paper.pdf)

Which numbers of rows allow you to couple random digit series so that their sum is always the same? Digits along each row must remain independent. The dependence is between rows.

For a uniform alphabet of $m$ affinely independent vertices, the paper gives an exact answer for $2\le m\le 5$ in every integer base $b\ge2$. For example, five vertices in base three allow five rows, then every number of rows from eight onward. Six and seven fail.

## Using the test

For the desired order $n\ge2$ start at $t_0=0$ and iterate $t_j=(n+bt_{j-1})\bmod m$ until a state repeats. Let $H$ be the largest $(-t_j)\bmod m$, using residues from $0$ to $m-1$.

For $2\le m\le5$ the order works if $m$ divides $n$. Otherwise it works precisely when all three inequalities hold.

$$
n\ge m,\qquad n>b,\qquad n>(b-1)H.
$$

For larger alphabets the paper proves bounds and identifies two divisibility cases with exact tests. It also treats biased binary digits, unequal row laws and other weight sequences.

## Verifying the small-alphabet proof

Use Python 3.11 or later with assertions enabled. Each script uses only the standard library. Run these commands in this directory.

```text
python -I -B lift.py
python -I -B coverage.py
python -I -B reserve.py
python -I -B grid.py
python -I -B simplex.py
```

Each command writes JSON to standard output. The links below give the recorded results. The small-alphabet theorem uses the exact integer check in the first row. The other four programs supply additional tests.

| Program | What it checks | Output |
| --- | --- | --- |
| [lift.py](lift.py) with [arrays.txt](arrays.txt) | All 32 weighted lists in Appendix C. The program counts 735 arrays, 13,199 rows and 36,132 word identities. | [lift.json](lift.json) |
| [coverage.py](coverage.py) | The division into cases through base 1,600, including 15,990 nonzero residues. | [coverage.json](coverage.json) |
| [reserve.py](reserve.py) | Inequalities for reserved rows in 6,515 parameter pairs, and 800 weighted placements in the eleven-row example. | [reserve.json](reserve.json) |
| [grid.py](grid.py) | Two-column feasibility in 38,080 cases, with additional labelled checks. | [grid.json](grid.json) |
| [simplex.py](simplex.py) | Residue orbits for 52,060 orders and explicit common permutations in small constructions. | [simplex.json](simplex.json) |

Appendix C explains how one starting array distribution and one increment distribution serve infinitely many bases. The proof is computer-assisted. The preprint has not been peer reviewed. Its final page describes the contributions of AI systems, funding and disclosures.

## Typesetting

Run `tectonic paper.tex` here. All six figures are drawn in the source. The bibliography is included.
