# Complete mixability of random digit series

**Yitzchak Shmalo** · Preprint · December 2026

[Read the paper](paper/paper.pdf) · [LaTeX source](paper/paper.tex) · [References](paper/references.bib)

A probability law is *n*-completely mixable if *n* random variables with that law can have a constant sum. For independent Bernoulli digits of parameter *p* in an integer base *b* ≥ 3, we show that the law of

$$
X_{b,p}=(b-1)\sum_{j\ge1} b^{-j}B_j
$$

is *n*-completely mixable when $(n-1)\min(p,1-p)\ge b$. No finite convolution power has an absolutely continuous part. With fair digits, the exact orders are the even numbers and the integers greater than *b*. In particular the Cantor law admits two copies and every number of copies from four onward.

The construction propagates a rounding error from one column of digits to the next while keeping the digits within each row independent. The paper extends the argument to vector digits and characterizes the orders for a family of simplex laws, including the uniform Sierpiński triangle law.

With varying digit probabilities, two atomless laws can have full support on the unit interval, the same mean and likelihood ratios arbitrarily close to one. One admits a constant-sum coupling for every order from three onward. The other admits none.

## Companion preprint

[Constant sums of random digit series with prescribed row laws](companion/paper.pdf) classifies all orders for uniform alphabets of two through five affinely independent points in every integer base. It also gives exact tests for two families with larger alphabets and for a grid of biased binary laws.

[Proof arrays, verification programs and recorded results](companion/README.md)

## Checks

Both programs use the Python standard library. Run them from the repository root with Python 3.10 or later.

```text
python code/check_digits.py
python code/check_nearby.py
```

- [Digit rounding and simplex counts](code/check_digits.py) includes a seeded simulation and an infeasible control. [Recorded output](code/check_digits.txt)
- [Changing digit probabilities](code/check_nearby.py) tests the pair couplings, mean and likelihood-ratio bounds, and the isolated-error obstruction using exact rational arithmetic. [Recorded output](code/check_nearby.txt)

Finite computations check examples and identities. The paper gives the proofs and describes the use of AI systems and the scope of the prior reviews.

## Build

Compile `paper/paper.tex` in its directory with a current TeX distribution and BibTeX, or use `tectonic paper.tex`. The diagrams are drawn in LaTeX. The final notation table links to definitions.
