# Small and large square values in Sun's A283366

[OEIS A283366](https://oeis.org/A283366) (Zhi-Wei Sun, 2017) counts the ways to write $2n+1 = x^2 + y^2 + 2z^2$ with integers $x, y, z$ such that $h = 2x + y + z$ is a square or a power of two. Sun conjectured that $a(n) > 0$ for every $n \ge 0$, and that $a(n) = 1$ exactly at the thirteen indices 19, 32, 47, 115, 200, 974, 1271, 2240, 2549, 3185, 4865, 9254, 15881. The conjecture remains open.

This note proves:

- **An exact formula.** $a(n) = \sum_h (1 + \mathbf 1_{11 \mid h})\, R(11(2n+1) - 2h^2)$, where $R(d)$ counts pairs of positive odd $(u,v)$ with $u^2 + 11v^2 = 4d$.
- **Theorem 1.** Among odd $m \in [X, 2X]$, at most $O_\varepsilon(X^{3/4+\varepsilon})$ have fewer than $X^{1/4-\varepsilon}$ distinct admissible squares $h$. For any $L(X) \to \infty$, almost all $m$ have arbitrarily many admissible $h = w^2$ with $w \le L(X)\log X$.
- **Theorem 2.** For every $0 < \eta < 1$, at least $X^{1-\eta}$ odd $m \in [X, 2X]$ have two or more representations, yet every admissible $h$ is a square exceeding $c_\eta (\log X)^2 \log\log X$ and none is a power of two. So no argument using only small squares and arbitrary powers of two can reach every input.
- **Finite results to $n = 10^8$.** No zeros, and the singletons are exactly Sun's thirteen. With squares alone there are 7 zeros and 54 singletons, the last at $n = 295\,964$. Adding just $h = 2, 8$ to the squares gives a representation at every index; adding $2, 8, 32, 128$ keeps zero / one / at least two unchanged at every index; both sets are the unique minimal ones.

[Read the note (PDF)](paper/a283366-square-values.pdf)

## Files

| Path | Contents |
| --- | --- |
| `paper/a283366-square-values.tex`, `.pdf` | The note |
| `code/verify.cpp` | All finite checks: formula (1) against direct enumeration, zeros and singletons, the Section 8 claims |
| `code/verify-output-1e8.txt` | Output of `./verify 100000000` |
| `code/SHA256SUMS` | Checksum of `verify.cpp`, as stated in the note |

## Reproduce

```sh
cd code
g++ -O3 -std=c++17 verify.cpp -o verify      # add -fopenmp to use all cores
./verify 100000000                           # about 10 s, 1.1 GB of memory
```

Compile the note with `pdflatex` (run twice) in `paper/`.

## Archive

Zenodo: [10.5281/zenodo.25125825](https://doi.org/10.5281/zenodo.25125825)

## License

CC BY 4.0, the same as the Zenodo record.
