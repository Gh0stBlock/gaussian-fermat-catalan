# A primitive Gaussian Fermat-Catalan identity

In the Gaussian integers $\mathbb Z[i]$, a square plus a seventh power can equal a cube even when the three bases are pairwise coprime. Here is one explicit example.

$$
\bigl(w(1-i)\bigr)^2+(bi)^7=(ai)^3,
$$

where $w=1{,}451{,}071{,}247{,}740{,}792$, $b=26{,}823$, and $a=24{,}216{,}156{,}455$.

### Proof

The arithmetic behind the example is the integer identity

$$
2\cdot 1{,}451{,}071{,}247{,}740{,}792^2+26{,}823^7
=24{,}216{,}156{,}455^3.
$$

Multiplying by $-i$ gives the displayed Gaussian equality, since $(1-i)^2=-2i$ and $i^7=i^3=-i$. The integers $a,b,w$ have pairwise gcd 1. Their integer Bézout identities also hold in $\mathbb Z[i]$. The only extra prime factor to check is $1-i$, which divides neither of the odd integers $a,b$. Thus the three Gaussian bases are pairwise coprime. Each has norm greater than 1. The exponents satisfy $1/2+1/7+1/3=41/42<1$.

### How the example was found

Fred W. Helenius's example starts from $5^3+3^7=2\cdot34^2$. Its elliptic curve $y^2=x^3-30x+272$ gives a twist of the Klein quartic. At the rational point $(4:-20:1)$ the reduced value of $j/1728$ has a cube numerator and a seventh-power denominator. Their difference is twice a square. The calculation uses the quartic model in equation (7.4) and the invariants in Lemma 7.7 of [Poonen, Schaefer and Stoll](https://math.mit.edu/~poonen/papers/pss.pdf).

### Reproduce

From this directory, with Python 3.8 or later, run:

```sh
python3 verify.py
python3 derive.py
```

[verify.py](verify.py) checks the identity and the three Gaussian gcds using only integer arithmetic. [derive.py](derive.py) recovers the reduced fraction from the quartic point using the Python standard library.

[Main.lean](Main.lean) proves the equality, the three Bézout identities, the nonunit conditions and the exponent inequality. To replay it with Lean 4.33.1, run the following commands from this directory with Git and Elan installed:

```sh
git clone https://github.com/leanprover-community/mathlib4.git
git -C mathlib4 checkout 0df444a360eaa60ab8c11dca51a86af692955474
(cd mathlib4 && lake exe cache get && lake env lean ../Main.lean)
```

The joint theorem `GaussianCatalan.primitive_gaussian_fermat_catalan` uses `propext`, `Classical.choice` and `Quot.sound`.

### Comparison with earlier examples

Even though all three powered terms lie on the imaginary axis, this identity cannot be obtained by rotating an ordinary integer Fermat-Catalan solution. In such a solution, the absolute value of every term is an integer perfect power. Here the first term has absolute value $2w^2=2^7m^2$, where $m=181{,}383{,}905{,}967{,}599$ is odd. Any perfect-power exponent greater than one would have to divide 7. A seventh power would require $m$ itself to be a seventh power, whereas $108^7<m<109^7$.

For Gaussian examples, compare the sorted squared magnitudes of the **powered terms**. They survive conjugation, multiplication by units, changes of side and rewriting a term with a different exponent. An independent calculation found no match among 16 Gaussian representatives and seven additional entries attributed to Singh on Pegg's page. It also recovers the quartic invariant by a different computation. Run `python3 -I compare.py` to reproduce the comparisons. [Independent checker](compare.py) · [Earlier examples](https://math.stackexchange.com/questions/69291/complex-solutions-for-fermat-catalan-conjecture)

### Context and attribution

Ed Pegg Jr. offered US $10 for each new example or class. The three base norms distinguish this identity from the examples on his page and in his Math Stack Exchange discussion, even after permuting the bases, multiplying by units or conjugating. Historical priority and any award remain to be confirmed. [Pegg's original challenge](https://www.mathpuzzle.com/Gaussians.html) · [Pegg's question and the earlier examples](https://math.stackexchange.com/questions/69291/complex-solutions-for-fermat-catalan-conjecture)

Published by [Gh0stBlock](https://github.com/Gh0stBlock). The search, independent arithmetic checks and Lean formalization were carried out with OpenAI Codex.
