# Certified Lower Bound Improvement for $C_{3b}$ (Kakeya-Type Sum-Difference Constant)

## Main Result

Using the entropy formulation of the Kakeya-type sum-difference constant $C_{3b} = SD(\{0, 1, \infty\}; -1)$ ([GR2019]):
$$C_{3b} = \sup_{(X, Y)} \frac{H(X - Y)}{\max(H(X),\, H(Y),\, H(X + Y))},$$
we construct an explicit 15-point symmetric rational probability law $(X, Y)$ supported on
$$\{(x, y) \in \{-3, -2, -1, 0, 1, 2, 3, 4\}^2 : x + y \in \{0, 1\}\}$$
with common denominator $10^{75}$ (`witness_15pt.json`) that strictly improves the live `[MI2026]` 13-point lower bound:

- **Certified lower bound:**
  $$C_{3b} > \frac{17789888414206935498051938874772894751100085774683103512618163097637413009}{10^{73}}$$
  $$= 1.7789888414206935498051938874772894751100085774683103512618163097637413009$$
- **Exact enclosure of `witness_15pt.json`:**
  $$1.778988841420693549805193887477289475110008577468310351261816309763741300992\ldots$$
- **Exact enclosure of `[MI2026]` (13 points, denominator $10^{36}$):**
  $$< 1.778988841420693549805193887477289434416066785870268133201048179037478760511$$
- **Certified strict gain over `[MI2026]`:** $> 4.0693941791 \times 10^{-35}$ (35th decimal place).
- **Strict gain over the exact 13-point 1D-path supremum** ($1.778988841420693549805193887477289475110008577468310351261816309763675123504\ldots$): $> 6.6177 \times 10^{-68}$ (68th decimal place), obtained by adding the symmetric tail pair $(-3, 4)$ and $(4, -3)$.

## Structural Properties

1. **Exact symmetry:** $P(X = x, Y = y) = P(X = y, Y = x)$ for all $(x, y)$, so $H(X) = H(Y)$ identically.
2. **Strict difference-injectivity:** For $x + y = 0$, $x - y = 2x \in \{-6, -4, -2, 0, 2, 4, 6\}$ (even); for $x + y = 1$, $x - y = 2x - 1 \in \{-7, -5, -3, -1, 1, 3, 5, 7\}$ (odd). All 15 values of $x - y$ are strictly distinct, so $H(X - Y) = H(X, Y)$.
3. **Exact normalization and positivity:** All 15 integer numerators are strictly positive (`min = 68977486`) and sum to $10^{75}$.

## Verification

Run the standalone, zero-dependency, zero-float Python 3 stdlib verifier:

```bash
python3 -W error verify_c3b.py
```

The verifier performs:
- Self-AST audit confirming zero `float` literals, zero `float()` calls, and zero banned numeric imports (`math`, `decimal`, `numpy`, `scipy`, `mpmath`).
- SHA-256 check on `witness_15pt.json` (`b219c8720151e417373fb447edb6b6150d946007a9367dda205edb24dff1b1a3`).
- Outward-rounded dyadic ($2^{-320} \approx 4.7 \times 10^{-97}$) integer logarithm enclosures via range reduction to $[2/3, 4/3]$ and exact integer `atanh` series with rigorous geometric tail bounds.
- Independent outward-rounded upper enclosure of `[MI2026]`'s 13-point law and exact `Fraction` inequality check `ratio_lo > CLAIMED_LB > mi2026_ub`.
- 8/8 planted-error negative controls (`corrupt_sum`, `zero_weight`, `negative_weight`, `duplicate_point`, `break_symmetry`, `break_diff_injectivity`, `inflated_claim`, `corrupt_sha256`), all strictly rejected.
- Runtime: ~7 ms with zero warnings under `python3 -W error`.

## Upper Bound Note

We also tested upper-bound improvements over `[Eri3b2026]` ($1002539/550576 = 1.820891212112406\ldots$):
- Pure-Shannon LPs on three 6-variable Step-4 extensions of $Q_7$ (`Q8-A`, `Q8-B`, `Q8-C`, up to 803 flats / 563 orbits) all hit the exact pure-Shannon barrier $122/67 = 1.820895522388\ldots$.
- On $Q_{7A}$ (67 flats), full 5-variable Matúš $M_k$ and Csirmaz $C_k$ cutting planes saturated at $1002539/550576$ with zero remaining violated cuts.
- Expanding $Q_7$ to 326 flats (145 orbits) with 12 rounds of vectorized Matúš/Csirmaz cutting planes also remained at $1002539/550576$.

## Files

- `witness_15pt.json`: Exact 15-point rational law (SHA-256 `b219c8720151e417373fb447edb6b6150d946007a9367dda205edb24dff1b1a3`).
- `verify_c3b.py`: Standalone zero-float Python 3 stdlib verifier (7 ms, 8/8 negative controls).
- `README.md`: This summary.
