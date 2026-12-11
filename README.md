# Binius Binary-Tower Linear Operator XOR Circuits

Four algebraically verified, zero-NOT, 2-input XOR straight-line programs (SLPs) for linear operators over the Wiedemann / Fan–Paar binary tower $T_k = \mathbb{F}_{2^{2^k}}$ defined recursively by $X_k^2 + X_{k-1} X_k + 1 = 0$ ($X_0 = 1$), as used in Binius and FRI-Binius binary-field proof systems (Diamond & Posen, ePrint 2023/1784; Diamond & Posen, ePrint 2024/504).

## Summary of Verified Circuits

| Circuit File | Linear Operator | Dims | Naive Matrix XORs | Verified XOR Gates | Gate Depth | Reduction vs. Naive | Trade-Off Notes |
|---|---|---:|---:|---:|---:|---:|---|
| `circuits/binius_t7_to_ghash_2854_d7.slp` | Canonical isomorphism $\psi: T_7 \xrightarrow{\sim} \mathbb{F}_2[z]/(z^{128}+z^7+z^2+z+1)$ | $128 \times 128$ | `8,010` | **`2,854`** | **`7`** | **`2.81x`** | Matches minimum row-weight depth bound $d \ge 7$ (max row weight 75); smallest in this release |
| `circuits/binius_sq_t7_493_d7.slp` | Tower squaring $\operatorname{Sq}: x \mapsto x^2$ in $T_7 = \mathbb{F}_{2^{128}}$ | $128 \times 128$ | `1,917` *(recursive: `769`)* | **`493`** | **`7`** | **`3.89x`** *(`-276` vs. rec.)* | Matches minimum depth $d \ge 7$ (max row weight 128); `-276` XORs vs. direct recursive Fan–Paar/Diamond–Posen squaring (`769` XORs) |
| `circuits/binius_subspace_w6_t6_472_d8.slp` | Lin–Chung–Han subspace vanishing poly $W_6(x)$ over $T_6 = \mathbb{F}_{2^{64}}$ | $64 \times 64$ | `1,285` | **`472`** | `8` | **`2.72x`** | Smallest gate count for $W_6$ in this release (`-1 XOR, +1 GD` vs. `473 @ d7`) |
| `circuits/binius_subspace_w6_t6_473_d7.slp` | Lin–Chung–Han subspace vanishing poly $W_6(x)$ over $T_6 = \mathbb{F}_{2^{64}}$ | $64 \times 64$ | `1,285` | `473` | **`7`** | **`2.72x`** | Lowest depth for $W_6$ in this release (`+1 XOR, -1 GD` vs. `472 @ d8`) |

> **Scope & Prior-Art Note:** Prior binary-field SNARK implementations (such as Irreducible's `binius` / `binius64` and hardware GFNI basis converters) typically convert between tower and flat/GHASH bases using byte-level lookup tables, 8x8 GFNI affine matrices (`VGF2P8AFFINEQB`), or recursive quadratic-extension basis trees rather than publishing explicit bit-level 2-input XOR SLPs. No claims of global minimum gate count are made; counts reflect the smallest verified circuits in this release.

## Independent Verification

Run the standalone zero-dependency Python verifier (verifies exact linear matrix identity over $\mathbb{F}_2$, gate/depth tallies, zero unused gates, and full multiplicative isomorphism $\psi(a \cdot_{T_7} b) = \psi(a) \cdot_{\text{GHASH}} \psi(b)$):

```bash
sha256sum -c SHA256SUMS
python3 verify_binius_linear.py
```

## References

- **B. Diamond & J. Posen** (2023), *Succinct Arguments over Towers of Binary Fields*, IACR ePrint 2023/1784.
- **B. Diamond & J. Posen** (2024), *Polylogarithmic Proofs for Multilinears over Binary Towers (FRI-Binius)*, IACR ePrint 2024/504.
- **D. Wiedemann** (1988), *An Iterated Quadratic Extension of GF(2)*, Fibonacci Quarterly 26(4); **J. Fan & C. Paar** (1997), *On Efficient Inversion in Tower Fields of Characteristic Two*, IEEE ISIT.
- **S.-J. Lin, W.-H. Chung & Y. S. Han** (2014), *Novel Polynomial Basis and Its Application to Reed-Solomon Erasure Codes*, FOCS 2014.

## License

MIT License (see `LICENSE`).
