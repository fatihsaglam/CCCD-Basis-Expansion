# lean_proofs

Machine-checked proofs (Lean 4 + Mathlib) of the results in Section 4 of the manuscript
(see Appendix A.3, Table 2).

| File | Results |
|---|---|
| `LeanProofs/Separation.lean` | prop:separation (strict monotonicity, no maximiser) |
| `LeanProofs/Properties.lean` | prop:locality, prop:extrapolation, lem:pure + P-CCCD separation, prop:radius (analytic core), prop:invariance (distances) |
| `LeanProofs/RaoRSS.lean` | prop:mars (Rao score = drop in RSS) |
| `LeanProofs/RadiusProb.lean` | prop:radius part 1 with the independence product formula (`radius_tail_prob`) |

## Build

```
lake exe cache get   # once, downloads compiled Mathlib
lake build
```

Each file ends with `#print axioms ...`; the output must list only
`propext`, `Classical.choice`, `Quot.sound` (no `sorryAx`).

Toolchain: `leanprover/lean4:v4.37.0-rc2`, Mathlib `v4.37.0-rc2` (see `lean-toolchain`, `lakefile.toml`).

## Gaps (stated in the paper)

* prop:invariance — only invariance of standardised distances is formal; the step to predictions is argued in the text.
