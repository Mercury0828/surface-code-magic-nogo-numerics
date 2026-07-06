# Conversion-polymer entropy probe (surface-code magic no-go, Appendix D)

Code and data accompanying the paper
**"A conditional no-go for resource-free magic-axis measurement on a static surface code"**
(J. Shen, H. Zhong).

This repository reproduces the spatial-strip proxy numbers in **Appendix D** of the paper: the self-avoiding-walk (SAW)
connective constant `mu_perp(d)` on width-`w=d` square-lattice strips and the induced proxy critical activity
`z_c(d) = 1 / mu_perp(d)`.

## What it computes

For each code distance `d in {3, 5, 7, 9}`, `c5_probe.py` deterministically enumerates all self-avoiding walks of each
length up to `n_max` from a fixed origin on a width-`w=d` square-lattice strip, and estimates the connective constant as
the mean of the last three finite-length ratios `c_{n+1}/c_n`. This is the spatial-slice **proxy** for the entropy scale
of the conversion-polymer gas; it is explicitly **not** the operative spacetime connective constant.

## Reproduce

```
python3 c5_probe.py
```

Pure Python standard library, no dependencies, deterministic (no randomness). Runtime: a few seconds on a laptop. The
printed output (saved in [`results.txt`](results.txt)) reproduces

| d | w | n_max | mu_perp(d) | z_c = 1/mu_perp |
|---|---|-------|------------|-----------------|
| 3 | 3 | 20    | 1.9180     | 0.5214          |
| 5 | 5 | 18    | 2.2320     | 0.4480          |
| 7 | 7 | 17    | 2.4072     | 0.4154          |
| 9 | 9 | 16    | 2.4767     | 0.4038          |

with the `w -> inf` square-lattice reference `mu_SAW ~= 2.63816`.

## Scope

The enumeration fixes a lower-dimensional entropy scale and shows that local positivity (`z <= 1`) does not by itself put
the accepted activity below `z_c`. It does not compute the operative spacetime threshold and does not settle the
line-tension conjecture, which the paper states as an open problem.

## Files

- `c5_probe.py` — the enumeration script (single, self-contained file).
- `results.txt` — the script's output.

## License

MIT License (see `LICENSE`).
