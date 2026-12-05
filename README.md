# Thomson problem in a disk

Where should N equal point charges sit inside a disk so that their total electrostatic energy is as small as possible?

- **Energy:** E = sum over all pairs of 1/distance.
- **Constraint:** every charge lies in the closed unit disk.

This repository holds an independent search against the published record table, the configurations it found, and a standalone checker for any of them.

**Records compared against**

- Amore and Zarate, "Thomson problem in the disk" ([arXiv 2307.15683](https://arxiv.org/abs/2307.15683)), data on [Zenodo 10.5281/zenodo.8193226](https://zenodo.org/records/8193226) (`supplementaldata.tar`, md5 `fe3563d5a07c94da3e032b5021b5c4ac`). It gives coordinates for every N up to 330.
- The only follow-up, [arXiv 2609.20777](https://arxiv.org/abs/2609.20777) (Sep 2026), which reports lower energies at N = 60, 61, 92 and 99.

## Results (N = 15–100; December 2026)

> **Correction (4 December 2026).** An earlier version of this repository reported lower minima than the published records at 18 sizes (41, 51, 54, 55, 58, 64, 65, 66, 71, 72, 76, 77, 82, 83, 85, 86, 89, 93). **They are not real.** Those gains came from comparing against published configurations that our quasi-Newton polish had not fully relaxed. Finishing both sides with Newton's method (exact Hessian, `search/newton_disk.py`) brings every one of them to the same energy as the published configuration. The same applies to my earlier statement that arXiv 2609.20777's N = 99 configuration is a new minimum: it is the 2023 configuration, relaxed further.

**Every published record was reproduced, and none was improved.** At all 86 sizes the search found the published arrangement: the same number of rim charges and, after both are relaxed to a true minimum, the same energy. Where both converge fully (68 sizes), the energies agree to within 1.1 × 10⁻¹²; at the other 18, where the minimum is so flat that one side stops short, to within 8 × 10⁻¹⁰.

**On arXiv 2609.20777.** Its lower energies at N = 60, 61, 92 and 99 are all what you get by relaxing the 2023 coordinates more tightly (the published files are slightly under-converged, by up to 3 × 10⁻⁷). They are the same arrangements, not new ones.

**N = 70–200, random starts.** A separate search that used no published coordinates as seeds reached the published energy (within 10⁻⁶) at 123 of 131 sizes. Wherever it looked lower, full Newton relaxation of both sides removed the difference, except at N = 105, where the published file does not relax cleanly to a minimum; that case is unresolved.

The full table is `results/disk_thomson_results.csv`: the energy of each published file, the published configuration and ours each relaxed to a minimum with Newton's method, their difference, and the largest remaining gradient component on each side.

**Lesson.** On this landscape, differences below about 10⁻⁷ mean nothing until both configurations are converged to machine precision. Comparing two configurations with an optimizer that stops early can manufacture improvements.

## Check it yourself

```
python verify.py configs/disk_N85.txt
```

`verify.py` uses only the Python standard library. It computes the energy in 40-digit decimal arithmetic from the coordinates exactly as written. Charges within 10⁻¹² of the circle are placed exactly on it, and every other charge is confirmed strictly inside. Every number above was produced this way.

## Files

- `configs/disk_N<N>.txt`: the configuration found for each N, relaxed with Newton's method, one `x y` line per charge.
- `results/disk_thomson_results.csv`: one row per N. Columns:
  - `E_2023_file`: energy of the published coordinates as given.
  - `E_2023_newton`: the published configuration relaxed to a minimum with Newton's method.
  - `E_ours_newton`: this search's configuration, relaxed the same way.
  - `diff`: `E_ours_newton` − `E_2023_newton`.
  - `max_grad_2023`, `max_grad_ours`: largest remaining gradient component (below 10⁻⁹ means fully converged).
- `search/disk_bh2.py`: the search. Basin hopping, in which charges are repeatedly kicked and then relaxed to the nearest minimum. Charges are written in polar form with the radius limited to [−1, 1], so the optimizer moves them onto the rim by itself and the number of rim charges is not fixed in advance. Each N gets one chain started from the published configuration and two from random starts, 150 kicks each. A final polish holds the rim charges on the circle.
- `search/disk_bh_v1.py`: the first version, which fixes the rim count in advance. Used for N = 15–37.
- `search/newton_disk.py`: Newton's-method finisher with the exact gradient and Hessian, used for every comparison above.
- `verify.py`: the checker.

## Status

The published coordinates are not redistributed here; get them from Zenodo.

The search code and checker were written with Claude (Anthropic) and run under my direction. The numbers above come from the checker, not from the search.

Jonny Nadeau · [nadeaujonny.github.io](https://nadeaujonny.github.io)
