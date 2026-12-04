# Thomson problem in a disk

Where should N equal point charges sit inside a disk so that their total electrostatic energy is as small as possible?

- **Energy:** E = sum over all pairs of 1/distance.
- **Constraint:** every charge lies in the closed unit disk.

This repository holds a search against the published record table, the best configurations it found, and a standalone checker for any of them.

**Records compared against**

- Amore and Zarate, "Thomson problem in the disk" ([arXiv 2307.15683](https://arxiv.org/abs/2307.15683)), data on [Zenodo 10.5281/zenodo.8193226](https://zenodo.org/records/8193226) (`supplementaldata.tar`, md5 `fe3563d5a07c94da3e032b5021b5c4ac`). It gives coordinates for every N up to 330.
- The only follow-up, [arXiv 2609.20777](https://arxiv.org/abs/2609.20777) (Sep 2026), which reports lower energies at N = 60, 61, 92 and 99.

## Results so far (N = 15–100; December 2026)

**Every record was matched.** The search reached the published energy at all 86 sizes tried and was never worse by more than 2 × 10⁻¹¹, which is rounding level.

**Lower minima at 18 sizes.** Each is a different arrangement from the published one: the sorted distances of the interior charges from the centre differ by 4 × 10⁻⁵ to 2.5 × 10⁻³. Each beats the published configuration even after that configuration has been relaxed further with the same code.

| N | charges on the rim | energy (this repo) | lower than the published configuration by |
|---|---|---|---|
| 41 | 30 | 949.8515804042 | 2.4 × 10⁻⁹ |
| 51 | 35 | 1523.2091960777 | 8.1 × 10⁻⁹ |
| 54 | 36 | 1722.6842268868 | 6.7 × 10⁻⁸ |
| 55 | 37 | 1791.9736685654 | 3.2 × 10⁻⁹ |
| 58 | 38 | 2008.0682086172 | 6.2 × 10⁻⁹ |
| 64 | 41 | 2478.9809738249 | 2.6 × 10⁻⁹ |
| 65 | 42 | 2562.5684588530 | 2.1 × 10⁻⁹ |
| 66 | 42 | 2647.4780506138 | 5.2 × 10⁻⁹ |
| 71 | 44 | 3093.5795974017 | 2.1 × 10⁻⁸ |
| 72 | 45 | 3187.0853661997 | 5.7 × 10⁻⁸ |
| 76 | 47 | 3575.2077399575 | 1.3 × 10⁻⁸ |
| 77 | 47 | 3675.7938152291 | 1.9 × 10⁻⁹ |
| 82 | 49 | 4200.5465154753 | 4.5 × 10⁻⁸ |
| 83 | 49 | 4309.8590222549 | 1.1 × 10⁻⁸ |
| 85 | 50 | 4532.7613222110 | 1.2 × 10⁻⁷ |
| 86 | 51 | 4646.3750800598 | 2.0 × 10⁻⁹ |
| 89 | 52 | 4995.9138751611 | 9.6 × 10⁻⁹ |
| 93 | 54 | 5482.1252667876 | 7.3 × 10⁻⁹ |

These gains are very small, a relative change of 10⁻¹² to 4 × 10⁻¹¹. The landscape has many nearly equal minima, and these are slightly lower neighbours of the published ones. They are the same size as the improvements reported in arXiv 2609.20777.

**On arXiv 2609.20777.** Its lower energies at N = 60, 61 and 92 match what you get by relaxing the 2023 coordinates more tightly. The published file is slightly under-converged, by up to 3 × 10⁻⁷ at N = 92. So they are the same arrangements, not new ones. Its N = 99 configuration is a genuinely different, lower minimum, and this search finds it too (E = 6254.8302908307).

The full table, with the energy of each published file, the re-relaxed published configuration, and this search's best, is `results/disk_thomson_results.csv`.

## Check it yourself

```
python verify.py configs/disk_N54.txt
```

`verify.py` uses only the Python standard library. It computes the energy in 40-digit decimal arithmetic from the coordinates exactly as written. Charges within 10⁻¹² of the circle are placed exactly on it, and every other charge is confirmed strictly inside. Every number above was produced this way.

## Files

- `configs/disk_N<N>.txt`: the best configuration found for each N, one `x y` line per charge.
- `results/disk_thomson_results.csv`: one row per N. Columns:
  - `E_2023_file`: energy of the published coordinates.
  - `E_2023_repolished`: the same configuration relaxed further.
  - `E_ours`: this search's best.
  - `gain_vs_repolished`: how much lower `E_ours` is.
  - `structure_diff`: 0 when the two configurations are the same arrangement.
- `search/disk_bh2.py`: the search. Basin hopping, in which charges are repeatedly kicked and then relaxed to the nearest minimum. Charges are written in polar form with the radius limited to [−1, 1], so the optimizer moves them onto the rim by itself and the number of rim charges is not fixed in advance. Each N gets one chain started from the published configuration and two from random starts, 150 kicks each. A final polish holds the rim charges on the circle.
- `search/disk_bh_v1.py`: the first version, which fixes the rim count in advance. Used for N = 15–37.
- `verify.py`: the checker.

## Status

Searching continues for N = 101–200; this README will be updated. The published coordinates are not redistributed here; get them from Zenodo.

The search code and checker were written with Claude (Anthropic) and run under my direction. The numbers above come from the checker, not from the search.

Jonny Nadeau · [nadeaujonny.github.io](https://nadeaujonny.github.io)
