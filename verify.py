"""Independent checker for Thomson-problem configurations in the unit disk.

Reads a file of "x y" lines, one charge per line, and prints the energy
E = sum over pairs of 1/distance, computed in 40-digit decimal arithmetic.

Charges within 1e-12 of the unit circle are treated as rim charges and scaled
exactly onto it; every other charge must lie strictly inside the disk, or the
script stops with an error. Uses only the Python standard library.

    python verify.py configs/disk_N54.txt
    python verify.py configs/*.txt
"""
import sys
from decimal import Decimal, getcontext

getcontext().prec = 40
RIM_TOL = Decimal("1e-12")


def read_points(path):
    pts = []
    with open(path) as fh:
        for line in fh:
            if line.strip():
                x, y = line.split()[:2]
                pts.append((Decimal(x), Decimal(y)))
    return pts


def check(pts):
    snapped, rim, inner_max = [], 0, Decimal(0)
    for x, y in pts:
        r = (x * x + y * y).sqrt()
        if abs(r - 1) < RIM_TOL:
            snapped.append((x / r, y / r))
            rim += 1
        elif r < 1:
            snapped.append((x, y))
            inner_max = max(inner_max, r)
        else:
            raise ValueError(f"charge outside the disk at radius {r}")
    energy = Decimal(0)
    for i, (xi, yi) in enumerate(snapped):
        for xj, yj in snapped[i + 1:]:
            dx, dy = xi - xj, yi - yj
            energy += 1 / (dx * dx + dy * dy).sqrt()
    return energy, rim, inner_max


if __name__ == "__main__":
    for path in sys.argv[1:]:
        pts = read_points(path)
        e, rim, inner = check(pts)
        print(f"{path}: N = {len(pts)}, rim = {rim}, largest interior radius = {inner:.6f}, E = {e:.15f}")
