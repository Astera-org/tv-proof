"""Check the rational bounds in the transcendence argument."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "angle-proof"))
from cell import isolate


def main():
    _, _, spacing = isolate()
    score = spacing / 2
    check_neighbors(score / 55)
    print("Score", score)
    print("PASS root isolation and rational bounds")


def check_neighbors(x):
    a, b = 14932337509189219959800330632, 816845189616206158731373386577
    c, d = 257320010621393104482857713, 14076202921259093450177356200
    if not (a < x * b and x * d < c):
        raise ArithmeticError("Root outside the rational bounds")
    if b * c - a * d != 1 or b + d <= 8 * 63505**6:
        raise ArithmeticError("Insufficient denominator bound")


if __name__ == "__main__":
    main()
