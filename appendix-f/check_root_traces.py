"""Independently enumerate both traces in the archived Hermitian coroot basis."""

import argparse
import ast
import re
from itertools import combinations, product
from pathlib import Path


def source_coroots(path):
    level = path.read_text(encoding="utf-8")
    tables = []
    for name in ("simpleA", "simpleB"):
        block = re.search(rf"def {name}\b[^\n]* := !(\[.*?\]\])", level, re.S)
        assert block is not None
        rows = ast.literal_eval(block[1].replace("!", ""))
        assert len(rows) == 4 and all(len(r) == 8 for r in rows)
        tables.append(rows)
    # The magnetic factor is index 0. The E6 factors are indices 1, 2, 3.
    return [table[i] for i in (1, 2, 3) for table in tables]


def adjoint_weights(coroots):
    roots = []
    for i, j in combinations(range(8), 2):
        for signs in product((2, -2), repeat=2):
            v = [0] * 8
            v[i], v[j] = signs
            roots.append(tuple(v))
    assert len(roots) == 112
    roots.extend(v for v in product((1, -1), repeat=8) if v.count(-1) % 2 == 0)
    assert len(roots) == len(set(roots)) == 240
    assert all(tuple(r) in roots for r in coroots)
    weights = []
    for root in roots + [(0,) * 8] * 8:
        # Both root and coroot coordinates were doubled in the archive.
        nums = [sum(x * y for x, y in zip(root, h)) for h in coroots]
        assert all(n % 4 == 0 for n in nums)
        weights.append([n // 4 for n in nums])
    return weights


def cubic_weights():
    diag = [(1, -1, 0), (0, 1, -1)]
    slots = range(3)
    weights = []
    for block, left, right in product(slots, repeat=3):
        weight = []
        for slot, h in product(slots, diag):
            eig = (h[left] if slot == block else 0)
            eig -= h[right] if slot == (block + 1) % 3 else 0
            weight.append(eig)
        weights.append(weight)
    assert len(weights) == 27
    return weights


def gram(weights):
    return [
        [sum(w[i] * w[j] for w in weights) for j in range(6)]
        for i in range(6)
    ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level_file", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent / "OM5" / "BundleLevel.lean")
    e8 = gram(adjoint_weights(source_coroots(parser.parse_args().level_file)))
    cubic = gram(cubic_weights())
    for i, j in product(range(6), repeat=2):
        a2 = (2 if i == j else -1) if i // 2 == j // 2 else 0
        assert e8[i][j] == 10 * cubic[i][j] == 60 * a2
    for name, matrix in [("Tr248", e8), ("Tr27", cubic)]:
        print(name)
        for row in matrix:
            print(*row)
    print("All 36 normalized entries agree: Tr248/30 = Tr27/3.")
