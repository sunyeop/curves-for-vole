"""Verify the multiplication tables, the fixed-forest bound and paired timings."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np


DATA = Path(__file__).resolve().parent / "data"


def load_json(path):
    return json.loads(path.read_bytes())


def columns(rows, width):
    return [sum(((row >> i) & 1) << j for j, row in enumerate(rows))
            for i in range(width)]


def linear(cols, vector):
    result = 0
    while vector:
        low = vector & -vector
        result ^= cols[low.bit_length() - 1]
        vector ^= low
    return result


def field_product(a, b, modulus):
    product = 0
    while b:
        if b & 1:
            product ^= a
        b >>= 1
        a <<= 1
    while product.bit_length() >= modulus.bit_length():
        product ^= modulus << (product.bit_length() - modulus.bit_length())
    return product


def binary_rank(vectors):
    basis = {}
    for v in vectors:
        while v:
            pivot = v.bit_length()
            if pivot not in basis:
                basis[pivot] = v
                break
            v ^= basis[pivot]
    return len(basis)


def check_table(path):
    table = load_json(path)
    cert = load_json(DATA / "certificates" / path.name)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == cert["sha256"]
    n, gates = table["n_delta_bits"], table["n_gates"]
    field = int(table["modulus_hex"], 16)

    def matrix(name, width):
        return columns([int(row, 16) for row in table[name]], width)

    f, g = matrix("F", 128), matrix("G", n)
    tree, output, lift = matrix("W_tree", n), matrix("W_gate", gates), matrix("W_crt", n)
    assert binary_rank(lift) == n
    offset = 0
    for depth, poly, rows in zip(table["tree_degrees"], table["tree_moduli_hex"],
                                 table["tree_reduction_rows"], strict=True):
        mask = columns([int(v, 16) for v in rows], 128)
        for j in range(depth):
            pos = offset + j
            for i in range(128):
                small = field_product(mask[i], 1 << j, int(poly, 16))
                result = linear(tree[offset:offset + depth], small) ^ linear(output, f[i] & g[pos])
                assert result == field_product(1 << i, lift[pos], field), (path.stem, i, pos)
        offset += depth
    assert offset == n
    if "lower_numerator" in cert:
        lower = Fraction(int(cert["lower_numerator"]), int(cert["lower_denominator"]))
        upper = Fraction(int(cert["numerator"]), int(cert["denominator"]))
        exponent = 4 * (cert["kernel_minimum_local_rank"] - cert["output_kernel_bits"])
        assert upper - lower == Fraction(2**n - 1, 2**exponent)
        assert cert["basis_products"] == 128*n
        bound_hundredths = {"G16-jet": 4577, "G16-W5": 3985}[path.stem]
        assert upper**100 * 2**bound_hundredths <= 1
    print(f"{path.stem}: {128*n:,} basis products, challenge rank {n}, {gates} gates")


def check_cost():
    with (DATA / "local-costs.csv").open() as stream:
        costs = {(int(r["degree"]), int(r["multiplicity"])): int(r["binary_products"])
                 for r in csv.DictReader(stream)}
    assert set(costs) == {(d, e) for d in range(1, 130) for e in range(1, 129//d+1)}
    rebates = {}
    for (d, e), price in costs.items():
        rebates[d] = max(rebates.get(d, 0), 3*d*e-price)
    stock = [3, 0, 2, 7, 3, 4]
    assert all(rebates[d] == 0 for d in range(7, 130))
    lower = 3*129 - sum(count * rebates[d] for d, count in enumerate(stock, 1))
    table = load_json(DATA / "tables/G2.json")
    allocation = Counter((p["degree"], p["multiplicity"]) for p in table["auxiliary_places"])
    assert sum(d*e*count for (d, e), count in allocation.items()) == 129
    assert sum(costs[de]*count for de, count in allocation.items()) == lower == 330
    print(f"Fixed-forest local-cost bound and attaining table: {lower} gates")


def check_timings():
    audit = load_json(DATA / "isolated-audit.json")
    with (DATA / "winners.csv").open() as stream:
        winners = {r["profile"]: r for r in csv.DictReader(stream)}
    for scheme, ref in audit.items():
        profiles = [ref["CRT"], ref["curve"]]
        profiles_data = {p: defaultdict(dict) for p in profiles}
        with (DATA / f"{scheme}-timings.csv").open() as stream:
            for r in csv.DictReader(stream):
                block = int(r.get("batch") or r["block"])
                idx = int(r.get("index") or r["sample"])
                group = profiles_data[r["profile"]][block]
                assert idx not in group
                group[idx] = (int(r["sign_ns"]), int(r["verify_ns"]))
        blocks = []
        for b in range(64):
            left, right = (profiles_data[p][b] for p in profiles)
            assert len(left) == 64 and left.keys() == right.keys()
            blocks.append([np.sum(list(group.values()), axis=0) for group in (left, right)])
        assert all(len(groups) == 64 for groups in profiles_data.values())
        pairs = np.array(blocks).reshape(32, 2, 2, 2).sum(axis=1)
        pairs = np.concatenate((pairs, pairs.sum(axis=2, keepdims=True)), axis=2)
        means = pairs.sum(axis=0) / (4096 * 1_000_000)
        np.testing.assert_allclose(means, ref["means_ms"], rtol=1e-12)
        for row, profile in zip(means, profiles, strict=True):
            reported = winners[profile]
            np.testing.assert_allclose(row, [float(reported[f"single_core_{stat}_ms"])
                                             for stat in ("sign", "verify", "total")])
        weights = np.random.default_rng(8730919).multinomial(32, np.full(32, 1/32), size=32768)
        sampled = np.einsum("db,bpm->dpm", weights, pairs)
        limits = np.quantile(sampled[:, 1] / sampled[:, 0], [.025, .975], axis=0).T
        np.testing.assert_allclose(limits, ref["ci95"], rtol=1e-12)
        ratio = means[1, 2] / means[0, 2]
        print(f"{scheme}: 4,096 inputs per profile; total-time ratio {ratio:.4f}, "
              f"95% interval [{limits[2, 0]:.4f}, {limits[2, 1]:.4f}]")


if __name__ == "__main__":
    for table_path in sorted((DATA / "tables").glob("*.json")):
        check_table(table_path)
    check_cost()
    check_timings()
