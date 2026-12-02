"""Check the witnesses and the published zeta(3) transfer using exact rationals."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "three"
PARTS = ("prime", "cov", "physical", "spectral")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fraction_pair(words):
    return Fraction(*map(int, words))


def binary_endpoint(value):
    return Fraction.from_float(float.fromhex(value))


def read_json(path):
    with path.open(encoding="utf-8") as stream:
        return json.load(stream)


def verify_hashes():
    manifest = (ROOT / "SHA256SUMS").read_text().splitlines()
    seen = set()
    for line in manifest:
        digest, name = line.split("  ", 1)
        require(name not in seen, f"Repeated hash entry for {name}")
        require(sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)
        seen.add(name)
    print(f"{len(seen)} file digests match.")


def verify_height(weights):
    # In t=(x+1)/2 expand sum_j h_j U_(j-1)(2t-1).
    degree = len(weights) - 1
    powers = [Fraction(0)] * (degree + 1)
    previous, current = [], [Fraction(1)]
    for weight in weights:
        for j, term in enumerate(current):
            powers[j] += weight * term
        following = [Fraction(0)] * (len(current) + 1)
        for j, term in enumerate(current):
            following[j] -= 2 * term
            following[j + 1] += 4 * term
        for j, term in enumerate(previous):
            following[j] -= term
        previous, current = current, following
    bernstein = [
        sum(powers[j] * Fraction(comb(k, j), comb(degree, j)) for j in range(k + 1))
        for k in range(degree + 1)
    ]

    def check_interval(row, depth):
        if min(row) > 0 and max(row) < 1:
            return
        require(depth < 16, "Curve height is unresolved")
        left, right = [row[0]], [row[-1]]
        while len(row) > 1:
            row = [(a + b) / 2 for a, b in zip(row, row[1:])]
            left.append(row[0])
            right.append(row[-1])
        check_interval(left, depth + 1)
        check_interval(right[::-1], depth + 1)

    check_interval(bernstein, 0)


def verify_transfer():
    prime, cov, real, spectral = (read_json(DATA / f"{part}.json") for part in PARTS)
    params = read_json(DATA / "prime-input.json")
    for field in ("k", "grid", "windows", "limit", "d"):
        require(prime[field] == params[field], f"Prime input mismatch in {field}")
    require(prime["grid"] == cov["grid"] == 12800 and
            prime["limit"] == cov["X"] == 3600, "Inconsistent prime range")
    require((prime["k"], real["order"], cov["mesh"], cov["periods"]) ==
            (3, 3, 256, 512), "Incorrect order or covariance parameters")
    require(prime["windows"] == [[0, 322], [0, 1242], [0, 1587], [0, 6186]]
            and prime["d"] == 12132, "Wrong determinant")
    scale = prime["grid"]
    delta = Fraction(prime["d"], scale)
    windows = [(Fraction(i, scale), Fraction(j, scale)) for i, j in prime["windows"]]
    require(Fraction(real["delta"]) == delta and real["terms"] == 12288 and
            windows == [(Fraction(i), Fraction(j)) for i, j in real["windows"]],
            "Real-energy data do not match the determinant")
    require(sum(int(cov[key]) for key in ("weighted", "variation", "tail"))
            == int(cov["total"]), "Inconsistent covariance error terms")
    prime_bulk = (fraction_pair(prime["outer"]) + Fraction(int(prime["finite"]), 10**18)
                  + fraction_pair(prime["lead"]))
    require(prime_bulk + fraction_pair(prime["tail"]) == fraction_pair(prime["lambda"]),
            "Inconsistent finite and leading prime integrals")
    prime_bound = prime_bulk + Fraction(int(cov["total"]), int(cov["scale"]))

    rows = [line.split() for line in (DATA / "witness.txt").read_text().splitlines()]
    require(list(map(int, rows[0]))[:3] == [4, 1, 126], "Wrong contour witness")
    require(fraction_pair(rows[1]) == delta and
            [(fraction_pair(rows[2 + 2*j]), fraction_pair(rows[3 + 2*j]))
             for j in range(4)] == windows, "Contour and prime input disagree")
    beta = Fraction(real["beta"])
    require(beta == fraction_pair(rows[25]) == Fraction(44319, 50000),
            "Wrong real comparison interval")
    ell, right, _, kappa, shift, _ = map(fraction_pair, rows[10:16])
    require(ell > 1 and windows[2][1]**2 < right < windows[-1][1]**2
            and -1 < kappa < 1 and shift == 0, "Contour enclosure failed")
    require(list(map(int, rows[16])) == [8, 5120, 2370], "Incorrect shape or grid")
    verify_height([fraction_pair(row) for row in rows[17:25]])
    charge = [fraction_pair(row) for row in rows[26:]]
    require(len(charge) == 127 and all((c * 10**12).denominator == 1 for c in charge),
            "Charge table does not have the published format")
    norm = binary_endpoint(spectral["l2_upper"])
    require(norm > 0 and charge[0]**2 + 2 * sum(c*c for c in charge[1:]) <= norm**2,
            "Incorrect charge norm bound")
    contact = Fraction(real["endpoint_slack"]) + 2 * binary_endpoint(spectral["h_lower"])
    slope = (beta**2 + windows[1][1]**2) * Fraction(real["endpoint_derivative"]) / beta
    require(contact > Fraction("0.00017174") and slope - 2*norm > Fraction("1.6216"),
            "Real-axis guard failed")

    D = Fraction("1.71376719221974150")
    L = Fraction("0.91036074133917109")
    A = Fraction("6.63767067980409387")
    E = Fraction("0.05974652002294048")
    gamma = 1 - windows[-1][1]
    require(Fraction(real["rate_lower"]) >= D and prime_bound <= L and
            binary_endpoint(spectral["A_hex"]) <= A and binary_endpoint(spectral["E_hex"]) <= E,
            "A published directed endpoint is inconsistent")
    gap = D - L - E
    require(gap == Fraction("0.74365993085762993") and gamma == Fraction(3307, 6400),
            "Incorrect gap or degree")
    ratio = gamma * A / gap
    require(ratio == Fraction(2195077693811213842809, 475942355748883155200)
            and ratio < Fraction("4.612066287644"), "Final rational transfer failed")
    print(f"Exact transfer: {ratio} < 4.612066287644")


def compare_regenerated(directory):
    for part in PARTS:
        old = read_json(DATA / f"{part}.json")
        new = read_json(directory / f"cubic-{part}.json")
        if part == "prime":
            # The Node program records its elapsed wall clock in this field.
            old.pop("sec", None)
            new.pop("sec", None)
        require(new == old, f"Regenerated {part} output differs")
    print("All four regenerated outputs match.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, metavar="DIR",
                        help="also compare the four cubic-*.json files regenerated in DIR")
    args = parser.parse_args()
    verify_hashes()
    verify_transfer()
    if args.compare:
        compare_regenerated(args.compare)
