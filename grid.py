"""Independent parameter grid and consistency checks for the simulated rows.

Run next to the two raw path tables with Python 3.10+ (no packages).
The malformed-table controls run in memory and never change the data.
"""

from csv import DictReader
from decimal import Decimal
from math import isfinite
from pathlib import Path

KEYS = "L N p q trials seed replays length".split()
LOCAL = "initial final mixed d2 gap".split()
WHOLE = "prefix_max all_max sup_y jumps gross2 net2 cos2 cosmix".split()
COLUMNS = KEYS + [k+t for k in LOCAL+WHOLE for t in ("", "_se")]


def expected(dilute):
    rates = [(1, 2), (1, 1), (2, 1)]
    if dilute:
        start = 831041
        plan = [(256, n, p, q, 4194304//n)
                for n in (4, 8, 16, 32, 64) for p, q in rates]
    else:
        start = 4722914
        plan = [(L, L//4, 1, 1, min(16384, 8388608//L))
                for L in (32, 64, 128, 256, 512, 1024, 2048, 4096)]
        for L in (128, 512):
            plan.extend([(L, L//4, 1, 2, 8192), (L, L//4, 2, 1, 8192),
                         (L, L//8, 1, 1, 8192), (L, 7*L//16, 1, 1, 8192)])
        plan.extend((L, n, p, q, 65536) for L in (3, 4, 5, 6)
                    for n in (2, 3) if n < L for p, q in rates)
    return {(L, n, p, q, t, seed, 64, d)
            for seed, (L, n, p, q, t) in enumerate(plan, start)
            for d in {L//2}.union(1 << j for j in range((L//2).bit_length()))}


def validate(rows, dilute):
    todo = expected(dilute)
    unique = {}
    for row in rows:
        assert list(row) == COLUMNS
        label = tuple(int(row[k]) for k in KEYS)
        assert label in todo
        todo.remove(label)
        L, N, p, q, trials, seed, replay, d = label
        stats = tuple(row[k+t] for k in WHOLE for t in ("", "_se"))
        assert unique.setdefault(seed, stats) == stats
        values = {k:float(v) for k,v in row.items()}
        assert all(isfinite(x) for x in values.values())
        assert min(values[k+"_se"] for k in LOCAL+WHOLE) >= 0
        assert min(values[k] for k in LOCAL+WHOLE
                   if k not in ("mixed", "gap", "cosmix")) >= -1.e-12
        assert values["prefix_max"] <= values["all_max"] <= N
        assert values["all_max"] <= 2*values["prefix_max"]+1.e-9
        assert max(values["net2"], values["jumps"]) <= values["gross2"]+1.e-9
        assert abs(values["gap"]-values["final"]+values["initial"]) <= 2.e-8
        assert abs(values["gap"]-2*values["mixed"]-values["d2"]) <= 2.e-8
        if d == 1:
            assert abs(values["final"] - N*(L-N)/L**2) < 1.e-11
            assert abs(values["initial_se"]-values["gap_se"]) < 1.e-11
            assert values["final_se"] < 1.e-11
        # Rounding tolerance for a ratio with at most twelve significant digits.
        for k in LOCAL:
            a = Decimal(row[k])
            # For X^2, Y^2 the known deterministic mean square was subtracted.
            if k in ("initial", "final"):
                a += Decimal(N*d)**2/L**2
            units = a*(L*trials)
            err = Decimal("6e-12")*max(abs(Decimal(row[k])), Decimal("1e-6"))
            assert abs(units-round(units)) < err*L*trials+Decimal("1e-8")
    assert not todo
    return len(unique)


def controls(rows, kind):
    bad = [rows[:-1], rows+[rows[0]]]
    for k,v in (("length","0"), ("q","7"), ("replays","63"),
                ("seed","1"), ("trials","11"), ("d2","NaN"),
                ("final","0"), ("gap","2"), ("cosmix_se","-1"),
                ("all_max","0"), ("jumps","0")):
        bad.append([{**rows[0], k:v}]+rows[1:])
    for test in bad:
        try:
            validate(test, kind)
        except AssertionError:
            continue
        raise AssertionError("corrupted table was accepted")
    return len(bad)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    for dilute, file in enumerate(("cycle39.csv", "dilute.csv")):
        with Path(__file__).with_name(file).open(newline="", encoding="utf8") as stream:
            rows = list(DictReader(stream))
        print(file, validate(rows, dilute), "groups,", len(rows), "rows,",
              controls(rows, dilute), "corruptions detected")
