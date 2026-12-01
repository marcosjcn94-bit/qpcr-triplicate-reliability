"""Check the central 15-copy result with a scalar, standard-library reference."""
import csv
import itertools
import math
import statistics
from pathlib import Path

OUT = Path("results")


def rows(name):
    with (OUT / f"{name}.csv").open(newline="") as source:
        return list(csv.DictReader(source))


def main():
    plate = rows("well_audit")
    x = [math.log2(int(r["copies"])) for r in plate if r["partition"] == "calibration" and r["cq"]]
    y = [float(r["cq"]) for r in plate if r["partition"] == "calibration" and r["cq"]]
    slope, intercept = statistics.linear_regression(x, y)
    calibration = rows("calibration")[0]
    assert math.isclose(slope, float(calibration["slope"]), abs_tol=1e-10)
    assert math.isclose(intercept, float(calibration["intercept"]), abs_tol=1e-10)

    evaluation = [float(r["cq"]) for r in plate if r["partition"] == "evaluation" and r["copies"] == "15"]
    delta = []
    for triplet in itertools.combinations(evaluation, 3):
        low, middle, high = sorted(triplet)
        original = statistics.mean(triplet)
        filtered = original
        if high - low > 1 and abs((high - middle) - (middle - low)) > 1e-12:
            filtered = statistics.mean([low, middle] if high - middle > middle - low else [middle, high])
        first = abs((original - intercept) / slope - math.log2(15))
        second = abs((filtered - intercept) / slope - math.log2(15))
        delta.append(second - first)

    row = next(r for r in rows("paired") if (r["copies"], r["rule"], r["subset"]) == ("15", "drop_1", "all"))
    assert len(delta) == int(row["n"]) == 16215
    for field, number in (("improved", sum(d < -1e-12 for d in delta)),
                          ("worse", sum(d > 1e-12 for d in delta)),
                          ("tied", sum(abs(d) <= 1e-12 for d in delta))):
        assert math.isclose(number / len(delta), float(row[field]), abs_tol=1e-10)
    print("Independent scalar calibration and all 16,215 paired 15-copy triplicates agree.")


if __name__ == "__main__":
    main()
