"""Reproduce the within-plate qPCR triplicate study."""
import argparse
import math
import random
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from extract import LEVELS

CYCLES = [str(cycle) for cycle in range(1, 46)]


def baseline(trace):
    return trace - np.mean(trace[2:10])


def cq(trace, threshold):
    signal = baseline(trace)
    crossings = np.flatnonzero(
        (signal[:-2] < threshold)
        & (signal[1:-1] >= threshold)
        & (signal[2:] >= threshold)
    )
    if not len(crossings):
        return None
    index = crossings[0]
    return index + 1 + (threshold - signal[index]) / (signal[index + 1] - signal[index])


def split(ids):
    ids = list(ids)
    random.Random(20261201).shuffle(ids)
    return ids[:47], ids[47:]


def fit_calibration(copies, values):
    if set(copies) != set(LEVELS):
        raise ValueError("Calibration requires four nominal levels")
    slope, intercept = np.polyfit(np.log2(copies), values, 1)
    if not (np.isfinite(intercept) and np.isfinite(slope) and slope < 0):
        raise ValueError("Calibration slope must be finite and negative")
    return float(slope), float(intercept)


def triplicate(values, limit):
    mean = np.mean(values, axis=1)
    distances = np.abs(values - np.median(values, axis=1)[:, None])
    extreme = distances.max(axis=1)
    unique = np.sum(np.isclose(distances, extreme[:, None], rtol=0, atol=1e-12), axis=1) == 1
    dropped = unique & (np.ptp(values, axis=1) > limit)
    farthest = values[np.arange(len(values)), distances.argmax(axis=1)]
    return np.where(dropped, (values.sum(axis=1) - farthest) / 2, mean), dropped


def summarize(errors, total):
    count = len(errors)
    row = {"total_groups": total, "complete_groups": count, "failed_groups": total - count}
    if count:
        row.update(
            bias_log2=float(np.mean(errors)),
            sd_log2=float(np.std(errors)),
            median_abs_log2=float(np.median(np.abs(errors))),
            p90_abs_log2=float(np.quantile(np.abs(errors), .90)),
        )
    return row


def compare(delta):
    if not len(delta):
        return {"n": 0}
    return {
        "n": len(delta),
        "median_delta_abs_log2": float(np.median(delta)),
        "improved": float(np.mean(delta < -1e-12)),
        "worse": float(np.mean(delta > 1e-12)),
        "tied": float(np.mean(np.abs(delta) <= 1e-12)),
    }


def read_plate(path):
    plate = pd.read_csv(path)
    wells = {f"{row}{col}" for row in "ABCDEFGHIJKLMNOP" for col in range(1, 25)}
    if (
        set(plate.well) != wells
        or plate.well.duplicated().any()
        or plate.reaction.duplicated().any()
        or plate.groupby("copies").size().to_dict() != {0: 8, **dict.fromkeys(LEVELS, 94)}
        or not np.isfinite(plate[CYCLES].to_numpy(dtype=float)).all()
        or not (plate.original_copies * plate.copies == np.where(plate.copies == 0, 0, 225000)).all()
        or not (plate.original_copies.eq(0) == plate.copies.eq(0)).all()
    ):
        raise ValueError("Invalid plate reconciliation")
    return plate.set_index("well").loc[sorted(wells, key=lambda well: (well[0], int(well[1:])))]


def analyze(plate, out):
    summaries, comparisons, references, examples = [], [], [], []
    plate["partition"] = "control"
    evaluation = {}
    for level in LEVELS:
        train, evaluation[level] = split(plate.index[plate.copies == level])
        plate.loc[train, "partition"] = "calibration"
        plate.loc[evaluation[level], "partition"] = "evaluation"
    training = plate.partition.eq("calibration")
    threshold = .1 * np.median([max(baseline(trace)) for trace in plate.loc[training, CYCLES].to_numpy()])
    if not np.isfinite(threshold) or threshold <= 0:
        raise ValueError("Invalid calibration threshold")
    plate["cq"] = [cq(trace, threshold) for trace in plate[CYCLES].to_numpy()]
    valid = training & plate.cq.notna()
    slope, intercept = fit_calibration(plate.loc[valid, "copies"], plate.loc[valid, "cq"])
    rng = random.Random(20261202)

    for level, ids in evaluation.items():
        cqs = plate.loc[ids, "cq"].to_numpy()

        def error(values):
            return (values - intercept) / slope - np.log2(level)

        observed = error(cqs[np.isfinite(cqs)])
        references.append({
            "copies": level, "valid_wells": len(observed),
            "observed_sd_log2": float(np.std(observed, ddof=1)) if len(observed) > 1 else None,
            "poisson_sd_log2": 1 / (math.log(2) * math.sqrt(level)),
            "poisson_p_zero": math.exp(-level),
        })
        for size in (1, 3, 6):
            groups = np.array(list(combinations(range(47), size)) if size < 6 else [
                sorted(rng.sample(range(47), size)) for _ in range(50_000)
            ])
            complete = np.isfinite(cqs[groups]).all(axis=1)
            values = cqs[groups[complete]]
            mean = values.mean(axis=1)
            mean_error = error(mean)
            rules = {"mean": (mean, np.zeros(len(mean), dtype=bool))}
            if size == 3:
                rules = {
                    **rules, "median": (np.median(values, axis=1), np.zeros(len(mean), dtype=bool)),
                    "drop_1": triplicate(values, 1), "drop_0.5": triplicate(values, .5),
                }
            for name, (estimate, dropped) in rules.items():
                residual = error(estimate)
                summaries.append({"copies": level, "wells": size, "rule": name,
                                  "dropped": int(dropped.sum()), **summarize(residual, len(groups))})
                if name == "mean":
                    continue
                delta = np.abs(residual) - np.abs(mean_error)
                changed = np.abs(estimate - mean) > 1e-12
                for label, subset in (("all", np.ones(len(mean), dtype=bool)), ("altered", changed)):
                    comparisons.append({"copies": level, "rule": name, "subset": label, **compare(delta[subset])})
                if name == "drop_1":
                    for group, before, after, difference in zip(
                        groups[complete][changed], mean_error[changed], residual[changed], delta[changed]
                    ):
                        examples.append({
                            "copies": level, "wells": "/".join(sorted(ids[i] for i in group)),
                            "mean_log2_error": before, "filtered_log2_error": after,
                            "delta_abs_log2": difference,
                        })
    out.mkdir(parents=True, exist_ok=True)
    frames = {
        "calibration": pd.DataFrame([{"threshold": threshold, "slope": slope, "intercept": intercept}]),
        "well_audit": plate.reset_index()[["well", "reaction", "original_copies", "copies", "partition", "cq"]],
        "groups": pd.DataFrame(summaries),
        "paired": pd.DataFrame(comparisons),
        "poisson": pd.DataFrame(references),
        "altered_triplicates": pd.DataFrame(examples, columns=[
            "copies", "wells", "mean_log2_error", "filtered_log2_error", "delta_abs_log2"
        ]),
    }
    for name, frame in frames.items():
        frame.to_csv(out / f"{name}.csv", index=False, lineterminator="\n", float_format="%.12g")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/plate.csv"))
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    analyze(read_plate(args.input), args.output)
