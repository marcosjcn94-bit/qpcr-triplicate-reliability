import numpy as np
import pytest

from audit import cq, triplicate, fit_calibration, split


def test_crossing_requires_confirmation_and_interpolates():
    trace = np.zeros(45)
    trace[10] = 4
    trace[20:22] = [2, 4]
    trace[22:] = 6
    assert cq(trace, 3) == 21.5
    assert cq(np.zeros(45), 3) is None


@pytest.mark.parametrize("values,limit,expected", [
    ([2, 2.2, 4], 1, (2.1, True)),
    ([2, 3, 4], 1, (3, False)),
    ([2, 2.4, 3], 1, (7.4 / 3, False)),
    ([2, 2.4, 3], .5, (2.2, True)),
])
def test_exclusion_rule(values, limit, expected):
    value, dropped = triplicate(np.array([values]), limit)
    assert value[0] == pytest.approx(expected[0])
    assert dropped[0] == expected[1]


def test_calibration_and_split():
    ids = [f"A{i}" for i in range(94)]
    train, test = split(ids)
    assert len(set(train) & set(test)) == 0
    assert len(train) == len(test) == 47
    assert (train, test) == split(ids)
    with pytest.raises(ValueError, match="slope"):
        fit_calibration([15, 150, 1500, 15000], [10, 20, 30, 40])


def test_frozen_plate_and_duplicate_rejection(tmp_path):
    import pandas as pd
    from audit import read_plate

    plate = read_plate("data/plate.csv")
    assert plate.loc["A1", "copies"] == 0
    assert len(plate.query("original_copies == 15 and copies == 15000")) == 94
    assert len(plate.query("original_copies == 150 and copies == 1500")) == 94
    duplicate = pd.concat([plate, plate.iloc[[0]]])
    path = tmp_path / "duplicate.csv"
    duplicate.to_csv(path)
    with pytest.raises(ValueError, match="reconciliation"):
        read_plate(path)


def test_control_with_signal_is_preserved():
    import pandas as pd

    audit = pd.read_csv("results/well_audit.csv")
    controls = audit.query("partition == 'control'")
    assert len(controls) == 8
    assert controls.loc[controls.cq.notna(), "well"].tolist() == ["A1"]
