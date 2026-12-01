"""Reconstruct the corrected technical plate from the frozen source workbook."""
import argparse
import hashlib
import io
import re
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import xlrd

ARCHIVE_SHA = "8e7ce7681a2b12ef73a90b021a29adf49601e10589068ca3723136f4ec0c6c75"
LEVELS = (15, 150, 1500, 15000)


def extract(archive):
    payload = Path(archive).read_bytes()
    if hashlib.sha256(payload).hexdigest() != ARCHIVE_SHA:
        raise ValueError("Source ZIP checksum mismatch")
    with ZipFile(io.BytesIO(payload)) as source:
        workbook = xlrd.open_workbook(
            file_contents=source.read("datasets/technical_datasets.xls")
        )
    sheet = workbook.sheet_by_name("94_replicates_4_dilutions_set")
    if sheet.nrows != 385 or sheet.row_values(0) != ["reaction", *range(1, 46)]:
        raise ValueError("Unexpected workbook dimensions")
    records = []
    for index in range(384):
        reaction, *values = sheet.row_values(index + 1)
        match = re.fullmatch(r"MYCN_(NTC|STDA(15|150|1500|15000))_(\d+)", reaction)
        if match is None:
            raise ValueError(f"Unknown reaction {reaction}")
        original = int(match[2] or 0)
        corrected = 225000 // original if original else 0
        record = {
            "well": f"{chr(65 + index // 24)}{1 + index % 24}",
            "reaction": reaction,
            "original_copies": original,
            "copies": corrected,
        }
        if not np.isfinite(np.asarray(values, dtype=float)).all():
            raise ValueError(f"Nonfinite fluorescence in {reaction}")
        record.update(zip(map(str, range(1, 46)), values))
        records.append(record)
    plate = pd.DataFrame(records)
    counts = plate.groupby("copies").size().to_dict()
    if counts != {0: 8, **dict.fromkeys(LEVELS, 94)} or plate.reaction.duplicated().any():
        raise ValueError("Invalid reaction counts or duplicate reaction IDs")
    return plate


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=Path("data/plate.csv"))
    args = parser.parse_args()
    extract(args.archive).to_csv(args.output, index=False, lineterminator="\n")
