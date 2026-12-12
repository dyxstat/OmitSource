"""Estimate source fractions from tab-separated specimen and sink counts."""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

from estimate import estimate


def read_counts(path, metadata):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        header = next(rows, [])
        features = header[len(metadata):]
        if (header[:len(metadata)] != metadata or not features or
                len(set(header)) != len(header) or any(not name.strip() for name in header)):
            raise ValueError(f"{path}: expected {', '.join(metadata)} followed by distinct feature names.")
        records, counts, identifiers = [], [], set()
        for lineno, row in enumerate(rows, start=2):
            if len(row) != len(header) or any(not name.strip() for name in row[:len(metadata)]):
                raise ValueError(f"{path}, line {lineno}: missing field or identifier.")
            if row[0] in identifiers:
                raise ValueError(f"{path}, line {lineno}: duplicate identifier {row[0]}.")
            try:
                values = [int(value) for value in row[len(metadata):]]
            except ValueError as exc:
                raise ValueError(f"{path}, line {lineno}: counts must be integers.") from exc
            if min(values) < 0 or sum(values) == 0:
                raise ValueError(f"{path}, line {lineno}: counts must be nonnegative with positive depth.")
            identifiers.add(row[0])
            records.append(row[:len(metadata)])
            counts.append(values)
    if not records:
        raise ValueError(f"{path}: supply at least one data row.")
    return features, records, np.array(counts, dtype=np.int64)


def run(references, sinks, penalty):
    features, refs, counts = read_counts(references, ["specimen_id", "source"])
    sink_features, samples, targets = read_counts(sinks, ["sink_id"])
    if set(features) != set(sink_features):
        raise ValueError("Use the same feature names in both files, filling absent counts with zero.")
    by_name = {name: col for col, name in enumerate(sink_features)}
    order = [by_name[name] for name in features]
    ids, labels = zip(*refs)
    output = []
    for (sink_id,), target in zip(samples, targets):
        fit = estimate(counts, labels, ids, target[order], penalty=penalty)
        # All sinks use this same reference panel, so its selected penalty can be reused.
        penalty = fit["penalty"]
        for name, value in zip(fit["labels"], fit["corrected"]):
            output.append((sink_id, name, f"{value:.6f}", f"{penalty:g}"))
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("sink_id", "source", "fraction", "penalty"))
    writer.writerows(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("references", type=Path, help="TSV with specimen_id, source, then count columns")
    parser.add_argument("sinks", type=Path, help="TSV with sink_id, then the same count columns")
    parser.add_argument("--penalty", type=float, help="Use a positive fixed penalty (default: select from references)")
    args = parser.parse_args()
    try:
        run(args.references, args.sinks, args.penalty)
    except (OSError, ValueError, OverflowError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")
