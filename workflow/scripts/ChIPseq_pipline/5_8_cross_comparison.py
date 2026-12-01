#!/usr/bin/env python3
"""Cross-contrast consistency for the differential calls (module 5).

Two replicates per group can support a test but cannot validate it: the
permutation null has a single draw (5_7 skips it). The internal replication the
design does offer is the second contrast of the same mark -- 2 h and 12 h
against the same vehicle -- so a call that survives both time points in the same
direction is reported as ``shared_same`` and can be prioritised over a call seen
once.

The table does not change a category. It records how much independent support
each call has, so the report can separate "called twice" from "called once"
without quietly promoting or demoting regions.

Only comparisons of the same mark are paired. Overlap between marks answers a
different question: H3K27ac and H3K4me1 mark different elements, so the same
interval being called under both is not a replication of one call.
"""

from __future__ import annotations

import argparse
import csv
import os
from collections import defaultdict


def read_calls(path: str) -> dict:
    """Significant calls of one comparison, keyed by chrom and sorted by start."""
    by_chrom: dict[str, list[dict]] = defaultdict(list)
    mark = comparison = ""
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            mark = mark or row.get("mark", "")
            comparison = comparison or row.get("comparison", "")
            category = row.get("category", "static")
            if category not in ("diff_up", "diff_down"):
                continue
            by_chrom[row["chrom"]].append(
                {
                    "region_id": row["region_id"],
                    "start": int(row["start"]),
                    "end": int(row["end"]),
                    "up": float(row.get("log2FC") or 0) > 0,
                }
            )
    for rows in by_chrom.values():
        rows.sort(key=lambda item: (item["start"], item["end"]))
    return {"mark": mark, "comparison": comparison, "by_chrom": by_chrom}


def compare_pair(reference: dict, other: dict) -> list[dict]:
    """Overlap every call of ``reference`` with the calls of ``other``."""
    results = []
    for chrom, rows in reference["by_chrom"].items():
        targets = other["by_chrom"].get(chrom, [])
        cursor = 0
        for row in rows:
            # Rows are sorted by start on both sides, so the cursor only moves
            # forward: each target interval is visited once per chromosome.
            while cursor < len(targets) and targets[cursor]["end"] <= row["start"]:
                cursor += 1
            probe = cursor
            same = opposite = 0
            while probe < len(targets) and targets[probe]["start"] < row["end"]:
                if targets[probe]["end"] > row["start"]:
                    if targets[probe]["up"] == row["up"]:
                        same += 1
                    else:
                        opposite += 1
                probe += 1
            if same == 0 and opposite == 0:
                consensus = "unique"
            elif same >= opposite:
                consensus = "shared_same"
            else:
                consensus = "shared_opposite"
            results.append(
                {
                    "region_id": row["region_id"],
                    "n_overlaps": same + opposite,
                    "n_same": same,
                    "n_opposite": opposite,
                    "consensus": consensus,
                }
            )
    return results


def replication_ratio(n_diff: int, n_same: int) -> float | None:
    """Share of calls that reappear in the other time point.

    ``None`` when there were no calls: a zero would read as a failed
    replication instead of an untestable one.
    """
    if not n_diff:
        return None
    return n_same / n_diff


def main() -> None:
    parser = argparse.ArgumentParser(description="cross-contrast consistency")
    parser.add_argument("--regions", action="append", required=True,
                        help="one differential_regions.tsv per comparison")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    by_mark: dict[str, dict[str, dict]] = defaultdict(dict)
    for path in args.regions:
        table = read_calls(path)
        if not table["mark"] or not table["comparison"]:
            raise SystemExit(f"[cross] {path} has no mark/comparison column")
        by_mark[table["mark"]][table["comparison"]] = table

    detail = []
    summary = []
    for mark in sorted(by_mark):
        comparisons = sorted(by_mark[mark])
        if len(comparisons) < 2:
            summary.append(
                {
                    "mark": mark,
                    "comparison": comparisons[0],
                    "other_comparison": "",
                    "n_diff": len(_ids(by_mark[mark][comparisons[0]])),
                    "n_shared_same": 0,
                    "n_shared_opposite": 0,
                    "n_unique": len(_ids(by_mark[mark][comparisons[0]])),
                    # No calls means nothing to replicate: NA, not zero, so the
                    # table does not read as a failed replication.
                    "frac_replicated": None,
                }
            )
            continue
        for i, name_a in enumerate(comparisons):
            for name_b in comparisons[i + 1:]:
                for name_x, name_y in ((name_a, name_b), (name_b, name_a)):
                    rows = compare_pair(by_mark[mark][name_x], by_mark[mark][name_y])
                    n_diff = len(rows)
                    n_same = sum(1 for row in rows if row["consensus"] == "shared_same")
                    n_opposite = sum(1 for row in rows if row["consensus"] == "shared_opposite")
                    for row in rows:
                        detail.append({"mark": mark, "comparison": name_x,
                                       "other_comparison": name_y, **row})
                    summary.append(
                        {
                            "mark": mark,
                            "comparison": name_x,
                            "other_comparison": name_y,
                            "n_diff": n_diff,
                            "n_shared_same": n_same,
                            "n_shared_opposite": n_opposite,
                            "n_unique": n_diff - n_same - n_opposite,
                            "frac_replicated": replication_ratio(n_diff, n_same),
                        }
                    )

    os.makedirs(args.outdir, exist_ok=True)
    with open(os.path.join(args.outdir, "cross_comparison.tsv"), "w") as out:
        columns = [
            "mark", "comparison", "region_id", "other_comparison",
            "n_overlaps", "n_same", "n_opposite", "consensus",
        ]
        out.write("\t".join(columns) + "\n")
        for row in detail:
            out.write("\t".join(str(row[c]) for c in columns) + "\n")

    with open(os.path.join(args.outdir, "cross_summary.tsv"), "w") as out:
        columns = [
            "mark", "comparison", "other_comparison", "n_diff",
            "n_shared_same", "n_shared_opposite", "n_unique", "frac_replicated",
        ]
        out.write("\t".join(columns) + "\n")
        for row in summary:
            values = [
                "NA" if c == "frac_replicated" and row[c] is None
                else f"{row[c]:.4f}" if c == "frac_replicated"
                else str(row[c])
                for c in columns
            ]
            out.write("\t".join(values) + "\n")

    for row in summary:
        print(
            f"[cross] {row['mark']} {row['comparison']} vs {row['other_comparison']}: "
            f"{row['n_diff']} calls, {row['n_shared_same']} shared same direction"
        )


def _ids(table: dict) -> set[str]:
    return {
        row["region_id"] for rows in table["by_chrom"].values() for row in rows
    }


if __name__ == "__main__":
    main()
