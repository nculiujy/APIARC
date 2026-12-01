#!/usr/bin/env python3
"""Combine the differential-binding criteria into one call set (module 5).

Two models test the same null with different variance assumptions: the DESeq2
count model and limma-voom. Presence/absence and the peak-strength shift are
recorded per region as supporting evidence but never decide a call. At two
replicates per group Fisher's most extreme table gives p = 1/3, so the criterion
cannot reach significance at all, and peak strength describes the caller rather
than the binding.

A call therefore comes from the count model, is upgraded to ``strong`` when voom
agrees in direction, and becomes ``discordant`` when voom calls the opposite
direction. A region only voom calls stays ``static`` with
``evidence=model_only``: the count model is the pre-registered test, and moving
the threshold after seeing which model produced more regions is how a
differential list gets inflated.

The two models are not held to the same bar. The count model screens the whole
genome, so it carries a false discovery rate. Voom only ever confirms a
candidate the count model already called, and at two replicates per group its
total degrees of freedom are small enough that a genome-wide FDR can never clear
0.05 -- the 2 h contrast of GSE140552 has 523 count calls and zero voom calls at
FDR < 0.05. Confirmation is therefore a nominal p in the candidate set
(``--voom-confirm-p``), which is what a two-stage design asks of a replication
stage; the genome-wide voom count is still reported, as ``sig_voom_global``, so
the difference between the two bars stays visible.
"""

from __future__ import annotations

import argparse
import os

MODELS = ("count", "voom")
SUPPORT = ("presence", "stat")
METHODS = MODELS + SUPPORT
ROLES = {"count": "primary", "voom": "secondary", "presence": "support", "stat": "support"}
EVIDENCE_TIERS = ("strong", "moderate", "single", "model_only", "discordant", "none")


def read_table(path: str) -> dict[str, dict]:
    if not path or not os.path.exists(path):
        return {}
    table = {}
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            row = dict(zip(header, fields))
            table[row["region_id"]] = row
    return table


def as_bool(value: str | bool | None) -> bool:
    return str(value).lower() in {"true", "1", "yes"}


def as_float(value, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 0.0
    return len(a & b) / len(a | b)


def direction_of(row: dict | None) -> str | None:
    """``up``/``down`` from the sign of the fold change, else ``None``."""
    if not row:
        return None
    value = as_float(row.get("log2FC"))
    if value > 0:
        return "up"
    if value < 0:
        return "down"
    return None


def call_of(row: dict | None) -> str | None:
    """``up``/``down`` when a criterion called the region, else ``None``."""
    if not row or not as_bool(row.get("significant")):
        return None
    return direction_of(row)


def voom_verdict(voom_row: dict | None, confirm_p: float) -> str | None:
    """``up``/``down`` when voom confirms at the confirmation threshold.

    Voom runs on the same libraries as the count model, so it is a check on the
    variance assumption rather than an independent replication. That is exactly
    what a nominal threshold can buy: within the candidate set, does the effect
    stay larger than the noise under a different mean-variance model?
    """
    if not voom_row:
        return None
    if as_float(voom_row.get("pvalue"), 1.0) >= confirm_p:
        return None
    return direction_of(voom_row)


def classify(primary: str | None, secondary: str | None,
             voom_active: bool) -> tuple[str, str]:
    """Return ``(category, evidence)`` for one region.

    ``primary`` is the count call, ``secondary`` the voom confirmation. Both
    carry a direction only when they passed their own threshold; supporting
    criteria are deliberately not passed in, because letting them vote would
    turn a criterion that cannot reach significance at two replicates into a
    tie-breaker.
    """
    if primary is None:
        if secondary is not None:
            return "static", "model_only"
        return "static", "none"
    category = "diff_up" if primary == "up" else "diff_down"
    if secondary is None:
        return category, "moderate" if voom_active else "single"
    if secondary == primary:
        return category, "strong"
    return "discordant", "discordant"


def support_flag(call: str | None, reference: int, powered: bool = True) -> str:
    """How a supporting criterion lines up with the count model's direction."""
    if not powered:
        return "unpowered"
    if call is None:
        return "none"
    if reference == 0:
        # No call to support: the count model left the region static, so a
        # supporting criterion pointing somewhere is not agreement.
        return "none"
    sign = 1 if call == "up" else -1
    return "same" if sign == reference else "opposite"


def main() -> None:
    parser = argparse.ArgumentParser(description="merge differential-binding criteria")
    parser.add_argument("--count", required=True)
    parser.add_argument("--voom", default="",
                        help="limma-voom table; omitted when the criterion is off")
    parser.add_argument("--presence", required=True)
    parser.add_argument("--stat", required=True)
    parser.add_argument("--consensus", required=True)
    parser.add_argument("--mark", required=True)
    parser.add_argument("--comparison", required=True)
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--lfc", type=float, default=1.0)
    parser.add_argument("--voom-confirm-p", type=float, default=0.05,
                        dest="voom_confirm_p",
                        help="nominal p at which voom confirms a count candidate")
    parser.add_argument("--methods", default=",".join(METHODS),
                        help="criteria that contribute evidence, comma separated")
    parser.add_argument("--n-ref", type=int, default=0, dest="n_ref",
                        help="replicates in the reference group")
    parser.add_argument("--n-treat", type=int, default=0, dest="n_treat",
                        help="replicates in the treatment group")
    parser.add_argument("--presence-min-replicates", type=int, default=3,
                        dest="presence_min_replicates",
                        help="replicates per group below which presence is unpowered")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    active = [m.strip() for m in args.methods.split(",") if m.strip() in METHODS]
    if "count" not in active:
        raise SystemExit(
            "--methods must include count: it is the pre-registered primary test, "
            "and the evidence tiers are defined relative to it"
        )
    for unknown in (m.strip() for m in args.methods.split(",")):
        if unknown and unknown not in METHODS:
            raise SystemExit(f"unknown criterion '{unknown}'; expected {METHODS}")

    tables = {
        "count": read_table(args.count),
        "voom": read_table(args.voom),
        "presence": read_table(args.presence),
        "stat": read_table(args.stat),
    }
    voom_active = "voom" in active and bool(tables["voom"])
    # Two replicates per group leave one null split after the observed grouping
    # is removed, so presence/absence is reported with powered=false and kept
    # out of the call. The threshold is a config value, not a magic number.
    presence_powered = min(args.n_ref, args.n_treat) >= args.presence_min_replicates
    stat_powered = min(args.n_ref, args.n_treat) >= 2
    regions = []
    with open(args.consensus) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            regions.append((fields[3], fields[0], int(fields[1]), int(fields[2]), int(fields[4])))

    rows = []
    for region_id, chrom, start, end, support in regions:
        count_row = tables["count"].get(region_id)
        voom_row = tables["voom"].get(region_id) if voom_active else None
        presence_row = tables["presence"].get(region_id)
        stat_row = tables["stat"].get(region_id)

        count_call = call_of(count_row)
        # Voom confirms or contradicts a count candidate at a nominal p; its
        # genome-wide FDR is too strict to ever fire at two replicates.
        voom_call = voom_verdict(voom_row, args.voom_confirm_p) if voom_active else None
        category, evidence = classify(count_call, voom_call, voom_active)
        reference = 1 if count_call == "up" else -1 if count_call == "down" else 0

        called = []
        if count_call:
            called.append("count")
        if voom_call:
            called.append("voom")
        if "presence" in active and presence_powered and call_of(presence_row):
            called.append("presence")
        if "stat" in active and stat_powered and call_of(stat_row):
            called.append("stat")

        # The reported effect is the primary model's; the secondary model only
        # fills in for regions the primary model could not test (e.g. a region
        # below its count filter). Reporting whichever model has the larger
        # fold change would make the table incomparable across regions.
        reported = count_row or voom_row
        log2fc = as_float(reported["log2FC"]) if reported else 0.0
        fdr = as_float(reported["FDR"], 1.0) if reported else 1.0

        rows.append(
            {
                "chrom": chrom,
                "start": start,
                "end": end,
                "region_id": region_id,
                "mark": args.mark,
                "comparison": args.comparison,
                "n_support": support,
                "log2FC": log2fc,
                "FDR": fdr,
                "methods": ";".join(called),
                "n_methods": len(called),
                "category": category,
                "evidence": evidence,
                "stat_support": support_flag(
                    call_of(stat_row), reference, "stat" in active and stat_powered
                ),
                "presence_support": support_flag(
                    call_of(presence_row), reference,
                    "presence" in active and presence_powered,
                ),
            }
        )

    os.makedirs(args.outdir, exist_ok=True)
    out_path = os.path.join(args.outdir, "differential_regions.tsv")
    with open(out_path, "w") as out:
        columns = [
            "chrom", "start", "end", "region_id", "mark", "comparison",
            "n_support", "log2FC", "FDR", "methods", "n_methods", "category",
            "evidence", "stat_support", "presence_support",
        ]
        out.write("\t".join(columns) + "\n")
        for row in rows:
            out.write("\t".join(str(row[c]) for c in columns) + "\n")

    significant_sets = {
        "count": {rid for rid, row in tables["count"].items() if as_bool(row.get("significant"))},
        # Voom's working set is its confirmation threshold, not the genome-wide
        # FDR, so the overlap table compares like with like.
        "voom": {
            rid for rid, row in tables["voom"].items()
            if voom_verdict(row, args.voom_confirm_p) is not None
        },
        "presence": {
            rid for rid, row in tables["presence"].items() if as_bool(row.get("significant"))
        },
        "stat": {
            rid for rid, row in tables["stat"].items() if as_bool(row.get("significant"))
        },
    }
    # Kept separate from the working set above: it says how much the stricter
    # bar would have found, which is the number that shows why the second model
    # needs its own threshold at two replicates.
    voom_global = {
        rid for rid, row in tables["voom"].items() if call_of(row)
    }
    # Voom's role is only ever to confirm or contradict a count candidate, so
    # the counts that matter are the ones inside that candidate set. They are
    # read back from the evidence tier, which is where the decision was made.
    voom_confirmed = sum(1 for row in rows if row["evidence"] == "strong")
    voom_opposed = sum(1 for row in rows if row["evidence"] == "discordant")
    power = {
        "count": True,
        "voom": voom_active,
        "presence": "presence" in active and presence_powered,
        "stat": "stat" in active and stat_powered,
    }
    with open(os.path.join(args.outdir, "method_overlap.tsv"), "w") as out:
        out.write(
            "comparison\tmethod_a\tmethod_b\trole_a\trole_b\t"
            "powered_a\tpowered_b\tn_a\tn_b\tintersection\tjaccard\n"
        )
        for i, method_a in enumerate(METHODS):
            for method_b in METHODS[i + 1:]:
                a, b = significant_sets[method_a], significant_sets[method_b]
                out.write(
                    f"{args.comparison}\t{method_a}\t{method_b}\t"
                    f"{ROLES[method_a]}\t{ROLES[method_b]}\t"
                    f"{str(power[method_a]).lower()}\t{str(power[method_b]).lower()}\t"
                    f"{len(a)}\t{len(b)}\t{len(a & b)}\t{jaccard(a, b):.4f}\n"
                )

    counts = {}
    for row in rows:
        counts[row["category"]] = counts.get(row["category"], 0) + 1
    with open(os.path.join(args.outdir, "diff_summary.tsv"), "w") as out:
        out.write("comparison\tcategory\tn_regions\n")
        for category in sorted(counts):
            out.write(f"{args.comparison}\t{category}\t{counts[category]}\n")
        for method in METHODS:
            out.write(f"{args.comparison}\tsig_{method}\t{len(significant_sets[method])}\n")
        if voom_active:
            # Three numbers, because the voom bar differs by question: the
            # genome-wide FDR it cannot reach at two replicates, the candidates
            # it confirms, and the candidates it contradicts.
            out.write(f"{args.comparison}\tsig_voom_global\t{len(voom_global)}\n")
            out.write(f"{args.comparison}\tvoom_confirmed\t{voom_confirmed}\n")
            out.write(f"{args.comparison}\tvoom_opposed\t{voom_opposed}\n")
        for tier in EVIDENCE_TIERS:
            n_tier = sum(1 for row in rows if row["evidence"] == tier)
            if n_tier:
                out.write(f"{args.comparison}\tevidence_{tier}\t{n_tier}\n")

    print(
        f"[merge] {args.comparison}: "
        + ", ".join(f"{k}={v}" for k, v in sorted(counts.items()))
        + f"; voom={'on' if voom_active else 'off'}"
        + (
            f" (confirms {voom_confirmed}/{len(significant_sets['count'])}, "
            f"opposes {voom_opposed}, global FDR {len(voom_global)})"
            if voom_active else ""
        )
        + f", presence={'powered' if presence_powered else 'unpowered'}"
        + f", {args.n_ref}+{args.n_treat} replicates"
    )


if __name__ == "__main__":
    main()
