#!/usr/bin/env python3
"""Tabulate JSON lines of examples/gg_hg_transport_benchmark.rs as Markdown.

Usage:
    gg_hg_transport_table.py timing     FILE...   seconds and stage times
    gg_hg_transport_table.py accuracy   FILE...   differences against references
    gg_hg_transport_table.py summary    FILE...   one line per mode and destination
    gg_hg_transport_table.py bank       FILE...   the summaries of --bank runs

Only the Python standard library is used. Every number printed is read from
the input records; nothing is recomputed except sums and extrema.
"""
import json
import sys

STAGES = [
    ("source_selection", "select"),
    ("path_admission", "admit"),
    ("pullback", "pullback"),
    ("exact_preparation", "prepare"),
    ("compilation", "compile"),
    ("kernel_series", "kernel"),
    ("recurrence", "recurrence"),
    ("residual_chart", "residual"),
    ("acceptance_checks", "checks"),
    ("profile_comparison", "compare"),
    ("uncertainty_admission", "uncertainty"),
    ("cache_admission", "cache"),
]


def records(paths):
    for path in paths:
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                line = line.strip()
                if line.startswith("{"):
                    yield json.loads(line)


def measurements(paths):
    # Bank-scenario records have their own table.
    return [
        r
        for r in records(paths)
        if r.get("record") == "measurement" and r.get("scenario") != "bank"
    ]


def number(value, digits=3):
    if value is None:
        return "-"
    if value == 0:
        return "0"
    if abs(value) < 1e-3 or abs(value) >= 1e4:
        return f"{value:.1e}"
    return f"{value:.{digits}g}"


def key(r):
    return (
        r["family"],
        r["destination"],
        r["mode"],
        r["digits"],
        r["guard_digits"],
        r["series_order"],
        r["threads"],
    )


def timing(paths):
    print(
        "| Family | Destination | Mode | Digits | Guard | Order | Threads | Seconds | Minimum | Steps | Bits | Final order | "
        + " | ".join(label for _, label in STAGES)
        + " | other |"
    )
    print("|" + " --- |" * 3 + " ---: |" * (9 + len(STAGES) + 1))
    for r in sorted(measurements(paths), key=key):
        head = "| {} | {} | {} | {} | {} | {} | {} |".format(*key(r))
        if "error" in r:
            print(head + " failed: " + r["error"][:60].replace("|", "/") + " |")
            continue
        stages = r["timing"]["stages"]
        cells = [
            number(r["seconds_median"]),
            number(r["seconds_minimum"]),
            str(r["steps"]),
            str(r["working_bits"]),
            str(r["final_series_order"]),
        ]
        cells += [number(stages.get(name, {}).get("seconds", 0.0)) for name, _ in STAGES]
        cells.append(number(r["timing"]["unattributed_seconds"]))
        print(head + " " + " | ".join(cells) + " |")


def accuracy(paths):
    print(
        "| Family | Case | Destination | Distance | Mode | Digits | Guard | Bits | Steps | Verified | "
        "Reported error | Transport error | Difference to reference | / transport error | / both errors | Difference to record |"
    )
    print("|" + " --- |" * 3 + " ---: |" + " --- |" + " ---: |" * 11)
    for r in sorted(measurements(paths), key=lambda r: (r["family"], r["case"], r["distance"], key(r))):
        head = "| {} | {} | {} | {} | {} | {} | {} |".format(
            r["family"], r["case"], r["destination"], number(r["distance"]), r["mode"], r["digits"], r["guard_digits"]
        )
        if "error" in r:
            print(head + " failed: " + r["error"][:80].replace("|", "/") + " |")
            continue
        print(
            head
            + " "
            + " | ".join(
                [
                    str(r["working_bits"]),
                    str(r["steps"]),
                    str(r.get("verified_digits")),
                    number(r.get("max_reported_error")),
                    number(r.get("max_transport_error")),
                    number(r.get("max_scaled_difference_to_reference")),
                    number(r.get("max_difference_over_transport_errors")),
                    number(r.get("max_difference_over_reported_errors")),
                    number(r.get("max_scaled_difference_to_recorded_values")),
                ]
            )
            + " |"
        )


def summary(paths):
    rows = measurements(paths)
    groups = {}
    for r in rows:
        groups.setdefault((r["family"], r["mode"], r["destination"], r["digits"], r["guard_digits"]), []).append(r)
    print(
        "| Family | Mode | Destination | Digits | Guard | Runs | Failed | Median seconds | Worst / transport error | Worst / both errors | Worst difference to record |"
    )
    print("|" + " --- |" * 3 + " ---: |" * 8)
    for group, members in sorted(groups.items()):
        good = [r for r in members if "error" not in r]
        seconds = sorted(r["seconds_median"] for r in good)

        def worst(name):
            values = [r[name] for r in good if r.get(name) is not None]
            return max(values) if values else None

        print(
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |".format(
                *group,
                len(members),
                len(members) - len(good),
                number(seconds[len(seconds) // 2]) if seconds else "-",
                number(worst("max_difference_over_transport_errors")),
                number(worst("max_difference_over_reported_errors")),
                number(worst("max_scaled_difference_to_recorded_values")),
            )
        )


def bank(paths):
    rows = list(records(paths))
    print(
        "| Family | Digits | Guard | Destinations | Failed | Median seconds | Mean seconds | Maximum seconds | "
        "Left double-double | Relaxed budget | Smallest verified | Worst path check |"
    )
    print("|" + " --- |" + " ---: |" * 11)
    for r in rows:
        if r.get("record") != "summary" or r.get("scenario") != "bank":
            continue
        members = [
            m
            for m in rows
            if m.get("record") == "measurement"
            and m.get("scenario") == "bank"
            and m["family"] == r["family"]
            and m["digits"] == r["digits"]
            and m["guard_digits"] == r["guard_digits"]
            and m["series_order"] == r["series_order"]
        ]
        verified = [m["verified_digits"] for m in members if "verified_digits" in m]
        checks = [m["max_difference_over_both_errors"] for m in members if m.get("max_difference_over_both_errors") is not None]
        print(
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |".format(
                r["family"],
                r["digits"],
                r["guard_digits"],
                r["destinations"],
                r["failed"],
                number(r["seconds_median"]),
                number(r["seconds_mean"]),
                number(r["seconds_maximum"]),
                r["left_double_double"],
                r["relaxed_budget"],
                min(verified) if verified else "-",
                number(max(checks)) if checks else "-",
            )
        )


def main():
    modes = {"timing": timing, "accuracy": accuracy, "summary": summary, "bank": bank}
    if len(sys.argv) < 3 or sys.argv[1] not in modes:
        sys.exit(__doc__)
    modes[sys.argv[1]](sys.argv[2:])


if __name__ == "__main__":
    main()
