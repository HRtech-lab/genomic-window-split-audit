"""Check for shared human genomic coordinates across machine learning splits."""

import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .audit import audit, load_windows


def render(summary: dict) -> str:
    lines = [
        "# Genomic Window Split Audit",
        "",
        f"{summary['total_windows']:,} windows across {len(summary['splits'])} splits. "
        f"The proximity buffer is {summary['buffer_bp']:,} bp.",
        "",
        "| Split | Overlap | Within buffer | Clear | No other split on chromosome |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for name, counts in summary["splits"].items():
        lines.append(
            f"| {name} | {counts['overlap']:,} | {counts['within_buffer']:,} | "
            f"{counts['clear']:,} | {counts['no_other_split_on_chromosome']:,} |"
        )
    lines.extend(
        (
            "",
            "| Split pair | Shared unique bases |",
            "| --- | ---: |",
        )
    )
    for item in summary["pairwise_overlap"]:
        first, second = item["splits"]
        lines.append(f"| {first} / {second} | {item['shared_unique_bp']:,} |")
    lines.extend(
        (
            "",
            "The audit compares coordinates. Sequence similarity and other forms of leakage "
            "require independent checks.",
            "",
        )
    )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="genomic-split-audit", description=__doc__)
    parser.add_argument(
        "manifest", type=Path, help="tab-separated genomic windows and split labels"
    )
    parser.add_argument("--buffer-bp", type=int, default=0, help="inclusive gap threshold [0]")
    parser.add_argument("--output", type=Path, required=True, help="new output directory")
    parser.add_argument(
        "--fail-on-overlap",
        action="store_true",
        help="write reports and exit 1 if any windows share bases",
    )
    options = parser.parse_args(argv)
    if options.buffer_bp < 0:
        parser.error("--buffer-bp must be non-negative")
    output = options.output.absolute()
    if output.exists() or output.is_symlink():
        parser.error(f"output already exists: {output}")
    try:
        windows = load_windows(options.manifest)
        with TemporaryDirectory(prefix=".genomic-split-audit-", dir=output.parent) as temporary:
            stage = Path(temporary) / "results"
            stage.mkdir()
            result = audit(windows, options.buffer_bp, stage)
            (stage / "summary.json").write_text(
                json.dumps(result, indent=2) + "\n", encoding="utf-8"
            )
            (stage / "report.md").write_text(render(result), encoding="utf-8")
            stage.rename(output)
    except (OSError, ValueError, EOFError, csv.Error) as error:
        parser.exit(2, f"genomic-split-audit: {error}\n")
    print(output)
    if options.fail_on_overlap and any(counts["overlap"] for counts in result["splits"].values()):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
