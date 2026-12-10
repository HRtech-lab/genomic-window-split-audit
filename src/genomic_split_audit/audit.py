"""Read genomic split manifests and write exact coordinate audit results."""

import csv
import gzip
import re
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from .intervals import OtherSplits, Union, Window, gap, order

# GRCh38 primary chromosomes in reference order.
LENGTHS = dict(
    zip(
        (*(f"chr{i}" for i in range(1, 23)), "chrX", "chrY", "chrM"),
        (
            248956422,
            242193529,
            198295559,
            190214555,
            181538259,
            170805979,
            159345973,
            145138636,
            138394717,
            133797422,
            135086622,
            133275309,
            114364328,
            107043718,
            101991189,
            90338345,
            83257441,
            80373285,
            58617616,
            64444167,
            46709983,
            50818468,
            156040895,
            57227415,
            16569,
        ),
    )
)
ALIASES = {chrom[3:]: chrom for chrom in LENGTHS} | {"MT": "chrM"}
COLUMNS = ("chrom", "start", "end", "window_id", "split")
OUTCOMES = ("overlap", "within_buffer", "clear", "no_other_split_on_chromosome")
IDENTIFIER = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]*")


def load_windows(path: Path) -> list[Window]:
    opener = gzip.open if path.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
    with opener(path, "rt", newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        if tuple(reader.fieldnames or ()) != COLUMNS:
            raise ValueError("expected tab-separated columns " + ", ".join(COLUMNS))
        windows = []
        seen = set()
        for row in reader:
            context = f"input line {reader.line_num}"
            if None in row or any(not item for item in row.values()):
                raise ValueError(f"{context}: wrong field count or empty field")
            chrom, start, end, name, split = (row[column] for column in COLUMNS)
            chrom = ALIASES.get(chrom, chrom)
            if chrom not in LENGTHS:
                raise ValueError(f"{context}: unsupported GRCh38 chromosome {chrom!r}")
            if not (start.isascii() and start.isdigit() and end.isascii() and end.isdigit()):
                raise ValueError(f"{context}: coordinates must be non-negative integers")
            left, right = int(start), int(end)
            if not 0 <= left < right <= LENGTHS[chrom]:
                raise ValueError(f"{context}: invalid half-open GRCh38 interval")
            if not IDENTIFIER.fullmatch(name) or not IDENTIFIER.fullmatch(split):
                raise ValueError(f"{context}: invalid window or split identifier")
            if name in seen:
                raise ValueError(f"{context}: duplicate window identifier {name!r}")
            seen.add(name)
            windows.append(Window(chrom, left, right, name, split))
    if len({window.split for window in windows}) < 2:
        raise ValueError("the manifest must include at least two splits")
    return windows


def audit(windows: list[Window], buffer: int, output: Path) -> dict:
    by_chromosome = defaultdict(list)
    for window in windows:
        by_chromosome[window.chrom].append(window)
    split_names = sorted({window.split for window in windows})
    summaries = {name: Counter(dict.fromkeys(OUTCOMES, 0)) for name in split_names}
    pairs: Counter[tuple[str, str]] = Counter()
    pair_chromosomes: dict = defaultdict(dict)
    with (output / "windows.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                *COLUMNS,
                "length_bp",
                "cross_split_overlap_bp",
                "cross_split_overlap_fraction",
                "nearest_window_id",
                "nearest_split",
                "gap_bp",
                "status",
            )
        )
        for chrom in LENGTHS:
            if chrom not in by_chromosome:
                continue
            ordered = sorted(by_chromosome[chrom], key=order)
            by_split = defaultdict(list)
            for window in ordered:
                by_split[window.split].append(window)
            unions = {name: Union(items) for name, items in by_split.items()}
            for first, second in combinations(sorted(unions), 2):
                shared = unions[first].shared_bases(unions[second])
                if shared:
                    pairs[first, second] += shared
                    pair_chromosomes[first, second][chrom] = shared
            for name, items in sorted(by_split.items()):
                others = OtherSplits([window for window in ordered if window.split != name])
                for window in items:
                    other = others.nearest(window)
                    shared = others.union.covered(window.start, window.end)
                    distance = gap(window, other) if other else None
                    if distance is None:
                        status = "no_other_split_on_chromosome"
                    elif shared:
                        status = "overlap"
                    elif distance <= buffer:
                        status = "within_buffer"
                    else:
                        status = "clear"
                    summaries[name][status] += 1
                    writer.writerow(
                        (
                            chrom,
                            window.start,
                            window.end,
                            window.name,
                            name,
                            window.length,
                            shared,
                            f"{shared / window.length:.8g}",
                            other.name if other else ".",
                            other.split if other else ".",
                            distance if distance is not None else ".",
                            status,
                        )
                    )
    return {
        "assembly": "GRCh38",
        "coordinates": "zero-based half-open",
        "buffer_bp": buffer,
        "total_windows": len(windows),
        "splits": {name: dict(counts) for name, counts in summaries.items()},
        "pairwise_overlap": [
            {
                "splits": [first, second],
                "shared_unique_bp": pairs[first, second],
                "by_chromosome": pair_chromosomes.get((first, second), {}),
            }
            for first, second in combinations(split_names, 2)
        ],
    }
