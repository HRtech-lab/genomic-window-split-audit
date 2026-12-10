"""Index genomic windows for overlap, distance and unique-base coverage queries."""

from bisect import bisect_left
from collections.abc import Iterable
from dataclasses import dataclass


@dataclass(frozen=True)
class Window:
    chrom: str
    start: int
    end: int
    name: str
    split: str

    @property
    def length(self) -> int:
        return self.end - self.start


def order(window: Window) -> tuple[int, int, str]:
    return window.start, window.end, window.name


def overlap(first: Window, second: Window) -> int:
    return max(0, min(first.end, second.end) - max(first.start, second.start))


def gap(first: Window, second: Window) -> int:
    return max(0, first.start - second.end, second.start - first.end)


class Union:
    """Merged half-open intervals with cumulative length at each boundary."""

    def __init__(self, ordered: Iterable[Window]):
        merged: list[tuple[int, int]] = []
        for window in ordered:
            if merged and window.start <= merged[-1][1]:
                start, end = merged[-1]
                merged[-1] = start, max(end, window.end)
            else:
                merged.append((window.start, window.end))
        self.ranges = merged
        self.starts = [start for start, _ in merged]
        self.prefix = [0]
        for start, end in merged:
            self.prefix.append(self.prefix[-1] + end - start)

    def before(self, coordinate: int) -> int:
        index = bisect_left(self.starts, coordinate) - 1
        if index < 0:
            return 0
        start, end = self.ranges[index]
        return self.prefix[index] + min(coordinate, end) - start

    def covered(self, start: int, end: int) -> int:
        return self.before(end) - self.before(start)

    def shared_bases(self, other: "Union") -> int:
        total = 0
        right = iter(other.ranges)
        current = next(right, None)
        for start, end in self.ranges:
            while current is not None and current[1] <= start:
                current = next(right, None)
            while current is not None and current[0] < end:
                total += min(end, current[1]) - max(start, current[0])
                if current[1] > end:
                    break
                current = next(right, None)
        return total


class OtherSplits:
    """A prefix maximum end gives a nearest candidate even for nested windows."""

    def __init__(self, ordered: list[Window]):
        self.windows = ordered
        self.starts = [window.start for window in ordered]
        self.union = Union(ordered)
        self.farthest_end: list[Window] = []
        for window in ordered:
            previous = self.farthest_end[-1] if self.farthest_end else window
            self.farthest_end.append(window if window.end > previous.end else previous)

    def nearest(self, query: Window) -> Window | None:
        boundary = bisect_left(self.starts, query.end)
        choices = []
        if boundary:
            choices.append(self.farthest_end[boundary - 1])
        if boundary < len(self.windows):
            choices.append(self.windows[boundary])
        return min(
            choices,
            key=lambda other: (gap(query, other), -overlap(query, other), order(other)),
            default=None,
        )
