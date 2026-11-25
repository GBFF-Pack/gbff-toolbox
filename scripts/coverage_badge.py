"""Combined line coverage of the Rust and Python code, as a badge.

Reads the two reports written by scripts/coverage.sh:

    coverage-rust.lcov    Rust line coverage (lcov)
    coverage-python.xml   Python line coverage (Cobertura XML)

prints a Markdown summary table (for $GITHUB_STEP_SUMMARY) and, with
--svg, writes a coverage badge.

Usage:
    python scripts/coverage_badge.py coverage-rust.lcov coverage-python.xml --svg coverage.svg
"""

from __future__ import annotations

import argparse
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Tuple


def lcov_lines(path: Path) -> Tuple[int, int]:
    """(covered, total) lines of an lcov report, summed over all files."""
    covered = total = 0
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("LH:"):
            covered += int(line[3:])
        elif line.startswith("LF:"):
            total += int(line[3:])
    return covered, total


def cobertura_lines(path: Path) -> Tuple[int, int]:
    """(covered, total) lines of a Cobertura XML report."""
    root = ET.parse(path).getroot()
    return int(root.get("lines-covered", 0)), int(root.get("lines-valid", 0))


def percent(covered: int, total: int) -> float:
    return 100.0 * covered / total if total else 0.0


def badge_color(value: float) -> str:
    for threshold, color in ((90, "#4c1"), (80, "#97ca00"), (70, "#a4a61d"), (60, "#dfb317"), (50, "#fe7d37")):
        if value >= threshold:
            return color
    return "#e05d44"


def badge_svg(label: str, value: str, color: str) -> str:
    """A flat badge in the style of shields.io."""
    # Approximate text widths for 11px Verdana.
    label_width = 6 * len(label) + 12
    value_width = 7 * len(value) + 12
    width = label_width + value_width
    return f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="20" role="img" aria-label="{label}: {value}">
  <title>{label}: {value}</title>
  <linearGradient id="s" x2="0" y2="100%">
    <stop offset="0" stop-color="#bbb" stop-opacity=".1"/>
    <stop offset="1" stop-opacity=".1"/>
  </linearGradient>
  <clipPath id="r"><rect width="{width}" height="20" rx="3" fill="#fff"/></clipPath>
  <g clip-path="url(#r)">
    <rect width="{label_width}" height="20" fill="#555"/>
    <rect x="{label_width}" width="{value_width}" height="20" fill="{color}"/>
    <rect width="{width}" height="20" fill="url(#s)"/>
  </g>
  <g fill="#fff" text-anchor="middle" font-family="Verdana,Geneva,DejaVu Sans,sans-serif" font-size="11">
    <text x="{label_width / 2}" y="15" fill="#010101" fill-opacity=".3">{label}</text>
    <text x="{label_width / 2}" y="14">{label}</text>
    <text x="{label_width + value_width / 2}" y="15" fill="#010101" fill-opacity=".3">{value}</text>
    <text x="{label_width + value_width / 2}" y="14">{value}</text>
  </g>
</svg>
"""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("rust_lcov", type=Path)
    parser.add_argument("python_xml", type=Path)
    parser.add_argument("--svg", type=Path, help="write a coverage badge to this file")
    args = parser.parse_args()

    rust = lcov_lines(args.rust_lcov)
    python = cobertura_lines(args.python_xml)
    combined = (rust[0] + python[0], rust[1] + python[1])

    print("| Code | Covered lines | Total lines | Coverage |")
    print("|---|---:|---:|---:|")
    for name, (covered, total) in (("Rust", rust), ("Python", python), ("**Total**", combined)):
        print(f"| {name} | {covered} | {total} | {percent(covered, total):.1f}% |")

    total_percent = percent(*combined)
    if args.svg:
        args.svg.write_text(badge_svg("coverage", f"{total_percent:.0f}%", badge_color(total_percent)), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
