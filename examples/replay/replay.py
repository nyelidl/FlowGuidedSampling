"""Explore recorded 5TI7 PaCS-MD selections using only the Python standard library."""

import argparse
import csv
from pathlib import Path
from statistics import median

DATA = Path(__file__).with_name("5ti7.csv")
METHODS = ("Distance", "FM")
METRICS = ("Pocket distance", "Ligand RMSD")
REPLICAS = range(1, 6)
CYCLES = range(1, 101)


def read_runs():
    """Return four series per replicate in CSV column order, starting at cycle 1."""
    with DATA.open(encoding="utf-8", newline="") as stream:
        records = csv.reader(stream)
        next(records)
        rows = list(records)
    if [(int(r), int(c)) for r, c, *_ in rows] != [(r, c) for r in REPLICAS for c in CYCLES]:
        raise ValueError("Expected all 100 cycles of each of five matched 5TI7 runs.")
    runs = {}
    for replica in REPLICAS:
        values = [list(map(float, record[2:])) for record in rows if int(record[0]) == replica]
        if any(len(row) != 4 or any(not 0 <= x <= 25 for x in row) for row in values):
            raise ValueError(f"Unexpected measurements in {DATA.name}, replicate {replica}.")
        runs[replica] = list(zip(*values))
    return runs


def chart(replica, series, cycle):
    """Draw the two metrics at the same scale, with the selected cycle marked."""
    items = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1024" height="454" '
        'viewBox="0 0 1024 454" font-family="Arial, sans-serif" fill="#2a3039" role="img">',
        f'<title>5TI7 paired PaCS-MD results, replicate {replica}</title>',
        '<desc>Distance guidance is dashed gray. Flow matching is solid purple. '
        'The charts show the selected configuration in each cycle.</desc>',
        '<rect width="1024" height="454" fill="#fff"/>',
        '<path d="M32 70H992" stroke="#d1d6d8"/>',
    ]

    def label(x, y, text, size=16, attrs=""):
        items.append(f'<text x="{x}" y="{y}" font-size="{size}" {attrs}>{text}</text>')

    label(32, 45, "5TI7", 28, 'font-weight="bold"')
    label(119, 43, "PaCS-MD", 21, 'fill="#526270"')
    label(815, 43, f"Replicate {replica} of 5", 18, 'text-anchor="end" fill="#526270"')
    label(992, 43, f"Cycle {cycle} of 100", 18,
          'text-anchor="end" font-weight="bold"')

    for panel, metric in enumerate(METRICS):
        left = 64 + 500 * panel
        right = left + 420
        label(left, 111, f"{metric} (Å)", 22, 'font-weight="bold"')
        for value in range(0, 26, 5):
            y = 378 - value * 8
            items.append(f'<path d="M{left} {y}H{right}" stroke="#dce3e8"/>')
            label(left - 14, y + 5, value, attrs='text-anchor="end" fill="#526270"')
        xs = [left + (c - 1) * (right - left) / 99 for c in CYCLES]
        for tick in (1, 20, 40, 60, 80, 100):
            label(round(xs[tick - 1]), 404, tick, attrs='text-anchor="middle" fill="#526270"')
        label(left + 210, 435, "PaCS-MD cycle", 17, 'text-anchor="middle" fill="#526270"')
        items.append(f'<path d="M0 170V378" transform="translate({xs[cycle-1]:.2f})" '
                     'stroke="#526270" stroke-width="1.5" stroke-dasharray="3 4"/>')
        for j, method in enumerate(METHODS):
            color = ("#8793a2", "#8851D6")[j]
            dash = '' if j else ' stroke-dasharray="8 6"'
            values = series[2 * panel + j]
            ys = [378 - 8 * value for value in values]
            points = " ".join(f"{x:.2f},{y:.2f}" for x, y in zip(xs, ys))
            x0 = left + j * 235
            items.append(f'<path d="M{x0} 143h38" stroke="{color}" stroke-width="4"{dash}/>')
            label(x0 + 47, 149, method, 18)
            label(x0 + (87 if j else 136), 149, f"{values[cycle-1]:.2f}", 19,
                  'font-weight="bold"')
            items.append(f'<polyline fill="none" stroke="{color}" stroke-width="3.5"{dash} '
                         f'stroke-linejoin="round" points="{points}"/>')
            items.append(f'<circle cx="{xs[cycle-1]:.2f}" cy="{ys[cycle-1]:.2f}" r="{5 if j else 8}" '
                         f'fill="{color}" stroke="white" stroke-width="2"/>')
    return "\n".join(items + ["</svg>", ""])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replica", type=int, choices=REPLICAS, default=1)
    parser.add_argument("--cycle", type=int, choices=CYCLES, metavar="1-100", default=40)
    parser.add_argument("--svg", type=Path, help="write a comparison chart for this replicate")
    args = parser.parse_args()
    if args.svg and args.svg.suffix.lower() != ".svg":
        parser.error(f"Choose a .svg file for {args.svg}")
    runs = read_runs()
    data = runs[args.replica]
    print(f"5TI7  |  replicate {args.replica}  |  cycle {args.cycle}  |  recorded PaCS-MD")
    print(f"{'Measurement (Å)':<30}{METHODS[0]:>12}{METHODS[1]:>12}")
    for i, name in enumerate(METRICS):
        a, b = data[2 * i : 2 * i + 2]
        print(f"{name:<30}{a[args.cycle-1]:12.2f}{b[args.cycle-1]:12.2f}")
    finals = [median(run[k][-1] for run in runs.values()) for k in (2, 3)]
    print(f"{'Median final RMSD (5 starts)':<30}{finals[0]:12.2f}{finals[1]:12.2f}")
    if args.svg:
        args.svg.write_text(chart(args.replica, data, args.cycle), encoding="utf-8")
        print(f"Saved {args.svg}")


if __name__ == "__main__":
    main()
