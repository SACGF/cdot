#!/usr/bin/env python3
"""Render Figure 2 (submitted ClinVar strings matched by cdot, by UTA and by VVTA, by the
year a pair was first submitted) from clinvar_submitted_by_year.csv.

Grouped bars, cdot, UTA and VVTA for each year, with the number of pairs under each group.
The years to 2015 are one group, as aggregate_clinvar_submitted.py writes them.

Dependency-free (writes SVG directly, like make_positional_figure.py). Colors are
blue #2a78d6, green #008300 and magenta #e24d8b, which pass the palette validator as a set
(colour-blind separation included); the series are also told apart by position (cdot always left), the value above
each bar and the legend. Static print figure: light surface only.

Usage:
    python paper/scripts/make_submitted_year_figure.py \
        [--facts paper/empirical_results/clinvar_submitted_by_year.csv] \
        [--out paper/figures/figure2_submitted_by_year.svg]
"""
import argparse
from pathlib import Path

from vibepaper.facts import read_facts

INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
SURFACE = "#ffffff"
SERIES = [("cdot", "#2a78d6", "cdot"), ("uta", "#008300", "UTA"), ("vvta", "#e24d8b", "VVTA")]
FONT = "font-family=\"system-ui, -apple-system, 'Segoe UI', sans-serif\""

BAR_W = 27
BAR_GAP = 2
GROUP_W = 108
PLOT_H = 220
MARGIN_L, MARGIN_T = 64, 44


def read_years(path):
    """[(label, n, {series: pct})] in year order."""
    facts = read_facts(path)
    years = [field[1:-2] for field in facts if field.startswith("y") and field.endswith("_n")]
    return [(year.replace("_", "–"), int(facts[f"y{year}_n"]),
             {key: float(facts[f"y{year}_{key}_pct"]) for key, _color, _name in SERIES})
            for year in years]


def ypos(pct):
    return MARGIN_T + PLOT_H * (1 - pct / 100.0)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--facts", default="paper/empirical_results/clinvar_submitted_by_year.csv")
    ap.add_argument("--out", default="paper/figures/figure2_submitted_by_year.svg")
    args = ap.parse_args()

    years = read_years(args.facts)
    plot_w = GROUP_W * len(years)
    width = MARGIN_L + plot_w + 16
    height = MARGIN_T + PLOT_H + 62
    y_base = ypos(0)
    parts = []

    for pct in (0, 25, 50, 75, 100):
        y = ypos(pct)
        parts.append(f'<line x1="{MARGIN_L}" y1="{y:.1f}" x2="{MARGIN_L + plot_w}" y2="{y:.1f}" '
                     f'stroke="{GRID}" stroke-width="1"/>')
        parts.append(f'<text x="{MARGIN_L - 8}" y="{y + 3.5:.1f}" fill="{MUTED}" '
                     f'font-size="11" text-anchor="end">{pct}</text>')

    for i, (label, n, pcts) in enumerate(years):
        centre = MARGIN_L + (i + 0.5) * GROUP_W
        for j, (key, color, _name) in enumerate(SERIES):
            x = centre + (j - len(SERIES) / 2) * (BAR_W + BAR_GAP) + BAR_GAP / 2
            y = ypos(pcts[key])
            parts.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{BAR_W}" '
                         f'height="{y_base - y:.1f}" fill="{color}"/>')
            parts.append(f'<text x="{x + BAR_W / 2:.1f}" y="{y - 4:.1f}" fill="{INK2}" '
                         f'font-size="9.5" text-anchor="middle">{pcts[key]:.1f}</text>')
        parts.append(f'<text x="{centre:.1f}" y="{y_base + 16:.1f}" fill="{INK}" '
                     f'font-size="11" text-anchor="middle">{label}</text>')
        parts.append(f'<text x="{centre:.1f}" y="{y_base + 31:.1f}" fill="{MUTED}" '
                     f'font-size="9.5" text-anchor="middle">n={n:,}</text>')

    parts.append(f'<line x1="{MARGIN_L}" y1="{y_base:.1f}" x2="{MARGIN_L + plot_w}" '
                 f'y2="{y_base:.1f}" stroke="{AXIS}" stroke-width="1"/>')
    parts.append(f'<text x="{MARGIN_L + plot_w / 2:.1f}" y="{y_base + 52:.1f}" fill="{INK2}" '
                 'font-size="11.5" text-anchor="middle">Year the pair was first submitted to ClinVar</text>')
    parts.append(f'<text x="14" y="{MARGIN_T + PLOT_H / 2:.0f}" fill="{INK2}" font-size="11.5" '
                 f'text-anchor="middle" transform="rotate(-90 14 {MARGIN_T + PLOT_H / 2:.0f})">'
                 'Submitted pairs matched (%)</text>')

    lx = MARGIN_L
    for _key, color, name in SERIES:
        parts.append(f'<rect x="{lx}" y="10" width="12" height="12" fill="{color}"/>')
        parts.append(f'<text x="{lx + 18}" y="20.5" fill="{INK2}" font-size="12">{name}</text>')
        lx += 70

    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}"\n'
           f'     {FONT} font-size="12">\n'
           f'<rect width="{width}" height="{height}" fill="{SURFACE}"/>\n'
           + "\n".join(parts) + "\n</svg>\n")
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(svg)
    print(f"Written: {out}")


if __name__ == "__main__":
    main()
