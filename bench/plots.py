"""Generate benchmark comparison plots (PNG via matplotlib when available, plus standalone SVG)."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from xml.sax.saxutils import escape

_PALETTE = ["#3b82f6", "#10b981", "#f59e0b", "#ef4444", "#8b5cf6"]


def _load_metrics(tsv_path: Path) -> list[dict[str, str]]:
    with tsv_path.open("rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _render_svg_bar_chart(
    rows: list[dict[str, str]],
    panels: list[tuple[str, str, bool]],
    out_svg: Path,
    title: str = "Superbubble Assembler Benchmark Comparison",
) -> None:
    """Render a multi-panel bar chart SVG without external dependencies."""
    panel_w = 340
    panel_h = 240
    margin = 24
    total_w = len(panels) * panel_w + (len(panels) + 1) * margin
    total_h = panel_h + 70

    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{total_w}" height="{total_h}" '
        f'viewBox="0 0 {total_w} {total_h}" style="font-family: sans-serif; background: #ffffff;">',
        f'<text x="{total_w / 2:.1f}" y="26" text-anchor="middle" font-size="16" '
        f'font-weight="bold" fill="#111827">{escape(title)}</text>',
    ]

    for p_idx, (col, panel_title, is_pct) in enumerate(panels):
        x0 = margin + p_idx * (panel_w + margin)
        y0 = 45
        plot_l = x0 + 52
        plot_r = x0 + panel_w - 16
        plot_t = y0 + 28
        plot_b = y0 + panel_h - 38
        pw = plot_r - plot_l
        ph = plot_b - plot_t

        lines.append(
            f'<rect x="{x0}" y="{y0}" width="{panel_w}" height="{panel_h}" '
            f'rx="8" fill="#f9fafb" stroke="#e5e7eb" />'
        )
        lines.append(
            f'<text x="{x0 + panel_w / 2:.1f}" y="{y0 + 18}" text-anchor="middle" '
            f'font-size="13" font-weight="bold" fill="#1f2937">{escape(panel_title)}</text>'
        )

        vals = [float(r.get(col, 0) or 0) for r in rows]
        max_v = 1.0 if is_pct else max(vals + [1.0]) * 1.15

        lines.append(f'<line x1="{plot_l}" y1="{plot_t}" x2="{plot_l}" y2="{plot_b}" stroke="#9ca3af" />')
        lines.append(f'<line x1="{plot_l}" y1="{plot_b}" x2="{plot_r}" y2="{plot_b}" stroke="#9ca3af" />')
        for frac in (0.0, 0.5, 1.0):
            gy = plot_b - frac * ph
            tick_val = max_v * frac
            lbl = f"{tick_val * 100:.0f}%" if is_pct else f"{tick_val:.0f}"
            lines.append(
                f'<line x1="{plot_l}" y1="{gy:.1f}" x2="{plot_r}" y2="{gy:.1f}" '
                f'stroke="#e5e7eb" stroke-dasharray="3,3" />'
            )
            lines.append(
                f'<text x="{plot_l - 6}" y="{gy + 4:.1f}" text-anchor="end" '
                f'font-size="10" fill="#6b7280">{lbl}</text>'
            )

        n = max(1, len(rows))
        slot = pw / n
        bar_w = min(48.0, slot * 0.6)

        for idx, r in enumerate(rows):
            val = float(r.get(col, 0) or 0)
            bh = (val / max_v) * ph if max_v > 0 else 0.0
            bx = plot_l + idx * slot + (slot - bar_w) / 2
            by = plot_b - bh
            color = _PALETTE[idx % len(_PALETTE)]
            val_lbl = f"{val * 100:.1f}%" if is_pct else f"{int(round(val))}"
            mode_lbl = r.get("label", str(idx))

            lines.append(
                f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" '
                f'rx="3" fill="{color}" />'
            )
            lines.append(
                f'<text x="{bx + bar_w / 2:.1f}" y="{max(plot_t + 10, by - 4):.1f}" '
                f'text-anchor="middle" font-size="10" font-weight="bold" fill="#111827">{val_lbl}</text>'
            )
            lines.append(
                f'<text x="{bx + bar_w / 2:.1f}" y="{plot_b + 16}" '
                f'text-anchor="middle" font-size="11" fill="#374151">{escape(mode_lbl)}</text>'
            )

    lines.append("</svg>")
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    out_svg.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _try_render_matplotlib(
    rows: list[dict[str, str]],
    panels: list[tuple[str, str, bool]],
    out_png: Path,
    title: str = "Superbubble Assembler Benchmark Comparison",
) -> bool:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False

    fig, axes = plt.subplots(1, len(panels), figsize=(4.2 * len(panels), 4.0))
    if len(panels) == 1:
        axes = [axes]

    labels = [r.get("label", str(i)) for i, r in enumerate(rows)]
    colors = [_PALETTE[i % len(_PALETTE)] for i in range(len(rows))]

    for ax, (col, panel_title, is_pct) in zip(axes, panels):
        vals = [float(r.get(col, 0) or 0) * (100.0 if is_pct else 1.0) for r in rows]
        bars = ax.bar(labels, vals, color=colors)
        ax.set_title(panel_title)
        if is_pct:
            ax.set_ylim(0, 110)
            ax.set_ylabel("%")
        for bar, v in zip(bars, vals):
            txt = f"{v:.1f}%" if is_pct else f"{int(round(v))}"
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height(), txt, ha="center", va="bottom", fontsize=9)

    fig.suptitle(title)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    return True


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Plot assembler benchmark metrics across modes.")
    parser.add_argument("--metrics", required=True, help="Summary TSV produced by bench/evaluate.py.")
    parser.add_argument("--out-dir", default="bench/out", help="Output directory for charts. Default: bench/out.")
    parser.add_argument("--title", default="Superbubble Assembler Benchmark Comparison", help="Chart title.")
    args = parser.parse_args(argv)

    rows = _load_metrics(Path(args.metrics))
    if not rows:
        raise SystemExit(f"No rows found in {args.metrics}")

    out_dir = Path(args.out_dir)
    panels = [
        ("n50", "N50 (bp)", False),
        ("genome_fraction", "Genome Fraction", True),
        ("both_alleles_recall", "Both-Alleles Recall", True),
        ("switch_errors", "Switch Errors", False),
    ]

    svg_path = out_dir / "benchmark_comparison.svg"
    _render_svg_bar_chart(rows, panels, svg_path, title=args.title)
    print(f"[plots] wrote {svg_path}")

    png_path = out_dir / "benchmark_comparison.png"
    if _try_render_matplotlib(rows, panels, png_path, title=args.title):
        print(f"[plots] wrote {png_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
