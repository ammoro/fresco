#!/usr/bin/env python3
"""Plot NO.out or kernels.out blocks as 2D heatmaps in a multipage PDF.

Requires Matplotlib. Multiple kernel dump files can be passed together.
"""

from __future__ import annotations

import argparse
import math
from dataclasses import dataclass
from itertools import chain
from pathlib import Path
from typing import Iterator


@dataclass
class KernelBlock:
    identifiers: tuple[int, int, int]
    labels: tuple[str, str, str]
    rows: list[tuple[float, float, float, float]]


def read_blocks(path: Path) -> Iterator[KernelBlock]:
    metadata: tuple[int, int, int] | None = None
    labels: tuple[str, str, str] | None = None
    rows: list[tuple[float, float, float, float]] = []

    with path.open(encoding="ascii") as source:
        for line_number, line in enumerate(source, start=1):
            stripped = line.strip()
            if not stripped:
                if metadata is not None:
                    if labels is None:
                        raise ValueError(
                            f"{path}:{line_number}: missing block labels"
                        )
                    yield KernelBlock(metadata, labels, rows)
                    metadata = None
                    labels = None
                    rows = []
                continue

            if stripped.startswith("# block"):
                if metadata is not None:
                    yield KernelBlock(metadata, labels, rows)
                    rows = []
                fields = stripped.split()
                if len(fields) < 8:
                    raise ValueError(
                        f"{path}:{line_number}: malformed block header"
                    )
                try:
                    metadata = tuple(int(value) for value in fields[-3:])
                except ValueError as exc:
                    raise ValueError(
                        f"{path}:{line_number}: invalid block metadata"
                    ) from exc
                label_fields = fields[2:-3]
                if len(label_fields) != 3:
                    raise ValueError(
                        f"{path}:{line_number}: expected three block labels"
                    )
                labels = (label_fields[0], label_fields[1], label_fields[2])
                continue

            if stripped.startswith("#"):
                continue

            if metadata is None:
                raise ValueError(
                    f"{path}:{line_number}: data row outside a block"
                )

            fields = stripped.split()
            if len(fields) != 7:
                raise ValueError(
                    f"{path}:{line_number}: expected 7 columns, got "
                    f"{len(fields)}"
                )
            try:
                row_metadata = tuple(int(value) for value in fields[:3])
                values = tuple(float(value) for value in fields[3:])
            except ValueError as exc:
                raise ValueError(
                    f"{path}:{line_number}: invalid numeric value"
                ) from exc

            if row_metadata != metadata:
                raise ValueError(
                    f"{path}:{line_number}: row metadata does not match "
                    "the block header"
                )
            if not all(math.isfinite(value) for value in values):
                raise ValueError(f"{path}:{line_number}: non-finite value")
            rows.append(values)

    if metadata is not None:
        if labels is None:
            raise ValueError(f"{path}: missing block labels at end of file")
        yield KernelBlock(metadata, labels, rows)


def plot_block(
    block: KernelBlock,
    page: int,
    component: str,
    cmap: str,
    source_name: str,
):
    import matplotlib.pyplot as plt
    import numpy as np

    data = np.asarray(block.rows, dtype=float)
    if data.size == 0:
        raise ValueError(f"block {page} has no data")

    radii = np.unique(data[:, 0])
    displacements = np.unique(data[:, 1])
    expected_size = radii.size * displacements.size
    if data.shape[0] != expected_size:
        raise ValueError(
            f"block {page} is not a complete rectangular grid: "
            f"{data.shape[0]} rows for {expected_size} grid points"
        )

    radius_index = np.searchsorted(radii, data[:, 0])
    displacement_index = np.searchsorted(displacements, data[:, 1])
    values = np.full((displacements.size, radii.size), np.nan)
    occupied = np.zeros(values.shape, dtype=bool)
    if occupied[displacement_index, radius_index].any():
        raise ValueError(f"block {page} has duplicate grid points")
    occupied[displacement_index, radius_index] = True
    if not occupied.all():
        raise ValueError(f"block {page} has missing grid points")

    if component == "real":
        colors = data[:, 2]
        color_label = "Real part"
    elif component == "imag":
        colors = data[:, 3]
        color_label = "Imaginary part"
    elif component == "phase":
        colors = np.arctan2(data[:, 3], data[:, 2])
        color_label = "Phase (rad)"
    else:
        colors = np.hypot(data[:, 2], data[:, 3])
        color_label = "Magnitude"
    values[displacement_index, radius_index] = colors

    fig, axis = plt.subplots(figsize=(8, 6), constrained_layout=True)
    image = axis.pcolormesh(
        radii,
        displacements,
        values,
        shading="auto",
        cmap=cmap,
        rasterized=True,
    )
    axis.set_xlabel("Separation R (fm)")
    axis.set_ylabel("Displacement (fm)")
    identifiers = ", ".join(
        f"{label}={value}"
        for label, value in zip(block.labels, block.identifiers)
    )
    axis.set_title(
        f"{source_name}: block {page} | {identifiers} ({component})"
    )
    fig.colorbar(image, ax=axis, label=color_label)
    return fig


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Plot kernel dump files as a multipage PDF, "
            "with one heatmap per block."
        )
    )
    parser.add_argument(
        "inputs",
        type=Path,
        nargs="+",
        help="one or more NO.out or kernels.out files",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help=(
            "PDF output path (default: INPUT.COMPONENT.pdf for one input, "
            "nono_plots.COMPONENT.pdf for multiple inputs)"
        ),
    )
    parser.add_argument(
        "--component",
        choices=("magnitude", "real", "imag", "phase"),
        default="magnitude",
        help="quantity to plot (default: magnitude)",
    )
    parser.add_argument(
        "--cmap",
        help="Matplotlib colormap (default depends on component)",
    )
    args = parser.parse_args()

    for input_path in args.inputs:
        if not input_path.is_file():
            parser.error(f"input file does not exist: {input_path}")

    try:
        import matplotlib

        matplotlib.use("Agg")
        from matplotlib.backends.backend_pdf import PdfPages
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise SystemExit(
            "Matplotlib is required. Install it with "
            "`python -m pip install matplotlib`."
        ) from exc

    blocks = (
        (input_path, block)
        for input_path in args.inputs
        for block in read_blocks(input_path)
    )
    blocks = iter(blocks)
    try:
        first_input, first_block = next(blocks)
    except StopIteration:
        parser.error("no kernel blocks found in the input files")

    if args.output:
        output = args.output
    elif len(args.inputs) == 1:
        input_path = args.inputs[0]
        output = input_path.with_name(
            f"{input_path.name}.{args.component}.pdf"
        )
    else:
        output = Path(f"kernel_plots.{args.component}.pdf")
    output.parent.mkdir(parents=True, exist_ok=True)

    if args.cmap:
        cmap = args.cmap
    elif args.component == "phase":
        cmap = "twilight"
    elif args.component in ("real", "imag"):
        cmap = "coolwarm"
    else:
        cmap = "viridis"

    page_count = 0
    with PdfPages(output) as pdf:
        for page_count, (input_path, block) in enumerate(
            chain(((first_input, first_block),), blocks), start=1
        ):
            figure = plot_block(
                block,
                page_count,
                args.component,
                cmap,
                str(input_path),
            )
            pdf.savefig(figure)
            plt.close(figure)

    print(f"Wrote {page_count} kernel plots to {output}")


if __name__ == "__main__":
    main()
