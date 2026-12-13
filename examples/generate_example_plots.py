#!/usr/bin/env python3
"""Generate every README example or one scenario, e.g. ``miami``.

Run from the directory that should receive ``examples/{matplotlib,plotly,bokeh}/``.
Plots with a recombination overlay fetch the canine maps on first use.
"""

import argparse
import warnings
from pathlib import Path


def save_figure(export):
    path = Path("examples", export.backend, export.filename)
    path.parent.mkdir(parents=True, exist_ok=True)
    figure = export.plot(export.backend)
    if export.backend == "matplotlib":
        import matplotlib.pyplot as plt

        try:
            figure.savefig(path, dpi=150, bbox_inches="tight")
        finally:
            plt.close(figure)
    elif export.backend == "plotly":
        figure.write_html(path, include_plotlyjs="cdn")
    else:
        from bokeh.io import save
        from bokeh.resources import CDN

        save(figure, filename=str(path), resources=CDN, title=export.title)
    print(f"   Saved: {path}")


def main(argv=None):
    import matplotlib

    matplotlib.use("Agg")
    if __package__:
        from .gallery import scenarios
    else:  # python examples/generate_example_plots.py
        from gallery import scenarios

    parser = argparse.ArgumentParser(description=__doc__)
    names = sorted({job.plot.__name__ for job in scenarios.EXPORTS})
    parser.add_argument("scenario", nargs="?", choices=names, help="default: all")
    selected = parser.parse_args(argv).scenario
    jobs = [job for job in scenarios.EXPORTS if selected in (None, job.plot.__name__)]

    # pyLocusZoom warns when a layer is skipped. Never publish a partial plot.
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        if any(job.plot in scenarios.NEEDS_MAPS for job in jobs):
            from pylocuszoom import download_canine_recombination_maps

            download_canine_recombination_maps()
        for job in jobs:
            save_figure(job)


if __name__ == "__main__":
    main()
