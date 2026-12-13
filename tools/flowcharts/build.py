#!/usr/bin/env python
"""Build every MetaWrap2 diagram: write the .drawio sources and export them with draw.io.

    python flowcharts/build.py            # all diagrams
    python flowcharts/build.py overview   # just one

Each diagram is a Python file in diagrams/. Its .drawio file is written to drawio/ and can be
edited in draw.io. The PNG is exported to png/ by the draw.io desktop app. The overview is also
copied to docs/figures/ for the README and the docs site.
"""

from __future__ import annotations

import importlib
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
#: HERE is <repo>/tools/flowcharts, so the repository is two levels up. Taking one level gave
#: tools/docs/figures/, which does not exist, and the copy below raised FileNotFoundError after
#: the export had already succeeded.
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "diagrams"))

from drawio import export

DIAGRAMS = [
    "overview",
    "end_to_end",
    "reads_and_assembly",
    "binning",
    "bin_refinement",
    "reassemble_bins",
    "genome_catalogue",
    "function",
    "beyond_bins",
]
#: Diagrams the docs embed, copied to docs/figures/ under these names.
PUBLISHED = {"overview": "metawrap2_overview.png"}


def main(names) -> int:
    for name in names or DIAGRAMS:
        diagram = importlib.import_module(name).build()
        source = diagram.save(os.path.join(HERE, "drawio"))
        png = os.path.join(HERE, "png", name + ".png")
        export(source, png)
        print("wrote", os.path.relpath(png, os.path.dirname(HERE)))
        if name in PUBLISHED:
            published = os.path.join(REPO, "docs", "figures", PUBLISHED[name])
            shutil.copyfile(png, published)
            print("copied to", os.path.relpath(published, REPO))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
