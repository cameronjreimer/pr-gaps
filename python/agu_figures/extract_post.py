"""One-off: clip the 2018 EV1 returns (tiles c4r2, c5r2) to the LFDP cache extent + 20 m.

Writes $PR_GAPS_DATA/figures/agu2026/_cache/post_lfdp.npz (x, y, z float64; cls uint8).
Only the figures read it; the gap pipeline never does.
"""
import gzip
import sys
from pathlib import Path

import laspy
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CACHE, FIGCACHE, GLIHT  # noqa: E402

xyz = np.load(CACHE / "xyz.npy", mmap_mode="r")
pad = 20.0
x0, x1 = float(xyz[:, 0].min()) - pad, float(xyz[:, 0].max()) + pad
y0, y1 = float(xyz[:, 1].min()) - pad, float(xyz[:, 1].max()) + pad

parts = []
for tile in ("c4r2", "c5r2"):
    path = GLIHT / "PR_25April2018_EV1" / "lidar" / "las" / f"PR_25April2018_EV1_{tile}.las.gz"
    with gzip.open(path, "rb") as stream, laspy.open(stream) as reader:
        for chunk in reader.chunk_iterator(2_000_000):
            x, y = np.asarray(chunk.x), np.asarray(chunk.y)
            keep = (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)
            if keep.any():
                parts.append((x[keep], y[keep], np.asarray(chunk.z)[keep],
                              np.asarray(chunk.classification)[keep].astype(np.uint8)))
    print(tile, "done", sum(len(p[0]) for p in parts), flush=True)

x, y, z, c = (np.concatenate(a) for a in zip(*parts))
np.savez(FIGCACHE / "post_lfdp.npz", x=x, y=y, z=z, cls=c)
print("saved", len(x))
