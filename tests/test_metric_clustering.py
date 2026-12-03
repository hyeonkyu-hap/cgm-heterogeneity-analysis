"""Verify Response 3-5's four domains and outputs on synthetic metrics."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

from PIL import Image
import fitz
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "python/reviewer/Response03_05_metric_clustering.py"


def main():
    rng = np.random.default_rng(153)
    anchors = ["above_180", "cv_glu", "TITR", "below_70"]
    domains = ["Hyperglycemia", "Glycemic variability", "Euglycemia", "Hypoglycemia"]
    n = 80
    centered = rng.normal(size=(n, 4))
    centered -= centered.mean(axis=0)
    independent, _ = np.linalg.qr(centered)
    values = {"id": [f"synthetic_{i}" for i in range(n)]}
    for key in ["active_percent", "roc", "X0", "CVmean"]:
        values[key] = np.zeros(n)
    expected = {}
    for i, (anchor, domain) in enumerate(zip(anchors, domains)):
        values[anchor] = independent[:, i]
        alias = f"companion_{i}"
        values[alias] = values[anchor] + rng.normal(scale=.002, size=n)
        expected.update({anchor: domain, alias: domain})

    with TemporaryDirectory(prefix="cgm_synthetic_dendrogram_") as tmp:
        directory = Path(tmp)
        csv = directory / "input.csv"
        out = directory / "output"
        pd.DataFrame(values).to_csv(csv, index=False)
        subprocess.run([sys.executable, str(SCRIPT), str(csv), str(out)], check=True,
                       env={**os.environ, "MPLBACKEND": "Agg",
                            "MPLCONFIGDIR": str(directory / "mpl")})
        reports = {p.suffix: p for p in out.iterdir()}
        assert set(reports) == {".csv", ".pdf", ".tif"}
        membership = pd.read_csv(reports[".csv"])
        assert dict(zip(membership.metric, membership.domain)) == expected
        with fitz.open(reports[".pdf"]) as doc:
            assert len(doc) == 1
            assert all(domain in doc[0].get_text() for domain in domains)
        with Image.open(reports[".tif"]) as img:
            assert img.n_frames == 1 and img.info["dpi"] == (600, 600)
    print("PASS: synthetic 4-domain membership, PDF and 600-dpi TIFF.")


if __name__ == "__main__":
    main()
