"""Smoke-test the supported entry points using generated, non-study data."""
from pathlib import Path
import os
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from clinical.phenotype_models import group_test, covariates, bh

def main():
    rng = np.random.default_rng(214)
    group = np.repeat(["A", "B"], 20)
    frame = pd.DataFrame({"group": group, "Age": rng.uniform(32, 68, 40),
                          "Sex": rng.choice(["F", "M"], 40), "BMI": rng.uniform(20, 32, 40),
                          "outcome": rng.normal(size=40) + (group == "B")})
    fit = group_test(frame, "outcome", "group", rank_transform=False)
    assert fit.n == 40 and fit.status == "ok" and np.isfinite(fit.pvalue)
    assert covariates("BMI") == ["Age", "Sex"]
    assert np.isfinite(bh([.01, .2])[0])
    ids = [f"SYNTHETIC_{i:02d}" for i in range(1, 9)]
    labels = pd.DataFrame({"original_id": ids, "Remission_FBS_OGTT_calc": [1]*4 + [0]*4,
                           "Remission_HbA1c_calc": [0, 1, 1, 1, 0, 1, 0, 0]})
    visits = pd.DataFrame([
        {"original_id": k, "visit_serial": f"V{j+1}",
         "mapped_Pseudotime": 2 + i/10 + (j/2)*d}
        for i, (k, d) in enumerate(zip(ids, [-.6,-.5,-.4,-.3,-.2,.2,-.1,.1]))
        for j in range(3) if (i,j) != (0,1)
    ])
    with TemporaryDirectory(prefix="cgm_synthetic_") as w:
        p = Path(w)
        labels.to_csv(p/"labels.csv", index=False)
        visits.to_csv(p/"visits.csv", index=False)
        os.environ.setdefault("MPLCONFIGDIR", str(p/"mpl"))
        results = []
        for definition in ("primary", "hba1c"):
            out = p/definition
            subprocess.run([sys.executable, str(ROOT/"longitudinal/run.py"),
                            str(p/"visits.csv"), str(p/"labels.csv"), str(out),
                            "--definition", definition], check=True)
            stats = pd.read_csv(out/"Fig7D_statistics.csv")
            assert stats.n_pairs.tolist() == [4,4]
            assert stats.holm_family_size.tolist() == [2,2]
            assert (stats.p_holm >= stats.p_raw).all()
            assert any(out.glob("*.pdf"))
            assert not list(out.glob("*PRIVATE*"))
            results.append(stats)
        assert not results[0].p_raw.equals(results[1].p_raw)
    print("PASS: HC3 clinical model, separate remission definitions, no V2 pairing requirement, Holm correction and no participant CSV export.")

if __name__ == "__main__":
    main()
