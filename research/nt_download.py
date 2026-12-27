"""Fetch only public ZIP ranges needed for NTGS DIP001 (2026). CRC of every accessed entry checked by zipfile."""

import hashlib
import json
import os
import subprocess
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

D = Path(os.environ.get("DRILL_RESULTS", "results")).resolve()
P = D / "cache"
P.mkdir(parents=True, exist_ok=True)


def store_table(frame, name):
    (P / name).write_text(
        json.dumps(frame.to_dict("records"), allow_nan=True), encoding="utf-8"
    )


def read_table(path):
    import pandas as pd

    return pd.DataFrame(json.loads(path.read_text(encoding="utf-8")))


url = "https://geoscience.nt.gov.au/gemis/server/api/core/bitstreams/b7d91e78-71d8-440d-8c6e-54a66d85d4f2/content"
size = 1069757473


def get(arg):
    a, b = arg
    path = P / f"nt-{a}-{b}.dat"
    if not path.exists() or path.stat().st_size != b - a:
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "3",
                "--connect-timeout",
                "20",
                "--max-time",
                "160",
                "-r",
                f"{a}-{b - 1}",
                url,
                "-o",
                str(path) + ".part",
            ],
            check=True,
        )
        assert Path(str(path) + ".part").stat().st_size == b - a
        Path(str(path) + ".part").replace(path)
    return path


def prep(source=None):
    ends = [(a, min(a + 5000000, 159108962)) for a in range(0, 159108962, 5000000)] + [
        (170943237, 177227598),
        (size - 2300000, size),
    ]
    out = Path(source) if source else P / "nt-sparse.zip"
    if source is None:
        with ThreadPoolExecutor(4) as pool, open(out, "wb") as f:
            for (a, b), p in zip(ends, pool.map(get, ends)):
                f.seek(a)
                f.write(p.read_bytes())
    with zipfile.ZipFile(out) as z:
        h = hashlib.sha256()
        for v in z.infolist():
            if v.filename.endswith(".csv") and (
                "/DrillholesRawGC/" in v.filename
                or v.filename.endswith("DrillholeCollars.csv")
            ):
                h.update(v.filename.encode())
                h.update(z.read(v))
        assert (
            h.hexdigest()
            == "ba5148a43d0ac547aa2b2e8e2033db8c59fb65f66dd443c55baedc8e4c4e2b99"
        )
        print("NTGS raw+collar SHA-256:", h.hexdigest())


if __name__ == "__main__":
    prep()
