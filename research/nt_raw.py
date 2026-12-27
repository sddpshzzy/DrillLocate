import csv
import io
import zipfile
from collections import Counter

import pandas as pd
from nt_download import P


def convert(z, files, fn="raw"):
    counts = Counter()
    types = Counter()
    qual = Counter()
    raw = 0
    cross = 0
    out = open(P / (fn + ".csv"), "w", newline="")
    w = csv.writer(out)
    w.writerow(
        "ar,sid,sref,typ,meth,h,hname,a,b,title,disp,job,lab,method,generic,el,x,unit,txt".split(
            ","
        )
    )
    for no, v in enumerate(files):
        ar = v.filename.split("/")[-2]
        text = z.read(v).decode("utf-8-sig", errors="replace")
        r = csv.reader(io.StringIO(text))
        hdr = next(r)
        assert hdr[4] == "DrillHoleID" and hdr[16] == "Lab_Units", hdr
        for line in r:
            if not line:
                continue
            assert len(line) == 18, (ar, len(line))
            raw += 1
            el = line[14].strip().upper()
            if el not in ("FE", "AU", "CU", "TFE", "FE_T", "FETOT"):
                continue
            counts[el, line[16]] += 1
            types[line[2]] += 1
            qual[(line[17].strip() or "_")[0]] += 1
            w.writerow([ar] + line)
            cross += 1
    out.close()
    print(
        len(files),
        raw,
        cross,
        counts.most_common(16),
        types.most_common(10),
        qual.most_common(15),
        flush=True,
    )
    pd.DataFrame(
        [dict(reports=len(files), assay_rows=raw, selected_chem=cross)]
    ).to_csv(P / (fn + "meta.csv"), index=False)


if __name__ == "__main__":
    with zipfile.ZipFile(P / "nt-sparse.zip") as z:
        files = [
            v
            for v in z.infolist()
            if "/DrillholesRawGC/" in v.filename
            and v.filename.endswith("DrillSampsRawGC.csv")
        ]
        assert len(files) == 2138
        convert(z, files)
        with z.open("NTGS-DIP001/02_CSV_Files/NT_DrillholeCollars.csv") as f:
            print(f.readline()[:520])
