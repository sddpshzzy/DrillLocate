"""Regenerate the selected historical NTGS tables from raw public files."""

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path
from zipfile import ZipFile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--zip", type=Path, help="existing NTGS DIP001 release ZIP")
    source.add_argument(
        "--download",
        action="store_true",
        help="fetch public NTGS byte ranges with curl",
    )
    parser.add_argument(
        "--attachments",
        type=Path,
        help="directory of the three pinned *-append.bin files",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("do not use python -O, hash and consistency checks must run")
    os.environ["DRILL_RESULTS"] = str(args.output.resolve())
    for key in ("DRILL_SOURCE", "DRILL_ATTACHMENTS"):
        os.environ.pop(key, None)
    if args.zip:
        os.environ["DRILL_SOURCE"] = str(args.zip.resolve())
    if args.attachments:
        os.environ["DRILL_ATTACHMENTS"] = str(args.attachments.resolve())
    sys.path.insert(0, str(Path(__file__).resolve().parent / "research"))
    import chains
    import confirm
    import field
    import match
    import nt_download as source_data
    import nt_raw
    import offsets
    import stability

    source_data.prep(args.zip)
    with ZipFile(args.zip or source_data.P / "nt-sparse.zip") as archive:
        tables = [
            v
            for v in archive.infolist()
            if "/DrillholesRawGC/" in v.filename
            and v.filename.endswith("DrillSampsRawGC.csv")
        ]
        assert len(tables) == 2138
        nt_raw.convert(archive, tables)
    pairs = match.lookup()
    assert len(pairs) == 3911
    for module in (field, chains, offsets, confirm, stability):
        module.main()
    expected = json.loads(
        (Path(__file__).parent / "research" / "expected_hashes.json").read_text()
    )
    changed = []
    for filename, digest in expected.items():
        content = (args.output / filename).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(content).hexdigest() != digest:
            changed.append(filename)
    if changed:
        print(
            "CSV differences from reference run. Check dependency versions and raw input:",
            changed,
        )
    else:
        print("All reference CSV checksums agree.")
    print("Historical checks complete. See", args.output)


if __name__ == "__main__":
    main()
