"""Create identical, reproducible example archives for installation and documentation.

Run from the repository before publishing a release. The source of truth
is the examples/ tree; only finished example files are included.
"""

from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "isocor/data/IsoCor_examples.zip"


def example_files(root=ROOT):
    """Stable ordering and an explicit set of deliverable file formats."""
    root = Path(root)
    return sorted(
        p for p in (root / "examples").rglob("*")
        if p.is_file() and p.suffix.lower() in {".tsv", ".dat", ".json", ".md", ".html"}
        and not any(part.startswith(".") or part == "__pycache__"
                    for part in p.relative_to(root).parts)
    )


def package():
    """Generate an identical byte-for-byte archive for the two destinations."""
    with ZipFile(ARCHIVE, "w", compression=ZIP_DEFLATED, compresslevel=9) as output:
        for path in example_files():
            info = ZipInfo(path.relative_to(ROOT).as_posix(), date_time=(2020, 1, 1, 0, 0, 0))
            info.compress_type = ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            output.writestr(info, path.read_bytes(), compress_type=ZIP_DEFLATED, compresslevel=9)
    (ROOT / "doc/_static/IsoCor_examples.zip").write_bytes(ARCHIVE.read_bytes())
    print(ARCHIVE)


if __name__ == "__main__":
    package()
