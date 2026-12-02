"""Check public source files used by the original GEO GSE103967 notebook.

Downloads one GEO count table and the original shared cell-annotation table.
Shows only source availability and column names, not identifying cell records.
"""
from __future__ import annotations

import gzip
import io
from urllib.request import Request, urlopen

SAMPLE_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2787nnn/"
    "GSM2787017/suppl/GSM2787017_AB1395.txt.gz"
)
ANNOTATION_URL = (
    "https://drive.google.com/uc?export=download"
    "&id=1OaqaGULwMUlQ7SkdADOFMW5NrQbGtA3G"
)


def fetch(url: str) -> tuple[bytes, str]:
    request = Request(url, headers={"User-Agent": "Mozilla/5.0 (scientific reproducibility check)"})
    with urlopen(request, timeout=60) as response:
        return response.read(), response.headers.get("Content-Type", "")


def main() -> None:
    sample, ctype = fetch(SAMPLE_URL)
    sample_text = gzip.decompress(sample).decode("utf-8-sig")
    rows = sample_text.splitlines()
    print(f"GEO sample: OK, compressed_bytes={len(sample)}, rows={len(rows)}, columns={len(rows[0].split(chr(9)))}, type={ctype}")
    print("GEO header:", repr(rows[0][:350]))
    print("GEO first data row prefix:", repr(rows[1][:200]))

    annotation, annotation_type = fetch(ANNOTATION_URL)
    text = annotation.decode("utf-8-sig", errors="replace")
    if "<html" in text[:500].lower() or "<!doctype" in text[:500].lower():
        raise RuntimeError("Annotation URL returned an HTML page rather than a tabular file.")
    lines = text.splitlines()
    print(f"Annotation: OK, bytes={len(annotation)}, rows={len(lines)}, columns={len(lines[0].split(chr(9)))}, type={annotation_type}")
    print("Annotation header:", repr(lines[0][:300]))
    print("Annotation first data row prefix:", repr(lines[1][:180]))


if __name__ == "__main__":
    main()
