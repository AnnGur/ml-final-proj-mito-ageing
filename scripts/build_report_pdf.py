"""Build PDFs of the report: report/report.pdf (main) and report/appendix.pdf.

Markdown -> HTML with mistune (installed with Jupyter) -> PDF with headless Google Chrome (no LaTeX needed).

    uv run python scripts/build_report_pdf.py
"""
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import mistune

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "report"
CHROME_CANDIDATES = ["/Applications/Google Chrome.app/Contents/MacOS/Google Chrome", "google-chrome", "chromium",
                     "chromium-browser"]

CSS = """
@page { size: A4; margin: 18mm 16mm; }
body { font-family: Georgia, 'Times New Roman', serif; font-size: 10.5pt; line-height: 1.45; color: #1c2430; }
h1 { font-size: 19pt; line-height: 1.2; margin: 0 0 6pt; }
h2 { font-size: 14pt; margin: 18pt 0 6pt; border-bottom: 1px solid #cfc8ba; padding-bottom: 3pt; }
h3 { font-size: 11.5pt; margin: 14pt 0 4pt; }
h2, h3 { break-after: avoid; page-break-after: avoid; }
p, li { margin: 4pt 0; }
table { border-collapse: collapse; width: 100%; margin: 8pt 0; font-size: 9pt; page-break-inside: avoid; }
th, td { border: 1px solid #cfc8ba; padding: 3pt 5pt; text-align: left; vertical-align: top; }
th { background: #ece8df; }
img { max-width: 100%; display: block; margin: 8pt auto; page-break-inside: avoid; }
code { font-family: Menlo, Consolas, monospace; font-size: 8.5pt; }
em { color: #3e4a5c; }
"""


def chrome() -> str:
    for c in CHROME_CANDIDATES:
        if Path(c).exists() or shutil.which(c):
            return c
    sys.exit("Google Chrome or Chromium is needed to print the PDF")


def build(md_name: str) -> Path:
    src = REPORT / md_name
    body = mistune.html(src.read_text())
    html = f'<!doctype html><html><head><meta charset="utf-8"><title>{src.stem}</title><style>{CSS}</style></head><body>{body}</body></html>'
    page = REPORT / f".{src.stem}_print.html"            # next to the .md, so ../results/figures/... paths resolve
    page.write_text(html)
    out = REPORT / f"{src.stem}.pdf"
    with tempfile.TemporaryDirectory() as profile:
        subprocess.run([chrome(), "--headless=new", "--disable-gpu", f"--user-data-dir={profile}", "--no-pdf-header-footer",
                        f"--print-to-pdf={out}", page.as_uri()], check=True, capture_output=True)
    page.unlink()
    return out


if __name__ == "__main__":
    for name in ["report.md", "appendix.md"]:
        p = build(name)
        print(f"wrote {p.relative_to(ROOT)} ({p.stat().st_size / 1e6:.1f} MB)")
