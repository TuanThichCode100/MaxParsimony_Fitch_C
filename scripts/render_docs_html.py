"""Render deliverables Markdown documents to print-ready A4 HTML files."""

from __future__ import annotations

from pathlib import Path
import markdown

ROOT = Path(__file__).resolve().parents[1]
DELIV = ROOT / "deliverables"

PRINT_CSS = """
@page { size: A4; margin: 18mm 16mm; }
body {
  font-family: "Segoe UI", "Inter", system-ui, -apple-system, sans-serif;
  color: #0f172a;
  line-height: 1.55;
  font-size: 10.5pt;
  max-width: 820px;
  margin: 0 auto;
  padding: 24px 28px;
}
h1 {
  color: #0f766e;
  font-size: 18pt;
  border-bottom: 2px solid #0f766e;
  padding-bottom: 6px;
  margin-top: 0;
}
h2 {
  color: #115e59;
  font-size: 13.5pt;
  margin-top: 20px;
  border-bottom: 1px solid #cbd5e1;
  padding-bottom: 3px;
  page-break-after: avoid;
}
h3 { color: #0f172a; font-size: 11.5pt; margin-top: 14px; page-break-after: avoid; }
table {
  width: 100%;
  border-collapse: collapse;
  margin: 10px 0 14px;
  font-size: 9.5pt;
  font-variant-numeric: tabular-nums;
  page-break-inside: avoid;
}
th, td {
  border: 1px solid #cbd5e1;
  padding: 6px 8px;
  text-align: left;
  vertical-align: top;
}
th { background: #f0fdfa; color: #115e59; font-weight: 600; }
code, pre {
  font-family: "Cascadia Mono", "Consolas", monospace;
  font-size: 9pt;
  background: #f8fafc;
  border-radius: 4px;
}
code { padding: 1px 4px; border: 1px solid #e2e8f0; }
pre { padding: 10px 12px; border: 1px solid #e2e8f0; overflow-x: auto; page-break-inside: avoid; }
pre code { border: none; padding: 0; }
blockquote {
  margin: 10px 0;
  padding: 8px 12px;
  background: #f0fdfa;
  border-left: 3px solid #0f766e;
  color: #134e4a;
}
.print-bar {
  background: #f8fafc;
  border: 1px solid #cbd5e1;
  border-radius: 8px;
  padding: 8px 12px;
  margin-bottom: 18px;
  display: flex;
  justify-content: space-between;
  align-items: center;
  font-size: 9.5pt;
}
.print-btn {
  background: #0f766e;
  color: #fff;
  border: none;
  border-radius: 6px;
  padding: 6px 12px;
  font-weight: 600;
  cursor: pointer;
}
@media print {
  body { padding: 0; max-width: none; }
  .print-bar { display: none; }
}
"""


def convert_file(md_path: Path) -> Path:
    md_text = md_path.read_text(encoding="utf-8")
    body_html = markdown.markdown(md_text, extensions=["tables", "fenced_code"])
    out_path = md_path.with_suffix(".html")
    title = md_path.stem.replace("_", " ")
    html = f"""<!DOCTYPE html>
<html lang="vi">
<head>
  <meta charset="UTF-8" />
  <title>{title}</title>
  <style>{PRINT_CSS}</style>
</head>
<body>
  <div class="print-bar">
    <span>Bản định dạng chuẩn A4 · Nhấn <strong>Ctrl+P → Save as PDF</strong> để xuất file nộp LMS</span>
    <button class="print-btn" onclick="window.print()">In / Xuất PDF</button>
  </div>
  {body_html}
</body>
</html>
"""
    out_path.write_text(html, encoding="utf-8")
    print(f"Rendered {out_path}")
    return out_path


def main() -> None:
    for name in ("Lab11_Gr3_DeBai.md", "Lab11_Gr3_BaoCao.md"):
        p = DELIV / name
        if p.exists():
            convert_file(p)


if __name__ == "__main__":
    main()
