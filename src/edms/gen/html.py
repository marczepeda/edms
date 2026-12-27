from __future__ import annotations

from pathlib import Path
from itertools import groupby
from fnmatch import fnmatch
import html
import os
import re
import subprocess
import tempfile
from typing import Iterable, Optional
import shutil
import importlib.resources as pkg_resources
import edms.resources.icon as icon_pkg
from edms.gen.tidy import natural_key
from edms.gen.plot import re_un_cap
from edms.utils import mkdir

_TITLE_RE = re.compile(r"<title[^>]*>(.*?)</title>", re.IGNORECASE | re.DOTALL)

def _extract_html_title(path: Path, max_bytes: int = 200_000) -> Optional[str]:
    """Best-effort: read first max_bytes and extract <title>...</title>."""
    try:
        data = path.read_bytes()[:max_bytes]
        text = data.decode("utf-8", errors="ignore")
        m = _TITLE_RE.search(text)
        if not m:
            return None
        title = re.sub(r"\s+", " ", m.group(1)).strip()
        return title or None
    except Exception:
        return None

def make_html_index(
    dir: str | Path,
    file: str | Path = "index.html",
    recursive: bool = False,
    exclude: Iterable[str] = ("index.html", "index.pdf"),
    sort: str = "title",  # "title" | "name" | "mtime"
    label: str = "title",  # "title" | "stem" | "name"
    preview: bool = True,
    grid_cols: int = 5,
    image_types: list[str] | None = None,
    preview_height_px: int = 900,
    icon: str = "python",
) -> Path:
    """
    make_html_index(): Create an index HTML that links to other HTML files in `dir`.
    - Uses <title> from each HTML file if available; falls back to stem/filename.
    - Makes titles into buttons.
    - Optionally embeds a preview iframe that updates when you click a button.
    - Displays plot links in a responsive grid; `grid_cols` controls the default column count.
    - Grouping: if recursive=True, groups by subdirectory; otherwise all plots are shown in a single grid.

    Parameters:
    dir (str | Path): Directory to scan for .html files.
    file (str | Path, optional): Output HTML file path (absolute or relative to `dir`).
    recursive (bool, optional): Whether to search subdirectories.
    exclude (Iterable[str], optional): Filenames to exclude (case insensitive).
    sort (str): Sort by "title", "name", or "mtime" (modification time).
    label (str): Card label source: "title" (HTML <title>), "stem" (filename without suffix), or "name" (full filename).
    preview (bool, optional): Whether to include an iframe preview panel.
    grid_cols (int, optional): Number of grid columns (default 3).
    image_types (list[str] | None, optional): List of image file extensions to include (e.g. ['.png','.jpg','.gif']). If None, only .html files are included.
    preview_height_px (int, optional): Height of the preview iframe in pixels.
    icon (str, optional): Name of the SVG icon file (without .svg) to use as favicon.
    """
    if file.endswith('.html') is False:
        raise ValueError("Output file must have .html extension")

    dir = Path(dir).expanduser().resolve()
    out_path = (dir / file) if not Path(file).is_absolute() else Path(file)
    sub_dir = '.'.join(str(out_path).split('.')[:-1])
    mkdir(sub_dir)

    with pkg_resources.path(icon_pkg, f"{icon}.svg") as svg_path:
        shutil.copy(svg_path, Path(sub_dir) / f"{icon}.svg")

    exts = {".html"}
    if image_types:
        exts |= {ext.lower() if ext.startswith('.') else f'.{ext.lower()}' for ext in image_types}

    pattern = "**/*" if recursive else "*"
    files = [p for p in dir.glob(pattern) if p.is_file() and p.suffix.lower() in exts]
    
    excl = {e.lower() for e in exclude}
    files = [p for p in files if p.name.lower() not in excl]

    items = []
    for p in files:
        # Base values
        stem = p.stem
        name = p.name
        if p.suffix.lower() == ".html":
            html_title = _extract_html_title(p) or stem
        else:  # image file
            html_title = stem

        if label == "name":
            title = name
        elif label == "stem":
            title = stem
        else:  # "title" (default)
            title = html_title

        # grouping key: subdirectory if recursive; unused otherwise
        if recursive:
            try:
                rel_parent = p.parent.relative_to(dir)
                group = rel_parent.as_posix() if rel_parent.as_posix() != "." else "root"
            except Exception:
                group = "root"
        else:
            group = None

        rel = p.relative_to(out_path.parent).as_posix()
        items.append(
            {
                "path": p,
                "rel": rel,
                "title": title,
                "name": p.name,
                "mtime": p.stat().st_mtime,
                "group": group,
            }
        )

    if sort == "mtime":
        items.sort(key=lambda d: d["mtime"], reverse=True)
    elif sort == "name":
        items.sort(key=lambda d: natural_key(d["name"]))
    else:  # title (default)
        items.sort(key=lambda d: natural_key(d["title"]))

    if not items:
        raise FileNotFoundError(f"No .html files found in: {dir}")

    grid_cols = max(1, int(grid_cols))

    # Build HTML
    def _card_html(it):
        title_esc = html.escape(it["title"])
        rel_esc = html.escape(it["rel"])
        return f"""
        <div class="card">
        <div class="title">{title_esc}</div>
        <div class="actions">
            <button class="btn" data-href="{rel_esc}" onclick="openPlot(this)">Open</button>
            <a class="link" href="{rel_esc}" target="_blank" rel="noopener">New tab</a>
        </div>
        <div class="meta">{html.escape(it["name"])}</div>
        </div>
        """.strip()

    # groups_html entries include their own `.grid` blocks (recursive) or a single `.grid` (non-recursive)
    groups_html = []

    if recursive:
        # group items by subdirectory
        items_by_group = sorted(items, key=lambda d: (natural_key(d["group"]), natural_key(d["title"])))
        for group_name, grp in groupby(items_by_group, key=lambda d: d["group"]):
            cards = "\n".join(_card_html(it) for it in grp)
            groups_html.append(
                f"""
                <div class="group">
                <div class="group-title">{html.escape(group_name)}</div>
                <div class="grid">
                    {cards}
                </div>
                </div>
                """.strip()
            )
    else:
        cards = "\n".join(_card_html(it) for it in items)
        groups_html.append(f'<div class="grid">{cards}</div>')

    first_rel = html.escape(items[0]["rel"])

    preview_html = ""
    js_preview = ""
    if preview:
        preview_html = f"""
        <div class="preview">
          <div class="previewbar">
            <div id="currentTitle" class="current">Showing: {html.escape(items[0]["title"])}</div>
            <div class="spacer"></div>
            <a id="currentLink" class="link" href="{first_rel}" target="_blank" rel="noopener">Open in new tab</a>
          </div>
          <iframe id="viewer" src="{first_rel}" style="height:{preview_height_px}px;"></iframe>
        </div>
        """.strip()

        js_preview = """
        function openPlot(btn) {
          const href = btn.getAttribute('data-href');
          const title = btn.closest('.card').querySelector('.title').textContent;
          const iframe = document.getElementById('viewer');
          const currentTitle = document.getElementById('currentTitle');
          const currentLink = document.getElementById('currentLink');

          iframe.src = href;
          currentTitle.textContent = 'Showing: ' + title;
          currentLink.href = href;

          // highlight selected
          document.querySelectorAll('.card').forEach(c => c.classList.remove('active'));
          btn.closest('.card').classList.add('active');
        }

        // default highlight first card
        window.addEventListener('DOMContentLoaded', () => {
          const first = document.querySelector('.card');
          if (first) first.classList.add('active');
        });
        """.strip()

    page = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width,initial-scale=1" />
  <title>EDMS {re_un_cap(file[:-5])}</title>
  <link rel="icon" type="image/svg+xml" href="{file[:-5]}/{icon}.svg">
  <style>
    :root {{
      --bg: #0b0c10;
      --panel: #111318;
      --card: #151823;
      --text: #e8e8ea;
      --muted: #a8abb5;
      --accent: #6ea8fe;
      --border: #2a2f3a;
    }}
    body {{
      margin: 0; padding: 20px;
      background: var(--bg); color: var(--text);
      font-family: ui-sans-serif, system-ui, -apple-system, Segoe UI, Roboto, Arial, "Helvetica Neue", Helvetica;
    }}
    h1 {{ margin: 0 0 12px; font-size: 20px; }}

    .wrap {{ display: grid; grid-template-columns: 1fr; gap: 16px; }}

    .topbar {{
      background: var(--panel);
      border: 1px solid var(--border);
      border-radius: 12px;
      padding: 12px;
    }}

    .grid {{
      display: grid;
      grid-template-columns: repeat({grid_cols}, minmax(240px, 1fr));
      gap: 10px;
      align-items: start;
    }}

    .card {{
      background: var(--card);
      border: 1px solid var(--border);
      border-radius: 12px;
      padding: 10px;
    }}
    .card.active {{ border-color: var(--accent); box-shadow: 0 0 0 2px rgba(110,168,254,0.15) inset; }}

    .group {{ margin-top: 10px; }}
    .group:first-child {{ margin-top: 0; }}

    .group-title {{
    font-size: 12px;
    color: var(--muted);
    margin: 6px 4px 10px;
    letter-spacing: 0.06em;
    text-transform: uppercase;
    }}

    .title {{ font-size: 13px; font-weight: 650; line-height: 1.2; word-break: break-word; }}
    .meta {{ margin-top: 6px; font-size: 11px; color: var(--muted); word-break: break-word; }}
    .actions {{ margin-top: 8px; display: flex; gap: 10px; align-items: center; }}

    .btn {{
      background: var(--accent);
      color: #07101f;
      border: 0;
      border-radius: 10px;
      padding: 7px 10px;
      font-weight: 650;
      cursor: pointer;
    }}
    .btn:hover {{ filter: brightness(1.05); }}
    .link {{ color: var(--muted); text-decoration: none; font-size: 12px; }}
    .link:hover {{ color: var(--text); text-decoration: underline; }}

    .preview {{
      background: var(--panel);
      border: 1px solid var(--border);
      border-radius: 12px;
      overflow: hidden;
    }}
    .previewbar {{
      display: flex; gap: 10px; align-items: center;
      padding: 10px 12px;
      border-bottom: 1px solid var(--border);
    }}
    .current {{ font-size: 13px; color: var(--text); }}
    .spacer {{ flex: 1; }}
    iframe {{
      width: 100%;
      border: 0;
      background: #fff;
    }}

    @media (max-width: 1100px) {{
      .grid {{ grid-template-columns: 1fr; }}
    }}
  </style>
</head>
<body>
  <h1>EDMS {re_un_cap('.'.join(file.split('.')[:-1]))}</h1>
  <div class="wrap">
    <div class="topbar">
      {"".join(groups_html)}
    </div>
    {preview_html}
  </div>

  <script>
    {js_preview}
  </script>
</body>
</html>
"""

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(page, encoding="utf-8")
    return out_path

# ============================== Markdown -> PDF ==============================
# Renders markdown write-ups to PDF without any third-party package, by going
# markdown -> HTML -> headless browser. The browser route is used because the
# usual converters (pandoc, wkhtmltopdf, weasyprint, typst, ghostscript) are
# frequently absent on lab machines and clusters, whereas Chrome or Chromium
# almost always is, and it already renders the tables and print CSS correctly.

MD_CSS = """
@page { size: Letter; margin: 15mm 14mm 15mm 14mm; }
* { box-sizing: border-box; }
body {
  font: 10.5pt/1.5 -apple-system, "Helvetica Neue", Arial, sans-serif;
  color: #16191d; margin: 0; -webkit-print-color-adjust: exact;
}
h1 { font-size: 19pt; margin: 0 0 2pt; letter-spacing: -0.2pt; }
h2 { font-size: 13.5pt; margin: 20pt 0 6pt; padding-bottom: 3pt;
     border-bottom: 1px solid #d7dbe0; }
h3 { font-size: 11.5pt; margin: 14pt 0 4pt; }
h4 { font-size: 10.5pt; margin: 12pt 0 3pt; color: #44505f; }
h1, h2, h3, h4 { break-after: avoid; }
p { margin: 0 0 7pt; }
ul, ol { margin: 0 0 8pt; padding-left: 17pt; }
li { margin: 0 0 3pt; }
hr { border: 0; border-top: 1px solid #d7dbe0; margin: 16pt 0; }
a { color: #1a4f8a; text-decoration: none; }
code { font: 9.2pt/1.4 "SF Mono", Menlo, Consolas, monospace;
       background: #f1f3f5; padding: 1px 4px; border-radius: 3px; }
pre { background: #f6f8fa; border: 1px solid #e2e6ea; border-radius: 4px;
      padding: 8pt 10pt; overflow-x: auto; break-inside: avoid; margin: 0 0 9pt; }
pre code { background: none; padding: 0; font-size: 8.8pt; }
blockquote { margin: 0 0 8pt; padding: 2pt 0 2pt 11pt;
             border-left: 3px solid #c9d1d9; color: #44505f; }
table { border-collapse: collapse; width: 100%; margin: 0 0 11pt;
        font-size: 9.3pt; break-inside: avoid; }
th, td { border: 1px solid #dde1e6; padding: 4pt 7pt; vertical-align: top; }
th { background: #f2f4f7; font-weight: 600; text-align: left; }
tbody tr:nth-child(even) { background: #fafbfc; }
.r { text-align: right; } .c { text-align: center; }
"""

_MD_CODE_SPAN = re.compile(r"`([^`]+)`")
_MD_INLINE = [
    (re.compile(r"\*\*([^*]+)\*\*"), r"<strong>\1</strong>"),
    (re.compile(r"(?<![\w*])\*([^*\n]+)\*(?!\w)"), r"<em>\1</em>"),
    (re.compile(r"\[([^\]]+)\]\(([^)]+)\)"), r'<a href="\2">\1</a>'),
]

_CHROME_PATHS = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
    "/Applications/Brave Browser.app/Contents/MacOS/Brave Browser",
    "/usr/bin/google-chrome",
    "/usr/bin/google-chrome-stable",
    "/usr/bin/chromium",
    "/usr/bin/chromium-browser",
    "/snap/bin/chromium",
]


def _find_chrome(chrome: str | None = None) -> str:
    """Locate a Chrome/Chromium binary, or say precisely where we looked."""
    if chrome:
        if not os.path.exists(chrome):
            raise FileNotFoundError(f"chrome not found at {chrome}")
        return chrome
    env = os.environ.get("EDMS_CHROME")
    if env and os.path.exists(env):
        return env
    for p in _CHROME_PATHS:
        if os.path.exists(p):
            return p
    for name in ("google-chrome", "chromium", "chromium-browser", "chrome"):
        found = shutil.which(name)
        if found:
            return found
    raise FileNotFoundError(
        "No Chrome/Chromium found. md_to_pdf() renders through a headless "
        "browser because pandoc/wkhtmltopdf/weasyprint are usually absent.\n"
        "Looked at:\n  " + "\n  ".join(_CHROME_PATHS) +
        "\nand on PATH for google-chrome, chromium, chromium-browser, chrome."
        "\nSet the EDMS_CHROME environment variable or pass chrome=... to "
        "point at one."
    )


def _md_inline(text: str) -> str:
    """
    Escape once, then re-introduce only the inline markup we support.

    Code spans are lifted out to placeholders before the other passes run and
    restored afterwards. Two reasons: escaping them a second time would print a
    literal '&lt;' for a '<' inside backticks, and lifting them out also stops
    '**' inside a code span being read as emphasis.
    """
    out = html.escape(text)
    spans: list[str] = []

    def stash(m):
        spans.append(m.group(1))
        return f"\x00{len(spans) - 1}\x00"

    out = _MD_CODE_SPAN.sub(stash, out)
    for pat, rep in _MD_INLINE:
        out = pat.sub(rep, out)
    for k, s in enumerate(spans):
        out = out.replace(f"\x00{k}\x00", f"<code>{s}</code>")
    return out


def _md_align(spec: str) -> str:
    s = spec.strip()
    if s.startswith(":") and s.endswith(":"):
        return ' class="c"'
    if s.endswith(":"):
        return ' class="r"'
    return ""


def _md_row(line: str) -> list[str]:
    """Split a table row on unescaped pipes; '\\|' is a literal pipe in a cell."""
    line = line.strip().replace("\\|", "\x01")
    if line.startswith("|"):
        line = line[1:]
    if line.endswith("|"):
        line = line[:-1]
    return [c.strip().replace("\x01", "|") for c in line.split("|")]


def md_to_html(md: str, title: str = "", css: str = "") -> str:
    """
    md_to_html(): Convert markdown text to a standalone, print-styled HTML document.

    Covers ATX headings, pipe tables with per-column alignment, fenced and inline
    code, bullet and numbered lists, blockquotes, horizontal rules, links, bold
    and italic. Anything it does not recognise falls through as a paragraph, so
    an unsupported construct degrades to plain text rather than disappearing.
    This is deliberately a small subset, not a CommonMark implementation.

    Parameters:
    md (str): Markdown source text.
    title (str, optional): <title> for the document.
    css (str, optional): CSS to embed; defaults to MD_CSS.

    Dependencies: html, re
    """
    lines = md.split("\n")
    out: list[str] = []
    stack: list[str] = []
    i = 0

    def close_lists():
        while stack:
            out.append(f"</{stack.pop()}>")

    while i < len(lines):
        ln = lines[i]

        if ln.lstrip().startswith("```"):                       # fenced code
            close_lists()
            i += 1
            buf = []
            while i < len(lines) and not lines[i].lstrip().startswith("```"):
                buf.append(lines[i]); i += 1
            i += 1
            out.append("<pre><code>%s</code></pre>"
                       % html.escape("\n".join(buf)))
            continue

        if (ln.strip().startswith("|") and i + 1 < len(lines)                # table
                and re.match(r"^\s*\|?[\s:\-|]+\|[\s:\-|]*$", lines[i + 1])
                and "-" in lines[i + 1]):
            close_lists()
            head = _md_row(ln)
            aligns = [_md_align(c) for c in _md_row(lines[i + 1])]
            aligns += [""] * (len(head) - len(aligns))
            i += 2
            body = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                body.append(_md_row(lines[i])); i += 1
            out.append("<table><thead><tr>" + "".join(
                f"<th{aligns[k]}>{_md_inline(c)}</th>"
                for k, c in enumerate(head)) + "</tr></thead><tbody>")
            for r in body:
                r = r + [""] * (len(head) - len(r))
                out.append("<tr>" + "".join(
                    f"<td{aligns[k]}>{_md_inline(c)}</td>"
                    for k, c in enumerate(r[:len(head)])) + "</tr>")
            out.append("</tbody></table>")
            continue

        # rule, checked before headings so '---' is never read as setext
        if re.match(r"^\s*([-*_])\s*(\1\s*){2,}$", ln):
            close_lists(); out.append("<hr>"); i += 1; continue

        m = re.match(r"^(#{1,6})\s+(.*)$", ln)                  # heading
        if m:
            close_lists()
            lvl = min(len(m.group(1)), 4)
            txt = _md_inline(m.group(2).rstrip("#").strip())
            out.append(f"<h{lvl}>{txt}</h{lvl}>")
            i += 1
            continue

        if ln.lstrip().startswith(">"):                         # blockquote
            close_lists()
            buf = []
            while i < len(lines) and lines[i].lstrip().startswith(">"):
                buf.append(re.sub(r"^\s*>\s?", "", lines[i])); i += 1
            out.append("<blockquote>%s</blockquote>"
                       % _md_inline(" ".join(b for b in buf if b.strip())))
            continue

        m = re.match(r"^(\s*)([-*+]|\d+[.)])\s+(.*)$", ln)      # list item
        if m:
            depth = len(m.group(1)) // 2
            kind = "ul" if m.group(2) in "-*+" else "ol"
            while len(stack) > depth + 1:
                out.append(f"</{stack.pop()}>")
            if len(stack) == depth + 1 and stack[-1] != kind:
                out.append(f"</{stack.pop()}>")
            while len(stack) < depth + 1:
                out.append(f"<{kind}>"); stack.append(kind)
            out.append(f"<li>{_md_inline(m.group(3))}</li>")
            i += 1
            continue

        if not ln.strip():                                      # blank
            close_lists(); i += 1; continue

        close_lists()                                           # paragraph
        buf = []
        while i < len(lines) and lines[i].strip() and not re.match(
                r"^(\s*)([-*+]|\d+[.)])\s+|^#{1,6}\s|^\s*>|^\s*```|^\s*\|",
                lines[i]):
            buf.append(lines[i].strip()); i += 1
        if buf:
            out.append("<p>%s</p>" % _md_inline(" ".join(buf)))

    close_lists()
    return ('<!DOCTYPE html><html><head><meta charset="utf-8">'
            f'<title>{html.escape(title)}</title>'
            f'<style>{css or MD_CSS}</style></head><body>'
            + "\n".join(out) + "</body></html>")


def md_to_pdf(pt: str | Path, file: str | Path = "", recursive: bool = False,
              match: str = ".md", css: str = "", chrome: str = "",
              verbose: bool = True) -> list[Path]:
    """
    md_to_pdf(): Render markdown file(s) to PDF through a headless browser.

    Takes a single markdown file or a directory of them. Each PDF is written
    beside its source with the same stem, unless `file` names an output for a
    single input.

    Parameters:
    pt (str | Path): Markdown file, or a directory containing markdown files.
    file (str | Path, optional): Output PDF path; only valid when `pt` is a file.
    recursive (bool, optional): Search subdirectories when `pt` is a directory.
    match (str, optional): Which files to pick up from a directory. An
        extension (".md") matches by suffix; anything else is matched against
        the filename as a glob, so "README.md" and "*_report.md" both work.
    css (str, optional): CSS to embed; defaults to MD_CSS.
    chrome (str, optional): Path to a Chrome/Chromium binary. Falls back to
        $EDMS_CHROME, then to the usual install locations, then to PATH.
    verbose (bool, optional): Print each file as it is written.

    Dependencies: md_to_html(), fnmatch, os, re, shutil, subprocess, tempfile, pathlib

    Note: Chrome is launched with a throwaway --user-data-dir. Without that it
    would attach to the user's real profile, which fails outright if their
    browser is already open and writes into their actual browser state.
    """
    pt = Path(pt).expanduser().resolve()
    if pt.is_dir():
        if file:
            raise ValueError("`file` only applies when `pt` is a single file")
        m = match.lower()
        targets = sorted(
            p for p in pt.glob("**/*" if recursive else "*")
            if p.is_file() and (p.suffix.lower() == m if m.startswith(".")
                                else fnmatch(p.name.lower(), m)))
    elif pt.is_file():
        targets = [pt]
    else:
        raise FileNotFoundError(f"no such file or directory: {pt}")
    if not targets:
        raise FileNotFoundError(f"no files matching {match!r} in {pt}")

    exe = _find_chrome(chrome or None)
    written: list[Path] = []
    for src in targets:
        out_pdf = Path(file) if (file and len(targets) == 1) \
            else src.with_suffix(".pdf")
        mkdir(str(out_pdf.parent))
        doc = md_to_html(src.read_text(encoding="utf-8"),
                         title=src.parent.name or src.stem, css=css)
        tmp = tempfile.mkdtemp(prefix="edms_md2pdf_")
        try:
            htm = Path(tmp) / "doc.html"
            htm.write_text(doc, encoding="utf-8")
            r = subprocess.run(
                [exe, "--headless", "--disable-gpu", "--no-sandbox",
                 "--no-first-run", "--no-pdf-header-footer",
                 f"--user-data-dir={Path(tmp) / 'profile'}",
                 "--virtual-time-budget=4000",
                 f"--print-to-pdf={out_pdf}", f"file://{htm}"],
                capture_output=True, text=True, timeout=180)
            if not out_pdf.exists() or out_pdf.stat().st_size < 1000:
                raise RuntimeError(
                    f"{src.name}: browser produced no usable PDF\n"
                    + (r.stderr or "")[-1500:])
            written.append(out_pdf)
            if verbose:
                print(f"{out_pdf}  ({out_pdf.stat().st_size / 1024:.1f} KB)")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    return written
