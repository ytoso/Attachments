#!/usr/bin/env python3
"""Build a static HTML site from this repository's Markdown files.

GitHub Pages does not resolve Git LFS pointer files, so this script runs in a
GitHub Actions job *after* LFS has been pulled. Images are copied into the
artifact as normal files and Markdown is rendered to HTML, which means the
deployed site never needs to talk to the LFS server.

Usage:
    python .github/scripts/build_pages.py

Output:
    _site/
"""

from __future__ import annotations

import html
import os
import re
import shutil
import sys
from pathlib import Path
from urllib.parse import quote

import markdown

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "_site"

# Directories that should never be copied to the published site.
SKIP_DIRS = {".git", ".github", "_site", "node_modules", "__pycache__"}

# Files that are repository plumbing rather than content.
SKIP_NAMES = {".gitattributes", ".gitignore", ".gitmodules"}

MARKDOWN_SUFFIXES = {".md", ".markdown"}

LFS_POINTER_PREFIX = b"version https://git-lfs.github.com/spec/v1"

STYLE = """
:root {
  color-scheme: light dark;
  --bg: #ffffff;
  --fg: #1f2328;
  --muted: #656d76;
  --border: #d0d7de;
  --code-bg: #f6f8fa;
  --link: #0969da;
}

@media (prefers-color-scheme: dark) {
  :root {
    --bg: #0d1117;
    --fg: #e6edf3;
    --muted: #8d96a0;
    --border: #30363d;
    --code-bg: #161b22;
    --link: #4493f8;
  }
}

html {
  box-sizing: border-box;
}

*, *::before, *::after {
  box-sizing: inherit;
}

body {
  margin: 0;
  background: var(--bg);
  color: var(--fg);
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", "Noto Sans",
    Helvetica, Arial, sans-serif;
  font-size: 16px;
  line-height: 1.6;
}

.page {
  max-width: 980px;
  margin: 0 auto;
  padding: 2rem 1.25rem 5rem;
}

.page.has-toc {
  max-width: 1320px;
  display: grid;
  grid-template-columns: minmax(0, 980px) 260px;
  gap: 2.5rem;
  align-items: start;
}

.content {
  min-width: 0;
}

.sidebar {
  position: sticky;
  top: 1.5rem;
  max-height: calc(100vh - 3rem);
  overflow-y: auto;
  padding: 0.25rem 0 1rem 1.25rem;
  border-left: 1px solid var(--border);
}

.toc h2 {
  margin: 0 0 0.75rem;
  padding: 0;
  border: 0;
  color: var(--muted);
  font-size: 0.75rem;
  font-weight: 600;
  letter-spacing: 0.08em;
  text-transform: uppercase;
}

.toc ul {
  list-style: none;
  margin: 0;
  padding: 0;
}

.toc ul ul {
  padding-left: 0.9rem;
}

.toc li {
  margin: 0.2rem 0;
}

.toc a {
  display: block;
  margin-left: -1.25rem;
  padding: 0.18rem 0 0.18rem 1.2rem;
  border-left: 2px solid transparent;
  color: var(--muted);
  font-size: 0.875rem;
  line-height: 1.35;
}

.toc a:hover {
  color: var(--fg);
  text-decoration: none;
}

.toc a.active {
  border-left-color: var(--link);
  color: var(--fg);
  font-weight: 600;
}

:where(h1, h2, h3, h4, h5, h6) {
  scroll-margin-top: 1rem;
}

@media (max-width: 1100px) {
  .page.has-toc {
    display: flex;
    flex-direction: column;
    max-width: 980px;
  }

  .sidebar {
    position: static;
    order: -1;
    width: 100%;
    max-height: 18rem;
    padding: 1rem;
    border: 1px solid var(--border);
    border-radius: 8px;
  }

  .toc a {
    margin-left: 0;
    padding-left: 0.6rem;
  }
}

nav.back {
  margin-bottom: 2rem;
  font-size: 0.95rem;
}

a {
  color: var(--link);
  text-decoration: none;
}

a:hover {
  text-decoration: underline;
}

h1, h2, h3, h4, h5, h6 {
  line-height: 1.25;
  margin-top: 1.75em;
  margin-bottom: 0.6em;
}

h1 { font-size: 2rem; }
h2 { font-size: 1.5rem; border-bottom: 1px solid var(--border); padding-bottom: .3rem; }
h3 { font-size: 1.25rem; }

img {
  max-width: 100%;
  height: auto;
  display: block;
  margin: 1rem auto;
}

p > img:only-child {
  margin-left: auto;
  margin-right: auto;
}

pre {
  background: var(--code-bg);
  border: 1px solid var(--border);
  border-radius: 6px;
  padding: 1rem;
  overflow-x: auto;
}

code {
  background: var(--code-bg);
  border-radius: 4px;
  padding: 0.15em 0.35em;
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, "Liberation Mono",
    monospace;
  font-size: 0.9em;
}

pre code {
  padding: 0;
  background: transparent;
}

blockquote {
  margin: 1rem 0;
  padding: 0 1rem;
  color: var(--muted);
  border-left: 0.25em solid var(--border);
}

table {
  border-collapse: collapse;
  display: block;
  max-width: 100%;
  overflow-x: auto;
  margin: 1rem 0;
}

th, td {
  border: 1px solid var(--border);
  padding: 0.45rem 0.75rem;
}

th {
  background: var(--code-bg);
}

hr {
  border: 0;
  border-top: 1px solid var(--border);
  margin: 2rem 0;
}

ul, ol {
  padding-left: 1.5rem;
}

.doc-list {
  list-style: none;
  padding: 0;
}

.doc-list li {
  margin: 0.65rem 0;
  padding-bottom: 0.65rem;
  border-bottom: 1px solid var(--border);
}

.doc-list .path {
  display: block;
  color: var(--muted);
  font-size: 0.85rem;
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  overflow-wrap: anywhere;
}
""".strip()

PAGE_TEMPLATE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<link rel="stylesheet" href="{root}assets/style.css">
<script>
  window.MathJax = {{
    tex: {{
      inlineMath: [['$', '$'], ['\\\\(', '\\\\)']],
      displayMath: [['$$', '$$'], ['\\\\[', '\\\\]']]
    }}
  }};
</script>
<script async src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"></script>
<script defer src="{root}assets/toc.js"></script>
</head>
<body>
<div class="page{page_class}">
<main class="content">
{nav}
{content}
</main>
{sidebar}
</div>
</body>
</html>
"""

INDEX_TEMPLATE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<link rel="stylesheet" href="assets/style.css">
<script>
  window.MathJax = {{
    tex: {{
      inlineMath: [['$', '$'], ['\\\\(', '\\\\)']],
      displayMath: [['$$', '$$'], ['\\\\[', '\\\\]']]
    }}
  }};
</script>
<script async src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"></script>
</head>
<body>
<div class="page">
<main class="content">
{content}
</main>
</div>
</body>
</html>
"""

TOC_SCRIPT = """
(() => {
  const links = Array.from(document.querySelectorAll('.toc a[href^="#"]'));
  if (!links.length) return;

  const items = links
    .map((link) => ({
      link,
      heading: document.getElementById(decodeURIComponent(link.hash.slice(1))),
    }))
    .filter((item) => item.heading);

  if (!items.length) return;

  const setActive = (activeLink) => {
    for (const item of items) {
      item.link.classList.toggle('active', item.link === activeLink);
    }
  };

  const update = () => {
    let current = items[0];
    for (const item of items) {
      if (item.heading.getBoundingClientRect().top <= 120) {
        current = item;
      } else {
        break;
      }
    }
    setActive(current.link);
  };

  update();
  document.addEventListener('scroll', update, { passive: true });
  window.addEventListener('resize', update);
})();
""".strip()


def rel_url(path: Path) -> str:
    """Return a URL-safe relative path, preserving directory separators."""
    return quote(path.as_posix())


def title_for(markdown_text: str, fallback: str) -> str:
    """Use the first level-1 Markdown heading as the page title if present."""
    match = re.search(r"^#\s+(.+?)\s*$", markdown_text, flags=re.MULTILINE)
    if match:
        return re.sub(r"[#*_`\[\]]", "", match.group(1)).strip()
    return fallback


def render_toc(tokens: list[dict]) -> str:
    """Render Markdown's TOC tokens as a nested list of anchor links."""
    items = []
    for token in tokens:
        children = render_toc(token.get("children", []))
        href = quote(str(token["id"]), safe="")
        items.append(
            f'<li><a href="#{href}">{token["name"]}</a>{children}</li>'
        )
    if not items:
        return ""
    return "<ul>" + "".join(items) + "</ul>"


def render(markdown_text: str) -> tuple[str, str]:
    md = markdown.Markdown(
        extensions=["extra", "sane_lists", "toc"],
        extension_configs={
            "toc": {"permalink": True, "toc_depth": "2-3"}
        },
    )
    content = md.convert(markdown_text)
    toc = render_toc(md.toc_tokens)
    return content, toc


def is_lfs_pointer(path: Path) -> bool:
    """Detect an unresolved Git LFS pointer (the actual file would be larger)."""
    try:
        if path.stat().st_size > 4096:
            return False
        with path.open("rb") as fh:
            return fh.read(len(LFS_POINTER_PREFIX)) == LFS_POINTER_PREFIX
    except OSError:
        return False


def iter_content_files() -> list[Path]:
    """All files under ROOT that are not VCS/build metadata."""
    files: list[Path] = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS]
        for name in filenames:
            if name in SKIP_NAMES:
                continue
            files.append(Path(dirpath) / name)
    return files


def build() -> int:
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)

    # GitHub Pages treats directories starting with "_" as Jekyll internals
    # unless this file is present. The artifact deployment doesn't run Jekyll,
    # but the marker is harmless and makes local/alternative serving safer.
    (OUT / ".nojekyll").write_text("", encoding="utf-8")

    source_files = iter_content_files()
    markdown_files = [
        p for p in source_files if p.suffix.lower() in MARKDOWN_SUFFIXES
    ]

    pointer_files: list[Path] = []

    # 1. Copy all non-Markdown assets (images, HTML exports, metadata, ...).
    for source in source_files:
        rel = source.relative_to(ROOT)
        if rel.as_posix().startswith("_site/"):
            continue
        if source.suffix.lower() in MARKDOWN_SUFFIXES:
            continue
        if is_lfs_pointer(source):
            pointer_files.append(source)
        destination = OUT / rel
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)

    # 2. Render every Markdown file next to its original location, so relative
    #    image links such as `images/foo.jpg` keep working unchanged.
    generated: list[tuple[Path, str]] = []
    root_readme_text = ""
    for source in markdown_files:
        rel = source.relative_to(ROOT)
        text = source.read_text(encoding="utf-8")
        if rel == Path("README.md"):
            root_readme_text = text
            # The root README becomes the index page below.
            continue

        title = title_for(text, source.stem)
        out_rel = rel.with_suffix(".html")
        depth = 0 if out_rel.parent == Path(".") else len(out_rel.parent.parts)
        root_prefix = "../" * depth
        content, toc = render(text)
        sidebar = ""
        if toc:
            sidebar = (
                '<aside class="sidebar">'
                '<nav class="toc" aria-label="On this page">'
                "<h2>On this page</h2>"
                f"{toc}"
                "</nav>"
                "</aside>"
            )
        page = PAGE_TEMPLATE.format(
            title=html.escape(title),
            root=root_prefix,
            page_class=" has-toc" if toc else "",
            nav=f'<nav class="back"><a href="{root_prefix}index.html">← All documents</a></nav>',
            content=content,
            sidebar=sidebar,
        )
        destination = OUT / out_rel
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(page, encoding="utf-8")
        generated.append((out_rel, title))

    # 3. Build the index page from the root README plus a document listing.
    index_parts: list[str] = []
    if root_readme_text.strip():
        index_parts.append(render(root_readme_text)[0])
    else:
        index_parts.append("<h1>Attachments</h1>")

    if generated:
        index_parts.append("<h2>Documents</h2>")
        index_parts.append('<ul class="doc-list">')
        for out_rel, title in sorted(generated, key=lambda item: item[0].as_posix()):
            href = rel_url(out_rel)
            index_parts.append(
                f'<li><a href="{href}">{html.escape(title)}</a>'
                f'<span class="path">{html.escape(out_rel.as_posix())}</span></li>'
            )
        index_parts.append("</ul>")

    index_html = INDEX_TEMPLATE.format(
        title="Attachments",
        content="\n".join(index_parts),
    )
    (OUT / "index.html").write_text(index_html, encoding="utf-8")

    # 4. Write the stylesheet.
    assets = OUT / "assets"
    assets.mkdir(parents=True, exist_ok=True)
    (assets / "style.css").write_text(STYLE, encoding="utf-8")
    (assets / "toc.js").write_text(TOC_SCRIPT, encoding="utf-8")

    # 5. Fail loudly if any LFS objects were not materialized. Publishing
    #    pointer text instead of images is the exact problem this workflow
    #    exists to avoid.
    if pointer_files:
        print("ERROR: the following files are still Git LFS pointers:", file=sys.stderr)
        for path in pointer_files:
            print(f"  {path.relative_to(ROOT)}", file=sys.stderr)
        print("Did the checkout step run with `lfs: true` and `git lfs pull`?", file=sys.stderr)
        return 1

    print(f"Built {len(generated)} Markdown page(s) into {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(build())
