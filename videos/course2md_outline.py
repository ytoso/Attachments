#!/usr/bin/env python3
"""
Post-process a course2md-generated Markdown file:

  1. Turn video timestamp headings into plain timestamp links.
     e.g.  ## [00:01](https://youtu.be/...&t=1)
        -> [00:01](https://youtu.be/...&t=1)
  2. Fetch the YouTube chapter outline and insert each chapter as an H2
     heading immediately before the transcript section that contains it.

Usage:
    python3 course2md_outline.py README.md            # edit in place
    python3 course2md_outline.py README.md -o out.md  # write elsewhere
    python3 course2md_outline.py README.md --no-chapters
    python3 course2md_outline.py README.md --debug

The script is idempotent: running it again on its own output produces the
same file. Standard library only; no yt-dlp required.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.error
import urllib.request
from pathlib import Path

TIMESTAMP_HEADING_RE = re.compile(
    r"^#{1,6}\s+"
    r"(?P<link>\[\d{1,2}:\d{2}(?::\d{2})?\]\([^)]*\))"
    r"\s*$"
)
TIMESTAMP_PLAIN_RE = re.compile(
    r"^(?P<link>\[(?P<h>\d{1,2}):(?P<m>\d{2})(?::(?P<s>\d{2}))?\]"
    r"\((?P<url>[^)]*)\))\s*$"
)
WATCH_ID_RE = re.compile(
    r"(?:youtube\.com/watch\?[^)\s]*v=|youtu\.be/)([A-Za-z0-9_-]{11})"
)
CHAPTER_RE = re.compile(
    r'"chapterRenderer":\{"title":\{"simpleText":"(?P<title>.*?)"\},'
    r'"timeRangeStartMillis":(?P<ms>\d+)'
)
CHAPTER_RE_FLEX = re.compile(
    r'"chapterRenderer":\{"title":\{"simpleText":"'
    r'(?P<title>(?:\\.|[^"\\])*)"\}[^{}]*?'
    r'"timeRangeStartMillis":(?P<ms>\d+)'
)
DESCRIPTION_RE = re.compile(
    r'"shortDescription":"(?P<desc>.*?)","isCrawlable', re.S
)
DESC_CHAPTER_RE = re.compile(
    r"^\s*(?P<h>\d{1,2}):(?P<m>\d{2})(?::(?P<s>\d{2}))?\s+(?P<title>\S.*)$",
    re.M,
)


def _unescape_js_string(value: str) -> str:
    """Decode a JavaScript string body (handles \\uXXXX, \\", etc.)."""
    try:
        return json.loads(f'"{value}"')
    except (json.JSONDecodeError, ValueError):
        return value


def _seconds(h: str, m: str, s: str | None = None) -> int:
    """Convert mm:ss or hh:mm:ss to seconds."""
    if s is None:
        return int(h) * 60 + int(m)
    return int(h) * 3600 + int(m) * 60 + int(s)


def _format_time(seconds: int) -> str:
    hours, remainder = divmod(seconds, 3600)
    minutes, secs = divmod(remainder, 60)
    if hours:
        return f"{hours}:{minutes:02d}:{secs:02d}"
    return f"{minutes:02d}:{secs:02d}"


def extract_video_id(markdown: str) -> str | None:
    match = WATCH_ID_RE.search(markdown)
    return match.group(1) if match else None


def fetch_youtube_html(video_id: str) -> str:
    url = f"https://www.youtube.com/watch?v={video_id}"
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": (
                "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
                "AppleWebKit/537.36 (KHTML, like Gecko) "
                "Chrome/124.0 Safari/537.36"
            ),
            "Accept-Language": "en-US,en;q=0.9",
        },
    )
    with urllib.request.urlopen(request, timeout=30) as response:
        return response.read().decode("utf-8", errors="replace")


def parse_chapters(html: str) -> list[tuple[int, str]]:
    """Return [(seconds, title), ...], sorted and de-duplicated."""
    chapters: list[tuple[int, str]] = []

    for match in CHAPTER_RE.finditer(html):
        title = _unescape_js_string(match.group("title")).strip()
        seconds = int(match.group("ms")) // 1000
        if title:
            chapters.append((seconds, title))

    if not chapters:
        for match in CHAPTER_RE_FLEX.finditer(html):
            title = _unescape_js_string(match.group("title")).strip()
            seconds = int(match.group("ms")) // 1000
            if title:
                chapters.append((seconds, title))

    if not chapters:
        # Fallback: chapter timestamps listed in the video description.
        desc_match = DESCRIPTION_RE.search(html)
        if desc_match:
            description = _unescape_js_string(desc_match.group("desc"))
            for line in description.splitlines():
                match = DESC_CHAPTER_RE.match(line)
                if not match:
                    continue
                title = match.group("title").strip().rstrip("-–— ").strip()
                if not title:
                    continue
                chapters.append(
                    (
                        _seconds(
                            match.group("h"), match.group("m"), match.group("s")
                        ),
                        title,
                    )
                )

    seen: set[str] = set()
    unique: list[tuple[int, str]] = []
    for seconds, title in sorted(chapters):
        if title not in seen:
            seen.add(title)
            unique.append((seconds, title))
    return unique


def process_markdown(
    markdown: str,
    chapters: list[tuple[int, str]],
    add_chapters: bool = True,
) -> tuple[str, int, int]:
    """Return (new_markdown, demoted_timestamps, inserted_chapters)."""
    lines = markdown.splitlines()
    chapter_titles = {title for _, title in chapters}

    # 1. Remove chapter H2s inserted by a previous run (idempotency).
    if add_chapters and chapter_titles:
        cleaned: list[str] = []
        skip_blank = False
        for line in lines:
            if skip_blank:
                skip_blank = False
                if line.strip() == "":
                    continue
            match = re.match(r"^##\s+(.*?)\s*$", line)
            if match and match.group(1) in chapter_titles:
                skip_blank = True
                continue
            cleaned.append(line)
        lines = cleaned

    # 2. Demote timestamp headings to plain timestamp links.
    demoted = 0
    for index, line in enumerate(lines):
        match = TIMESTAMP_HEADING_RE.match(line)
        if match:
            lines[index] = match.group("link")
            demoted += 1

    inserted = 0
    if add_chapters and chapters:
        # 3. Locate plain timestamp lines and their times.
        timestamps: list[tuple[int, int]] = []
        for index, line in enumerate(lines):
            match = TIMESTAMP_PLAIN_RE.match(line)
            if match:
                timestamps.append(
                    (
                        index,
                        _seconds(
                            match.group("h"), match.group("m"), match.group("s")
                        ),
                    )
                )

        if not timestamps:
            return "\n".join(lines) + ("\n" if markdown.endswith("\n") else ""), demoted, 0

        # 4. Map each chapter to the nearest timestamp section.
        insertions: dict[int, list[str]] = {}
        for seconds, title in chapters:
            _, (index, _) = min(
                enumerate(timestamps),
                key=lambda item: (abs(item[1][1] - seconds), item[0]),
            )
            insertions.setdefault(index, []).append(title)
            inserted += 1

        # 5. Insert H2 outline headings before their sections.
        output: list[str] = []
        for index, line in enumerate(lines):
            for title in insertions.get(index, []):
                output.append(f"## {title}")
                output.append("")
            output.append(line)
        lines = output

    result = "\n".join(lines)
    if markdown.endswith("\n"):
        result += "\n"
    return result, demoted, inserted


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Make course2md timestamps plain and add YouTube chapter H2 headings."
    )
    parser.add_argument("file", help="course2md Markdown file to process")
    parser.add_argument(
        "-o",
        "--output",
        help="write to this file instead of editing in place",
    )
    parser.add_argument(
        "--no-chapters",
        action="store_true",
        help="only demote timestamps; do not fetch or insert chapters",
    )
    parser.add_argument(
        "--debug", action="store_true", help="print chapter extraction details"
    )
    args = parser.parse_args()

    path = Path(args.file)
    markdown = path.read_text(encoding="utf-8")

    chapters: list[tuple[int, str]] = []
    if not args.no_chapters:
        video_id = extract_video_id(markdown)
        if not video_id:
            print("warning: no YouTube video ID found; skipping chapters", file=sys.stderr)
        else:
            try:
                html = fetch_youtube_html(video_id)
                chapters = parse_chapters(html)
            except (urllib.error.URLError, TimeoutError, OSError) as error:
                print(f"warning: could not fetch video page: {error}", file=sys.stderr)
            if not chapters:
                print("warning: no YouTube chapters found", file=sys.stderr)

    if args.debug:
        for seconds, title in chapters:
            print(f"{_format_time(seconds)}  {title}", file=sys.stderr)

    result, demoted, inserted = process_markdown(
        markdown, chapters, add_chapters=not args.no_chapters
    )

    output_path = Path(args.output) if args.output else path
    output_path.write_text(result, encoding="utf-8")

    print(
        f"{output_path}: demoted {demoted} timestamp heading(s), "
        f"inserted {inserted} chapter heading(s)",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
