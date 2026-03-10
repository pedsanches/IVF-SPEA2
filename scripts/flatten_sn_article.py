#!/usr/bin/env python3
"""
Flatten sn-article.tex into a single-file submission source.

This script recursively inlines \input{...} directives and writes the result to
paper/src/sn-article_submission.tex.
"""

from __future__ import annotations

import re
from pathlib import Path


ROOT = Path("/home/pedro/desenvolvimento/ivfspea2")
SOURCE = ROOT / "paper" / "src" / "sn-article.tex"
TARGET = ROOT / "paper" / "src" / "sn-article_submission.tex"

INPUT_RE = re.compile(r"\\input\{([^}]+)\}")


def inline_file(path: Path) -> str:
    text = path.read_text(encoding="utf-8")

    def replace(match: re.Match[str]) -> str:
        rel = match.group(1)
        child = (path.parent / rel).resolve()
        if rel == "..." or not child.exists():
            return match.group(0)
        content = inline_file(child)
        begin = f"% BEGIN INLINED FROM {child.relative_to(ROOT)}\n"
        end = f"\n% END INLINED FROM {child.relative_to(ROOT)}\n"
        return begin + content + end

    return INPUT_RE.sub(replace, text)


def main() -> None:
    flattened = inline_file(SOURCE)
    flattened = flattened.replace(r"\input{...}", r"\input")
    flattened = flattened.replace(
        r"\documentclass[pdflatex,sn-mathphys-ay]{sn-jnl}",
        r"\documentclass[pdflatex,sn-mathphys-ay]{../cls/sn-jnl}",
        1,
    )
    flattened = flattened.replace("\\usepackage[title]{appendix}%\n", "", 1)
    TARGET.write_text(flattened, encoding="utf-8")
    print(f"Saved: {TARGET}")


if __name__ == "__main__":
    main()
