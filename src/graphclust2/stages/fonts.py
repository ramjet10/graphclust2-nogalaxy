"""Portable font family for pipeline-generated and embedded SVG text.

r2r hardcodes ``Bitstream Vera Sans`` into the diagrams it renders.  That
family is old and not guaranteed to be installed on a Linux system (or to be
listed by vector editors); ``DejaVu Sans`` is the de-facto standard Linux
sans, the direct metric-compatible successor of Bitstream Vera Sans, and is
preinstalled on essentially every distribution.  Render comparisons show the
swap is pixel-identical for every glyph the pipeline emits (structure
letters, digits, ``>=``, ``%``, caption separators); the only difference
found is a ~0.5 pt dash advance in large title text.

The swap cannot reflow anything: r2r positions every glyph at absolute
coordinates, so retargeting the family leaves all geometry untouched (only
the ``font-family`` attribute changes).  Applied to all text the pipeline
generates, and to the legacy references inside r2r bodies embedded in the
summary sheet, so those SVGs open with the right font everywhere.
"""

from __future__ import annotations

import re

__all__ = ["FONT_FAMILY", "LEGACY_FONT_FAMILY", "retarget_fonts"]

FONT_FAMILY = "DejaVu Sans"
LEGACY_FONT_FAMILY = "Bitstream Vera Sans"

_LEGACY_ATTR = re.compile(
    rf'font-family="{re.escape(LEGACY_FONT_FAMILY)}"')


def retarget_fonts(svg_text: str) -> tuple[str, int]:
    """Replace legacy Vera font references with ``FONT_FAMILY``.

    Returns ``(text, n_replacements)``; a no-op (same string, 0) when no
    legacy references remain, which keeps every caller idempotent.
    """
    new, n = _LEGACY_ATTR.subn(f'font-family="{FONT_FAMILY}"', svg_text)
    return new, n