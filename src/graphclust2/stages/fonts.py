"""Portable font family for pipeline-generated and embedded SVG text.

No single family is installed by default on *both* Windows and Linux (DejaVu
is Linux-only, Arial/Segoe are Windows-only), so the pipeline names a stack
instead: ``Arial`` is native on Windows and macOS (and on Linux systems with
the Microsoft core fonts installed); ``Liberation Sans`` is its
metric-compatible clone, preinstalled on essentially every Linux distribution
and aliased by fontconfig (``30-metric-aliases.conf``: Arial -> Liberation
Sans, Arimo, ...); ``sans-serif`` is the last resort.  The first two are
metric-identical, so layout and our width estimates hold on every platform,
and exact-match font resolvers (vector editors that list installed families
without consulting fontconfig) find a real face on both OSes.

This replaces the Bitstream Vera Sans that r2r hardcodes into the diagrams it
renders (and, for one release, DejaVu Sans): that family is not installed on
Windows at all, so those SVGs fell back to an unintended font there.

The swap cannot reflow anything: r2r positions every glyph at absolute
coordinates, so retargeting the family leaves all geometry untouched (only
the ``font-family`` attribute changes).  Applied to all text the pipeline
generates, and to the legacy references inside r2r bodies embedded in the
summary sheet, so those SVGs open with the intended font everywhere.
"""

from __future__ import annotations

import re

__all__ = [
    "FONT_FAMILY",
    "LEGACY_FONT_FAMILIES",
    "retarget_fonts",
]

FONT_FAMILY = "Arial, Liberation Sans, sans-serif"
LEGACY_FONT_FAMILIES = ("Bitstream Vera Sans", "DejaVu Sans")

_LEGACY_ATTR = re.compile(
    'font-family="(?:'
    + "|".join(re.escape(f) for f in LEGACY_FONT_FAMILIES)
    + ')"')


def retarget_fonts(svg_text: str) -> tuple[str, int]:
    """Replace legacy font references with ``FONT_FAMILY``.

    Returns ``(text, n_replacements)``; a no-op (same string, 0) when no
    legacy references remain, which keeps every caller idempotent.
    """
    new, n = _LEGACY_ATTR.subn(f'font-family="{FONT_FAMILY}"', svg_text)
    return new, n