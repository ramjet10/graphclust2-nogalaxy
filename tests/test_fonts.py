"""Tests for the portable font family (stages/fonts.py)."""

from __future__ import annotations

import xml.etree.ElementTree as ET

import pytest

from graphclust2.stages import r2r
from graphclust2.stages.fonts import (
    FONT_FAMILY,
    LEGACY_FONT_FAMILIES,
    retarget_fonts,
)


@pytest.mark.parametrize("legacy", LEGACY_FONT_FAMILIES)
def test_retarget_replaces_every_legacy_reference(legacy):
    text = (
        '<svg xmlns="http://www.w3.org/2000/svg">'
        f'<text font-family="{legacy}">A</text>'
        f'<text font-family="{legacy}" font-size="7">B</text>'
        "</svg>"
    )
    new, n = retarget_fonts(text)
    assert n == 2
    for fam in LEGACY_FONT_FAMILIES:
        assert f'font-family="{fam}"' not in new
    assert new.count(f'font-family="{FONT_FAMILY}"') == 2
    ET.fromstring(new)  # still well-formed


def test_retarget_is_idempotent_and_touches_nothing_else():
    text = f'<text font-family="{FONT_FAMILY}" x="1">A</text>'
    assert retarget_fonts(text) == (text, 0)


def test_stack_prefers_native_first_and_ends_generic():
    # Windows/macOS resolve Arial natively; metric-identical Liberation Sans
    # covers Linux distros; the generic family is the last resort.
    assert FONT_FAMILY == "Arial, Liberation Sans, sans-serif"


def test_legend_font_is_the_portable_family():
    assert r2r._LEGEND_FONT == FONT_FAMILY