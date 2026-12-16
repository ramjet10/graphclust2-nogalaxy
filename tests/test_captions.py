"""Tests for the per-cluster stats captions (stages/captions.py).

Pure SVG/text post-processing — no external tools needed.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace

import pytest

from graphclust2.stages.captions import (
    add_caption,
    caption_lines,
    cons_evidence,
    load_fold_energies,
    mean_mfe_per_nt,
    member_key,
    parse_final_stats,
    run_caption_stage,
)
from graphclust2.stages.fonts import FONT_FAMILY, LEGACY_FONT_FAMILIES
from graphclust2.stages.summary import build_summary_svg


def _diagram_svg(w: float = 100.0, h: float = 80.0,
                 name: str = "cluster_1.cons",
                 family: str = LEGACY_FONT_FAMILIES[0]) -> str:
    """A minimal r2r-like diagram: root + font-size=12 title + one path."""
    return (
        '<svg xmlns="http://www.w3.org/2000/svg" version="1.0" '
        f'width="{w}" height="{h}" id="svg2403" xml:space="preserve">\n'
        '<text x="0" y="8.616" id="text1000">\n'
        '  <tspan x="0" y="8.616" fill="#000000" '
        f'font-family="{family}" font-size="12" '
        f'id="tspan1001">{name}</tspan>\n'
        "</text>\n"
        f'<path fill="#d90000" d="M 10 40 L 20,40L 20,50L 10,50Z"/>\n'
        "</svg>\n"
    )


# ------------------------------------------------------------------- parsers


def test_parse_final_stats(tmp_path):
    p = tmp_path / "cluster.final.stats"
    p.write_text(
        "CLUSTER 1 SEQS 36 IDS_UNIQUE 36 MODELS 3\n"
        "CLUSTER 2 SEQS 114 IDS_UNIQUE 114 MODELS 6\n")
    assert parse_final_stats(p) == {1: (36, 3), 2: (114, 6)}


def test_cons_evidence_parses_scores_and_annotations(tmp_path):
    p = tmp_path / "cluster_1.cons.sto"
    p.write_text(
        "# STOCKHOLM 1.0\n"
        "#=GS S1 DE RESULT 1 SCORE 168.7 EVALUE 5.4e-32 CLUSTER 1.2 LOC MISS\n"
        "#=GS S2 DE RESULT 1 SCORE 100.0 EVALUE 2e-10 CLUSTER 1.2 LOC MISS\n"
        "#=GC conss            11.2\n"
        "#=GC cov_SS_cons      0.2\n"
    )
    ev = cons_evidence(p)
    assert ev["med_bits"] == pytest.approx(134.35)   # median(168.7, 100.0)
    assert ev["worst_evalue"] == pytest.approx(2e-10)
    assert ev["pct_conserved"] == pytest.approx(75.0)  # 3 of 4 columns 1-3
    assert ev["pct_cov"] == pytest.approx(50.0)        # 1 of 2 paired columns


def test_cons_evidence_without_annotations_is_none(tmp_path):
    p = tmp_path / "bare.sto"
    p.write_text("# STOCKHOLM 1.0\n#=GS S1 DE RESULT 1\n")
    assert cons_evidence(p) is None


def test_load_fold_energies(tmp_path):
    p = tmp_path / "data.fasta.fold"
    p.write_text(
        ">1 SEQ299#1#87#+ ORIGID x\n"
        "ACGUACGU\n"
        "((((....)))) (-47.10)\n"
        ">2 SEQ300#1#86_- ORIGID y\n"
        "ACGU\n"
        "..((..)) (-10.20)\n")
    energies = load_fold_energies(p)
    assert energies["SEQ299#1#87#+"] == (-47.10, 8)
    assert energies["SEQ300#1#86_-"] == (-10.20, 4)


def test_member_key_round_trip_and_passthrough():
    assert member_key("SEQ299_1_87_+") == "SEQ299#1#87#+"
    assert member_key("SEQ300_1_86_-") == "SEQ300#1#86#-"
    assert member_key("hand_edited") == "hand_edited"


def test_mean_mfe_per_nt_skips_unjoined_members():
    energies = {"SEQ299#1#87#+": (-47.10, 8), "SEQ300#1#86#-": (-10.20, 4)}
    names = ["SEQ299_1_87_+", "SEQ300_1_86_-", "SEQ999_1_9_+"]
    # (-47.10/8 + -10.20/4) / 2 = -4.21875
    assert mean_mfe_per_nt(names, energies) == pytest.approx(-4.21875)
    assert mean_mfe_per_nt(["SEQ999_1_9_+"], energies) is None


def test_caption_lines_combinations():
    lines = caption_lines(36, 3, {"med_bits": 164.0, "worst_evalue": 4e-25,
                                  "pct_conserved": 94.4, "pct_cov": 4.0},
                          -0.51)
    assert lines == [
        "36 members · 3 models",
        "median bitscore 164 · worst evalue 4e-25",
        "MFE -0.51/nt · 94% conserved · 4% covariation",
    ]
    assert caption_lines(None, None, None, None) == []
    assert caption_lines(5, 1, None, None) == ["5 members · 1 models"]


# ------------------------------------------------------------- add_caption


def test_add_caption_sits_below_title_and_shifts_structure(tmp_path):
    p = tmp_path / "cluster_1.svg"
    p.write_text(_diagram_svg())
    lines = caption_lines(36, 3, {"med_bits": 164.0, "worst_evalue": 4e-25,
                                  "pct_conserved": 94.4, "pct_cov": 4.0},
                          -0.51)  # 3 caption lines
    add_caption(p, lines)
    text = p.read_text()
    ET.fromstring(text)  # well-formed
    assert text.isascii()
    # caption group present, below the title baseline
    cap = re.search(r'<g id="graphclust2-caption".*?</g>', text, re.DOTALL)
    assert cap and "36 members" in cap.group(0)
    assert f'font-family="{FONT_FAMILY}"' in cap.group(0)
    ys = [float(m) for m in
          re.findall(r'y="([-\d.]+)"', cap.group(0))]
    assert min(ys) > 8.616
    # the structure markup is untouched, inside the shift wrapper
    assert 'd="M 10 40 L 20,40L 20,50L 10,50Z"' in text
    shift = re.search(r'<g id="graphclust2-shift" '
                      r'transform="translate\(0 ([\d.]+)\)">', text)
    assert shift and float(shift.group(1)) > 0
    assert text.index('id="graphclust2-shift"') < text.index('d="M 10 40')
    # canvas grew downward by the caption block height
    root = text[:text.index(">")]
    assert 'height="107"' in root  # 80 + 3*8 + 3


def test_add_caption_is_idempotent(tmp_path):
    p = tmp_path / "cluster_1.svg"
    p.write_text(_diagram_svg())
    lines = caption_lines(36, 3, None, -0.51)
    add_caption(p, lines)
    before = p.read_text()
    add_caption(p, lines)
    assert p.read_text() == before
    assert before.count('id="graphclust2-caption"') == 1
    assert before.count('id="graphclust2-shift"') == 1


def test_add_caption_replaces_a_different_caption(tmp_path):
    p = tmp_path / "cluster_1.svg"
    p.write_text(_diagram_svg())
    add_caption(p, caption_lines(10, 1, None, None))
    add_caption(p, caption_lines(20, 2, None, None))
    text = p.read_text()
    ET.fromstring(text)
    assert text.count('id="graphclust2-caption"') == 1
    assert text.count('id="graphclust2-shift"') == 1
    assert "20 members" in text and "2 models" in text
    assert "10 members" not in text


def test_add_caption_widens_canvas_for_long_captions(tmp_path):
    p = tmp_path / "cluster_1.svg"
    p.write_text(_diagram_svg(w=60.0))
    add_caption(p, caption_lines(123456, 7, None, -0.99))
    root = p.read_text()[:p.read_text().index(">")]
    assert float(re.search(r'width="([\d.]+)"', root).group(1)) > 60.0


def test_add_caption_errors(tmp_path):
    bad = tmp_path / "x.svg"
    bad.write_text("<html>not svg</html>")
    with pytest.raises(ValueError):
        add_caption(bad, ["a"])
    notitle = tmp_path / "nt.svg"
    notitle.write_text(
        '<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10">'
        '<path d="M 0 0 L 1 1"/></svg>')
    with pytest.raises(ValueError):
        add_caption(notitle, ["a"])


def test_add_caption_without_lines_is_noop(tmp_path):
    p = tmp_path / "cluster_1.svg"
    p.write_text(_diagram_svg())
    before = p.read_text()
    add_caption(p, [])
    assert p.read_text() == before


# ---------------------------------------------------------- stage + summary


def _cluster_files(tmp_path: Path) -> SimpleNamespace:
    (tmp_path / "r2r").mkdir(exist_ok=True)
    (tmp_path / "results").mkdir(exist_ok=True)
    (tmp_path / "GSPAN").mkdir(exist_ok=True)
    (tmp_path / "COLLECT").mkdir(exist_ok=True)
    stats = tmp_path / "COLLECT" / "cluster.final.stats"
    stats.write_text("CLUSTER 1 SEQS 36 IDS_UNIQUE 36 MODELS 3\n")
    cons = tmp_path / "r2r" / "cluster_1.cons.sto"
    cons.write_text(
        "# STOCKHOLM 1.0\n"
        "#=GS S1 DE RESULT 1 SCORE 168.7 EVALUE 5.4e-32 LOC MISS\n"
        "#=GC conss 1112\n")
    fa = tmp_path / "results" / "1.cluster.all.fa"
    fa.write_text(">SEQ299_1_87_+ RESULT 1\nACGU\n")
    fold = tmp_path / "GSPAN" / "data.fasta.fold"
    fold.write_text(">1 SEQ299#1#87#+\nACGU\n((((....)))) (-8.00)\n")
    diagram = tmp_path / "r2r" / "cluster_1.svg"
    diagram.write_text(_diagram_svg())
    return SimpleNamespace(
        results=[SimpleNamespace(ok=True, name="cluster_1",
                                 diagram=diagram, consensus=cons)],
        stats=stats, fold=fold, results_dir=tmp_path / "results",
        diagram=diagram)


def test_run_caption_stage_annotates_diagram(tmp_path):
    cf = _cluster_files(tmp_path)
    n = run_caption_stage(cf.results, cf.stats, cf.fold,
                          results_dir=cf.results_dir)
    assert n == 1
    text = cf.diagram.read_text()
    assert "36 members" in text and "3 models" in text
    assert "median bitscore 169" in text  # 168.7 rounded
    assert "MFE -2.00/nt" in text   # -8.00 / 4 nt
    assert "100% conserved" in text


@pytest.mark.parametrize("legacy", LEGACY_FONT_FAMILIES)
def test_caption_stage_swaps_legacy_font_family(tmp_path, legacy):
    # the fixture diagram carries a legacy family (r2r's Vera, or the
    # DejaVu an earlier pipeline release wrote)
    cf = _cluster_files(tmp_path)
    cf.diagram.write_text(_diagram_svg(family=legacy))
    assert legacy in cf.diagram.read_text()
    run_caption_stage(cf.results, cf.stats, cf.fold,
                      results_dir=cf.results_dir)
    text = cf.diagram.read_text()
    for fam in LEGACY_FONT_FAMILIES:
        assert f'font-family="{fam}"' not in text
    assert f'font-family="{FONT_FAMILY}"' in text
    # ... and a second run changes nothing (idempotent)
    before = text
    run_caption_stage(cf.results, cf.stats, cf.fold,
                      results_dir=cf.results_dir)
    assert cf.diagram.read_text() == before


def test_run_caption_stage_without_fold_skips_mfe(tmp_path):
    cf = _cluster_files(tmp_path)
    n = run_caption_stage(cf.results, cf.stats, None)
    assert n == 1
    text = cf.diagram.read_text()
    assert "MFE" not in text
    assert "36 members" in text


def test_summary_sheet_inherits_captions(tmp_path):
    cf = _cluster_files(tmp_path)
    run_caption_stage(cf.results, cf.stats, cf.fold,
                      results_dir=cf.results_dir)
    sheet = build_summary_svg(
        [("cluster_1", cf.diagram)], tmp_path / "summary.svg")
    text = sheet.read_text()
    ET.fromstring(text)
    assert text.isascii()
    # caption + shift groups ride along, namespaced per structure
    assert 'id="cluster_1-graphclust2-caption"' in text
    assert 'id="cluster_1-graphclust2-shift"' in text
    assert text.count('id="graphclust2-legend"') == 1  # one shared legend
    # the dangling shift group (cut before the legend) is closed
    assert text.count("<g") == text.count("</g>")