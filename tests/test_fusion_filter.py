"""Fusion acceptance: Arriba's confidence tier instead of a hardcoded read-count rule.

The old rule kept a fusion only if split_reads > 3 AND discordant_mates > 1. That inverts Arriba's own
logic -- Arriba treats split-read-only evidence as acceptable and discordant-only evidence as suspect -- and
on a 108-patient cohort it discarded 206 high-confidence in-frame coding fusions, 888 of the 2247
high-confidence coding calls having no discordant mates at all.
"""
import pytest

from mupexi2.core import (
    FUSION_CONFIDENCE_TIERS,
    accepted_confidence_tiers,
    build_fusion_info,
    fusion_call_rank,
    fusion_header_lines,
    normalize_fusion_confidence,
    read_options,
)

HEADER = ("#gene1\tgene2\tgene_id1\tgene_id2\ttranscript_id1\ttranscript_id2\t"
          "discordant_mates\tsplit_reads1\tsplit_reads2\treading_frame\tsite1\tsite2\t"
          "breakpoint1\tbreakpoint2\tpeptide_sequence\tconfidence\ttype\n")


def _row(name, discordant, split1, split2, confidence, fusion_type="translocation"):
    return ("{n}A\t{n}B\tENSG_{n}1\tENSG_{n}2\tENST_{n}1\tENST_{n}2\t"
            "{d}\t{s1}\t{s2}\tinframe\texonic\texonic\t1:1000\t2:2000\tAAA|BBB\t{c}\t{t}\n").format(
        n=name, d=discordant, s1=split1, s2=split2, c=confidence, t=fusion_type)


def _calls(tmp_path, rows, header=HEADER, **kwargs):
    path = tmp_path / "fusions.tsv"
    path.write_text(header + "".join(rows))
    info, _, _ = build_fusion_info(fusion_file=str(path), webserver=None, **kwargs)
    return info


def _symbols(info):
    return sorted(call.symbols.split("|")[0] for call in info)


# ---------------------------------------------------------------------------------------------------------
# The confidence tier
# ---------------------------------------------------------------------------------------------------------

def test_default_tier_keeps_high_confidence_calls_with_no_discordant_mates(tmp_path):
    # The case the old AND rule got wrong: Arriba is confident, but there is not a single discordant mate.
    info = _calls(tmp_path, [_row("HI", discordant=0, split1=6, split2=5, confidence="high")],
                  confidence_tier="high")
    assert _symbols(info) == ["HIA"]


def test_default_tier_rejects_medium_and_low(tmp_path):
    info = _calls(tmp_path, [_row("HI", 2, 5, 5, "high"),
                             _row("MED", 9, 9, 9, "medium"),
                             _row("LOW", 9, 9, 9, "low")], confidence_tier="high")
    assert _symbols(info) == ["HIA"]


def test_tiers_are_cumulative(tmp_path):
    rows = [_row("HI", 2, 5, 5, "high"), _row("MED", 2, 5, 5, "medium"), _row("LOW", 2, 5, 5, "low")]
    assert _symbols(_calls(tmp_path, rows, confidence_tier="medium")) == ["HIA", "MEDA"]
    assert _symbols(_calls(tmp_path, rows, confidence_tier="low")) == ["HIA", "LOWA", "MEDA"]
    assert accepted_confidence_tiers("high") == {"high"}
    assert accepted_confidence_tiers("low") == set(FUSION_CONFIDENCE_TIERS)


def test_unrecognised_confidence_is_treated_as_low(tmp_path):
    # Never silently promoted into a stricter tier.
    assert normalize_fusion_confidence("HIGH") == "high"
    assert normalize_fusion_confidence("") == "low"
    assert normalize_fusion_confidence(None) == "low"
    assert normalize_fusion_confidence("probably?") == "low"
    rows = [_row("ODD", 9, 9, 9, "probably?")]
    assert _calls(tmp_path, rows, confidence_tier="high") == []
    assert _symbols(_calls(tmp_path, rows, confidence_tier="low")) == ["ODDA"]


# ---------------------------------------------------------------------------------------------------------
# Read thresholds: off by default, OR when set
# ---------------------------------------------------------------------------------------------------------

def test_no_read_floor_by_default(tmp_path):
    # Arriba's own min_support and discordant_mates filters already bind upstream.
    info = _calls(tmp_path, [_row("THIN", discordant=0, split1=1, split2=0, confidence="high")],
                  confidence_tier="high")
    assert _symbols(info) == ["THINA"]


def test_read_thresholds_are_combined_with_or(tmp_path):
    rows = [_row("SPLIT", discordant=0, split1=10, split2=0, confidence="high"),
            _row("DISC", discordant=10, split1=0, split2=0, confidence="high"),
            _row("NEITHER", discordant=1, split1=1, split2=0, confidence="high")]
    info = _calls(tmp_path, rows, confidence_tier="high", min_split_reads=5, min_discordant_mates=5)
    # AND semantics would have kept nothing at all here.
    assert _symbols(info) == ["DISCA", "SPLITA"]


def test_a_zero_threshold_does_not_swallow_the_other(tmp_path):
    # ORing in "split_reads >= 0" would make the discordant floor unreachable.
    rows = [_row("DISC", discordant=5, split1=0, split2=0, confidence="high"),
            _row("NODISC", discordant=0, split1=50, split2=50, confidence="high")]
    info = _calls(tmp_path, rows, confidence_tier="high", min_split_reads=0, min_discordant_mates=5)
    assert _symbols(info) == ["DISCA"]


# ---------------------------------------------------------------------------------------------------------
# Input without a confidence column
# ---------------------------------------------------------------------------------------------------------

NO_CONFIDENCE_HEADER = HEADER.replace("\tconfidence", "")


def _row_without_confidence(name, discordant, split1, split2):
    fields = _row(name, discordant, split1, split2, "high").rstrip("\n").split("\t")
    del fields[15]  # the confidence column
    return "\t".join(fields) + "\n"


def test_missing_confidence_column_applies_no_filter_at_all(tmp_path):
    # There is no read-count fallback: with nothing to evaluate and no thresholds set, everything is kept.
    rows = [_row_without_confidence("THIN", discordant=0, split1=1, split2=0),
            _row_without_confidence("THICK", discordant=9, split1=9, split2=9)]
    info = _calls(tmp_path, rows, header=NO_CONFIDENCE_HEADER, confidence_tier="high")
    assert _symbols(info) == ["THICKA", "THINA"]


def test_missing_confidence_column_still_honours_read_thresholds(tmp_path):
    rows = [_row_without_confidence("SPLIT_ONLY", discordant=0, split1=4, split2=4),
            _row_without_confidence("THIN", discordant=0, split1=1, split2=0)]
    info = _calls(tmp_path, rows, header=NO_CONFIDENCE_HEADER, confidence_tier="high", min_split_reads=5)
    assert _symbols(info) == ["SPLIT_ONLYA"]


def test_splicing_input_uses_the_same_confidence_default_as_fusions(tmp_path):
    rows = [_row("HI", discordant=0, split1=1, split2=0, confidence="high"),
            _row("MED", discordant=10, split1=10, split2=0, confidence="medium")]
    # Same tier, and no read floor: the thin high-confidence junction is kept and the well-covered
    # medium-confidence one is not.
    assert _symbols(_calls(tmp_path, rows, confidence_tier="high", event_source="splicing")) == ["HIA"]


# ---------------------------------------------------------------------------------------------------------
# Reported fields
# ---------------------------------------------------------------------------------------------------------

def test_junction_and_spanning_coverage_are_not_swapped(tmp_path):
    info = _calls(tmp_path, [_row("X", discordant=23, split1=46, split2=57, confidence="high")],
                  confidence_tier="high")
    call = info[0]
    assert call.junction_coverage == 103, "junction reads are the split reads crossing the breakpoint"
    assert call.spanning_coverage == 23, "spanning reads are the discordant mates"


def test_confidence_and_type_are_carried_through(tmp_path):
    info = _calls(tmp_path, [_row("X", 2, 5, 5, "high", fusion_type="duplication")], confidence_tier="high")
    assert (info[0].confidence, info[0].fusion_type) == ("high", "duplication")


def test_absent_optional_columns_report_a_dash(tmp_path):
    header = NO_CONFIDENCE_HEADER.replace("\ttype", "")
    row = _row_without_confidence("X", discordant=2, split1=3, split2=2).rstrip("\n").split("\t")
    info = _calls(tmp_path, ["\t".join(row[:-1]) + "\n"], header=header, confidence_tier="high")
    assert (info[0].confidence, info[0].fusion_type) == ("-", "-")


# ---------------------------------------------------------------------------------------------------------
# Same peptide from two different calls
# ---------------------------------------------------------------------------------------------------------

def test_the_better_supported_call_wins_a_shared_peptide():
    # 112 of 114 same-peptide collisions in the cohort are between DIFFERENT gene pairs at one breakpoint,
    # which no caller-side filter would collapse, so the choice has to be made here and has to be stable.
    def call(confidence, junction, spanning, fusion_id):
        class Call:
            pass
        c = Call()
        c.confidence, c.junction_coverage, c.spanning_coverage, c.fusion_id = (
            confidence, junction, spanning, fusion_id)
        return c

    high = call("high", 10, 2, "B::B_1:1|2:2")
    medium = call("medium", 99, 99, "A::A_1:1|2:2")
    assert fusion_call_rank(high) < fusion_call_rank(medium), "confidence outranks raw read support"

    weak = call("high", 3, 2, "A::A_1:1|2:2")
    assert fusion_call_rank(high) < fusion_call_rank(weak), "more junction reads wins within a tier"

    tie_a = call("high", 10, 2, "A::A_1:1|2:2")
    tie_b = call("high", 10, 2, "B::B_1:1|2:2")
    assert fusion_call_rank(tie_a) < fusion_call_rank(tie_b), "ties break on the id, so reruns agree"


# ---------------------------------------------------------------------------------------------------------
# CLI and provenance
# ---------------------------------------------------------------------------------------------------------

def _options(extra):
    return read_options(["-v", "x.vcf", "-a", "HLA-A02:01"] + extra)


def test_cli_defaults_and_parsing():
    defaults = _options([])
    assert defaults.fusion_confidence == "high"
    assert defaults.fusion_min_split_reads == 0
    assert defaults.fusion_min_discordant_mates == 0
    assert defaults.arriba_version == "not specified"

    tuned = _options(["--fusion-confidence", "MEDIUM", "--fusion-min-split-reads", "3",
                      "--arriba-version", "2.3.0"])
    assert tuned.fusion_confidence == "medium"
    assert tuned.fusion_min_split_reads == 3
    assert tuned.arriba_version == "2.3.0"


def test_cli_rejects_an_unknown_tier():
    with pytest.raises(SystemExit):
        _options(["--fusion-confidence", "very-high"])


def test_header_records_the_arriba_version_and_the_criteria():
    # The default delegates to Arriba's heuristic, so a future Arriba release could change MuPeXI2's
    # default behaviour silently unless the version is written down.
    lines = fusion_header_lines(_options(["--arriba-version", "2.3.0"]))
    assert lines == [("ARRIBA", "2.3.0"), ("FUSION_FILTER", "confidence>=high")]

    lines = fusion_header_lines(_options(["--fusion-min-split-reads", "3",
                                          "--fusion-min-discordant-mates", "2"]))
    assert lines[0] == ("ARRIBA", "not specified")
    assert lines[1] == ("FUSION_FILTER", "confidence>=high AND (split_reads>=3 OR discordant_mates>=2)")


def test_every_declared_fusion_column_is_actually_produced(tmp_path):
    # A name in fusion_cols that extract_fusion_info never sets would show up as a silently empty column.
    from mupexi2.core import extract_fusion_info

    info = _calls(tmp_path, [_row("X", 23, 46, 57, "high", fusion_type="duplication")],
                  confidence_tier="high")
    row = extract_fusion_info(info[0], cancer_genes=None, printed_ids=set())
    declared = ['fusion_id', 'Chr2', 'breakpoints', 'Gene_ID2', 'Transcript_ID2', 'Gene_Symbol2',
                'junction_coverage', 'spanning_coverage', 'confidence', 'reading_frame', 'type',
                'left_breakpoint_distance', 'sites']
    assert [name for name in declared if name not in row] == []
    assert (row['confidence'], row['type'], row['reading_frame']) == ('high', 'duplication', 'in-frame')
    assert (row['junction_coverage'], row['spanning_coverage']) == (103, 23)
