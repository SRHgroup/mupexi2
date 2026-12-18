import os
import subprocess
import sys

import pytest

from mupexi2.core import (
    build_fusion_info,
    chopchop,
    parse_genotype_state,
    junction_output_filename,
    should_apply_context_variant,
    create_vep_compatible_vcf,
    extract_peptide_length,
    infer_source_set_from_info,
    read_options,
    resolve_sample_indices,
    vcf_has_sourceset,
)


def test_extract_peptide_length_range():
    assert extract_peptide_length("9-11") == [9, 10, 11]


def test_extract_peptide_length_csv():
    assert extract_peptide_length("8,10,12") == [8, 10, 12]


def test_cli_help_exits_zero():
    # Use module invocation so this works in editable installs without relying on console scripts
    p = subprocess.run([sys.executable, "-m", "mupexi2.cli", "-h"], capture_output=True, text=True)
    assert p.returncode == 0
    # usage() prints help to stdout
    assert "MuPeXI" in (p.stdout + p.stderr)


def test_default_config_path_is_packaged(tmp_path):
    # read_options does not touch filesystem. We only check it picks a non-root default.
    opts = read_options(["-v", "dummy.vcf"])
    assert opts.config.endswith("config.ini")
    # Important: should not resolve to /config.ini when running as a console script.
    assert not os.path.isabs(opts.config) or "site-packages" in opts.config or "src" in opts.config


def test_new_vcf_mode_defaults():
    opts = read_options(["-v", "dummy.vcf"])
    assert opts.vcf_type == "mutect2"
    assert opts.germlines is False
    assert opts.rna_edit is False
    assert opts.rnaedit_known_only is True
    assert opts.rnaedit_known_key == "KNOWN_RNAEDIT_DB"
    assert opts.splicing_file is None


def test_new_vcf_mode_parsing():
    opts = read_options([
        "-v", "dummy.vcf",
        "--vcf-type", "merged",
        "--germlines", "true",
        "--rna-edit", "true",
        "--tumor-sample", "TUMOR",
        "--normal-sample", "DNA_NORMAL",
        "--rnaedit-allow-novel",
        "--rnaedit-known-key", "MY_KEY",
    ])
    assert opts.vcf_type == "merged"
    assert opts.germlines is True
    assert opts.rna_edit is True
    assert opts.tumor_sample == "TUMOR"
    assert opts.normal_sample == "DNA_NORMAL"
    assert opts.rnaedit_known_only is False
    assert opts.rnaedit_known_key == "MY_KEY"


def test_splicing_option_parsing_and_species_short_option():
    opts = read_options(["-S", "sample.neosplicing.tsv"])
    assert opts.splicing_file == "sample.neosplicing.tsv"
    assert opts.species == "human"
    assert opts.prefix == "sample"

    opts = read_options(["-v", "dummy.vcf", "-s", "mouse"])
    assert opts.splicing_file is None
    assert opts.species == "mouse"

    opts = read_options(["--splicing", "sample.neosplicing.tsv", "--species", "mouse_black6"])
    assert opts.splicing_file == "sample.neosplicing.tsv"
    assert opts.species == "mouse_black6"


def test_junction_output_filename_cases():
    assert junction_output_filename("sample", "fusions.tsv", None) == "sample_fus.mupexi"
    assert junction_output_filename("sample", None, "splicing.tsv") == "sample_neospl.mupexi"
    assert junction_output_filename("sample", "fusions.tsv", "splicing.tsv") == "sample_neojunctions.mupexi"
    assert junction_output_filename("sample", None, None) is None


def test_infer_source_set_from_info():
    assert infer_source_set_from_info("AC=1;SOURCE_SET=RNA_EDIT;DP=10") == "RNA_EDIT"
    assert infer_source_set_from_info("AC=1;SOMATIC;DP=10") == "SOMATIC"
    assert infer_source_set_from_info("AC=1;GERMLINE;DP=10") == "GERMLINE"
    assert infer_source_set_from_info("AC=1;DP=10") == "UNKNOWN"


def test_vcf_has_sourceset(tmp_path):
    p = tmp_path / "with_ss.vcf"
    p.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tDNA_NORMAL\n"
        "1\t10\t.\tA\tG\t.\tPASS\tSOURCE_SET=RNA_EDIT\tGT\t0/1\t0/0\n"
    )
    assert vcf_has_sourceset(str(p), None) is True

    p2 = tmp_path / "without_ss.vcf"
    p2.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tDNA_NORMAL\n"
        "1\t10\t.\tA\tG\t.\tPASS\tDP=3\tGT\t0/1\t0/0\n"
    )
    assert vcf_has_sourceset(str(p2), None) is False


def test_create_vep_compatible_vcf_filters_rna_edit_known_only(tmp_path):
    vcf = tmp_path / "input.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tDNA_NORMAL\n"
        "chr1\t10\t.\tA\tG\t.\tPASS\tSOURCE_SET=SOMATIC\tGT:AD:AF\t0/1:10,5:0.33\t0/0:12,0:0.0\n"
        "chr1\t11\t.\tA\tT\t.\tq10\tSOURCE_SET=SOMATIC\tGT:AD:AF\t0/1:10,5:0.33\t0/0:12,0:0.0\n"
        "chr1\t12\t.\tA\tC\t.\tstrand_bias\tSOURCE_SET=RNA_EDIT;KNOWN_RNAEDIT_DB=REDIportal\tGT:AD:AF\t0/1:10,5:0.33\t0/0:12,0:0.0\n"
        "chr1\t13\t.\tA\tC\t.\tstrand_bias\tSOURCE_SET=RNA_EDIT;KNOWN_RNAEDIT_DB=APOBEC3_MOTIF\tGT:AD:AF\t0/1:10,5:0.33\t0/0:12,0:0.0\n"
        "chr1\t14\t.\tA\tC\t.\tstrand_bias\tSOURCE_SET=RNA_EDIT\tGT:AD:AF\t0/1:10,5:0.33\t0/0:12,0:0.0\n"
        "chr1\t15\t.\tA\tC\t.\tPASS\tSOURCE_SET=GERMLINE\tGT:AD:AF\t0/1:10,5:0.33\t0/0:12,0:0.0\n"
    )
    out = create_vep_compatible_vcf(
        str(vcf), None, None, str(tmp_path), "x", str(tmp_path), None,
        germlines=True, rna_edit=True, rnaedit_known_only=True, rnaedit_known_key="KNOWN_RNAEDIT_DB"
    )
    with open(out.name) as fh:
        lines = [ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")]
    assert len(lines) == 4
    assert lines[0].startswith("1\t10")
    assert any("\t12\t" in ln for ln in lines)
    assert any("\t13\t" in ln for ln in lines)
    assert any("\t15\t" in ln for ln in lines)


def test_resolve_sample_indices_new_names():
    header = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "DNA_NORMAL", "TUMOR"]
    t_idx, n_idx, t_name, n_name = resolve_sample_indices(header)
    assert t_idx == 10
    assert n_idx == 9
    assert t_name == "TUMOR"
    assert n_name == "DNA_NORMAL"


def test_parse_genotype_state_and_context_rule():
    primary = parse_genotype_state("0|1", "17005")
    same_hap = parse_genotype_state("0|1", "17005")
    other_hap = parse_genotype_state("1|0", "17005")
    hom_alt = parse_genotype_state("1/1", "")
    assert should_apply_context_variant(primary, same_hap) is True
    assert should_apply_context_variant(primary, other_hap) is False
    assert should_apply_context_variant(primary, hom_alt) is True


def test_build_fusion_info_ignores_missing_discarded_file(tmp_path):
    fusion_tsv = tmp_path / "sample.fusions_arriba.tsv"
    fusion_tsv.write_text(
        "#gene1\tgene2\tgene_id1\tgene_id2\ttranscript_id1\ttranscript_id2\t"
        "discordant_mates\tsplit_reads1\tsplit_reads2\treading_frame\tsite1\tsite2\t"
        "breakpoint1\tbreakpoint2\tpeptide_sequence\tconfidence\n"
        "GENEA\tGENEB\tENSG000001\tENSG000002\tENST000001\tENST000002\t"
        "10\t4\t3\tinframe\texonic\texonic\t1:1000\t1:2000\tAAA|BBB\thigh\n"
        "GENEC\tGENED\tENSG000003\tENSG000004\tENST000003\tENST000004\t"
        "1\t1\t0\tinframe\texonic\texonic\t1:3000\t1:4000\tCCC|DDD\tmedium\n"
    )
    missing_discarded = tmp_path / "sample.fusions_arriba_discarded.tsv"
    info, _, counters = build_fusion_info(
        fusion_file=str(fusion_tsv),
        webserver=None,
        discarded_fusion_file=str(missing_discarded),
    )
    assert len(info) == 1
    assert counters.get("in-frame") == 1


def test_build_fusion_info_accepts_splicing_arriba_like_rows(tmp_path):
    splicing_tsv = tmp_path / "sample.neosplicing.tsv"
    splicing_tsv.write_text(
        "#gene1\tgene2\tgene_id1\tgene_id2\ttranscript_id1\ttranscript_id2\t"
        "discordant_mates\tsplit_reads1\tsplit_reads2\treading_frame\tsite1\tsite2\t"
        "breakpoint1\tbreakpoint2\tpeptide_sequence\tconfidence\tsample\tsource\n"
        "ACAP3\tACAP3\tENSG00000131584\tENSG00000131584\tENST00000353662\tENST00000353662\t"
        "10\t10\t0\tinframe\texon:E12:1297822-1297933\texon:E11:1298013-1298113\t"
        # --fusion-confidence applies to splicing input on the same terms as to fusions, and defaults to
        # high; the tier itself is covered in test_fusion_filter.py, so this row is high to keep this test
        # about parsing Arriba-like splicing rows.
        "chr1:1297933\tchr1:1298030\tMVEAGK|ELHAAG\thigh\tPat101_RNA_TUMOUR\tNEOSPLICING\n"
    )
    info, transcript_info, counters = build_fusion_info(
        fusion_file=str(splicing_tsv),
        webserver=None,
        event_source="splicing",
    )
    assert len(info) == 1
    assert info[0].event_source == "splicing"
    assert info[0].reading_frame == "in-frame"
    assert info[0].gene_id2 == "ENSG00000131584"
    assert info[0].trans_id2 == "ENST00000353662"
    assert counters.get("in-frame") == 1
    assert list(transcript_info.values())[0] == {"ENSG00000131584|ENSG00000131584": [["ENST00000353662", "ENST00000353662"]]}


def test_build_fusion_info_filters_edge_pipe_junctions(tmp_path):
    splicing_tsv = tmp_path / "sample.neosplicing.tsv"
    splicing_tsv.write_text(
        "#gene1\tgene2\tgene_id1\tgene_id2\ttranscript_id1\ttranscript_id2\t"
        "discordant_mates\tsplit_reads1\tsplit_reads2\treading_frame\tsite1\tsite2\t"
        "breakpoint1\tbreakpoint2\tpeptide_sequence\tconfidence\n"
        "GENEA\tGENEA\tENSG000001\tENSG000001\tENST000001\tENST000001\t"
        "10\t5\t0\tinframe\texonic\texonic\t1:1000\t1:1100\tAAA|BBBBBB\thigh\n"
        "GENEB\tGENEB\tENSG000002\tENSG000002\tENST000002\tENST000002\t"
        "10\t5\t0\tinframe\texonic\texonic\t1:2000\t1:2100\t|BBBBBBBBB\thigh\n"
        "GENEC\tGENEC\tENSG000003\tENSG000003\tENST000003\tENST000003\t"
        "10\t5\t0\tinframe\texonic\texonic\t1:3000\t1:3100\tCCCCCCCCC|\thigh\n"
        "GENED\tGENED\tENSG000004\tENSG000004\tENST000004\tENST000004\t"
        "10\t5\t0\toutframe\texonic\texonic\t1:4000\t1:4100\t|DDDDDDDDD\thigh\n"
        "GENEE\tGENEE\tENSG000005\tENSG000005\tENST000005\tENST000005\t"
        "10\t5\t0\toutframe\texonic\texonic\t1:5000\t1:5100\tEEEEEEEEE|\thigh\n"
    )
    info, _, counters = build_fusion_info(
        fusion_file=str(splicing_tsv),
        webserver=None,
        event_source="splicing",
    )
    assert [row.protein_sequence for row in info] == ["AAA|BBBBBB", "|DDDDDDDDD"]
    assert counters == {"in-frame": 1, "out-of-frame": 1}


def test_chopchop_out_of_frame_left_edge_pipe_chops_downstream_until_end():
    peptides = chopchop("|MVEAGKELHAAG", 9, mut_type="FUS", reading_frame="out-of-frame")
    assert peptides == ["|MVEAGKELH", "|VEAGKELHA", "|EAGKELHAA", "|AGKELHAAG"]
