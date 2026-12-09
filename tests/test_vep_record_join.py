"""VEP rows must be joined to their exact source VCF record.

VEP drops the shared anchor base of an indel, so it reports an insertion at VCF POS 100 as Location 100-101 and a
deletion at POS 200 from 201 on. A join on (chrom, POS) misses every such indel, and a missed GERMLINE indel used to
fall through as an UNKNOWN primary and be reported as a SOMATIC neoantigen. Germline variants are context only: they
may change the peptide of a nearby somatic / RNA-edit primary on the same phased copy, but never become a primary.
"""
from types import SimpleNamespace

import pytest

from mupexi2.core import (
    build_vep_info,
    create_vep_compatible_vcf,
    infer_source_set_from_info,
    keep_vep_file,
    primary_origin_label,
    vep_default_uploaded_variation,
)
from mupexi2.vep_strandness_control import VEPStrandnessStats

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDNA_NORMAL\tTUMOR\n"

# (pos, ref, alt, source, extra_info, tumor_gt, tumor_ps)
RECORDS = [
    (100, "A", "AGGC", "GERMLINE", "", "0/1", "."),       # germline inframe insertion, VEP Location 1:100-101
    (200, "CA", "C", "GERMLINE", "", "0/1", "."),         # germline 1-bp deletion (frameshift), VEP Location 1:201
    (300, "GAAT", "G", "GERMLINE", "", "1/1", "."),       # germline inframe deletion, VEP Location 1:301-303
    (400, "A", "G", "SOMATIC", "", "0/1", "."),           # somatic SNV
    (500, "TC", "T", "SOMATIC", "", "0/1", "."),          # somatic 1-bp deletion, VEP Location 1:501 ...
    (501, "C", "G", "GERMLINE", "", "0/1", "."),          # ... which equals the POS of this germline SNV
    (600, "A", "G", "RNA_EDIT", ";EDIT_SIG=ADAR;KNOWN_RNAEDIT_DB=REDIportal", "0/1", "."),
    (700, "C", "T", "GERMLINE", "", "0/1", "."),          # germline SNV
    (800, "CA", "AC", "SOMATIC", "", "0|1", "790"),       # somatic MNV, VEP Location 1:800-801, phased
    (805, "G", "A", "GERMLINE", "", "0|1", "790"),        # germline SNV in cis with the MNV
    (806, "T", "C", "GERMLINE", "", "1|0", "790"),        # germline SNV in trans with the MNV
]


def _vep_row(uv, location, allele, consequence, protein_pos, aa, codons):
    return "\t".join([uv, location, allele, "ENSG1", "ENST1", "Transcript", consequence, "10", "10",
                      protein_pos, aa, codons, "-", "STRAND=1;SYMBOL=GENE1"]) + "\n"


def _write_inputs(tmp_path):
    vcf = tmp_path / "input.vcf"
    lines = ["##fileformat=VCFv4.2\n", HEADER]
    for pos, ref, alt, source, extra, gt, ps in RECORDS:
        lines.append(f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tSOURCE_SET={source}{extra}\tGT:AD:PS\t"
                     f"0/0:20,0:.\t{gt}:10,10:{ps}\n")
    vcf.write_text("".join(lines))
    vep_vcf = create_vep_compatible_vcf(str(vcf), None, None, str(tmp_path), "x", str(tmp_path), None,
                                        germlines=True, rna_edit=True, rnaedit_known_only=True,
                                        rnaedit_known_key="KNOWN_RNAEDIT_DB")
    ids = {}
    with open(vep_vcf.name) as fh:
        for line in fh:
            if not line.startswith("#"):
                f = line.split("\t")
                ids[int(f[1])] = f[2]
    # VEP echoes the VCF ID as Uploaded_variation; Location follows VEP's own (anchor-trimmed) convention.
    vep = tmp_path / "vep.txt"
    vep.write_text("".join([
        "## ENSEMBL VARIANT EFFECT PREDICTOR\n",
        "#Uploaded_variation\tLocation\tAllele\tGene\tFeature\tFeature_type\tConsequence\tcDNA_position\t"
        "CDS_position\tProtein_position\tAmino_acids\tCodons\tExisting_variation\tExtra\n",
        _vep_row(ids[100], "1:100-101", "GGC", "inframe_insertion", "10-11", "-/G", "-/GGC"),
        _vep_row(ids[200], "1:201", "-", "frameshift_variant", "20", "K/X", "aAa/aa"),
        _vep_row(ids[300], "1:301-303", "-", "inframe_deletion", "30", "N/-", "AAT/-"),
        _vep_row(ids[400], "1:400", "G", "missense_variant", "40", "K/R", "aAg/aGg"),
        _vep_row(ids[500], "1:501", "-", "frameshift_variant", "50", "P/X", "Ccc/cc"),
        _vep_row(ids[501], "1:501", "G", "missense_variant", "50", "P/A", "Ccc/Gcc"),
        _vep_row(ids[600], "1:600", "G", "missense_variant", "60", "K/E", "Aag/Gag"),
        _vep_row(ids[700], "1:700", "T", "missense_variant", "70", "A/V", "gCc/gTc"),
        _vep_row(ids[800], "1:800-801", "AC", "missense_variant", "80", "Q/H", "CAg/ACg"),
        _vep_row(ids[805], "1:805", "A", "missense_variant", "82", "G/D", "gGc/gAc"),
        _vep_row(ids[806], "1:806", "C", "missense_variant", "82", "V/A", "gTc/gCc"),
    ]))
    return SimpleNamespace(name=str(vep)), vep_vcf, ids


def _build(tmp_path):
    vep, vep_vcf, ids = _write_inputs(tmp_path)
    stats = VEPStrandnessStats(0, 0, 0, 0, 0)
    vep_info, _, _, _ = build_vep_info(vep, None, vep_vcf, [9, 10, 11], "TUMOR", "DNA_NORMAL", {}, False, None, stats)
    return {(r.chr, r.pos): r for r in vep_info}, ids


def test_vep_input_records_get_unique_ids(tmp_path):
    _, _, ids = _write_inputs(tmp_path)
    assert len(ids) == len(RECORDS)
    assert len(set(ids.values())) == len(ids)
    assert "." not in ids.values()


def test_germline_records_never_become_primaries(tmp_path):
    primaries, _ = _build(tmp_path)
    for location in ("100-101", "201", "301-303", "700", "805", "806"):
        assert ("1", location) not in primaries, f"germline record at 1:{location} became a primary"
    assert all(r.variant_type in ("SOMATIC", "RNA_EDIT") for r in primaries.values())


def test_non_germline_primaries_keep_their_origin(tmp_path):
    primaries, _ = _build(tmp_path)
    assert primaries[("1", "400")].variant_type == "SOMATIC"
    # The somatic 1-bp deletion shares its VEP Location (501) with the POS of a germline SNV; it must still be kept.
    assert primaries[("1", "501")].variant_type == "SOMATIC"
    assert primaries[("1", "501")].mutation_consequence == "frameshift_variant"
    assert primaries[("1", "600")].variant_type == "RNA_EDIT"
    assert primaries[("1", "600")].edit_sig == "ADAR"
    assert primaries[("1", "800-801")].variant_type == "SOMATIC"


def test_phased_context_reaches_non_snv_primaries(tmp_path):
    primaries, _ = _build(tmp_path)
    context = primaries[("1", "800-801")].nearby_germlines
    # The cis germline (same PS, same haplotype) is applied; the trans one is not.
    assert context is not None and ("1", "805") in context
    assert ("1", "806") not in context


def test_primary_origin_label_refuses_germline():
    assert primary_origin_label("SOMATIC") == "SOMATIC"
    assert primary_origin_label("UNKNOWN") == "SOMATIC"
    assert primary_origin_label("RNA_EDIT") == "RNA_EDIT"
    with pytest.raises(ValueError):
        primary_origin_label("GERMLINE")


def test_joined_germline_source_set_is_mixed_and_excluded(tmp_path):
    # bcftools merge --info-rules SOURCE_SET:join can put a germline and a somatic call in one record. Its ALT
    # alleles cannot be attributed, so it must not resolve to SOMATIC through the flags, and must be excluded.
    assert infer_source_set_from_info("SOURCE_SET=GERMLINE,SOMATIC;GERMLINE;SOMATIC") == "MIXED"
    assert infer_source_set_from_info("SOURCE_SET=SOMATIC,GERMLINE") == "MIXED"
    assert infer_source_set_from_info("SOURCE_SET=GERMLINE,RNA_EDIT;GERMLINE") == "MIXED"
    assert infer_source_set_from_info("SOURCE_SET=SOMATIC") == "SOMATIC"
    vcf = tmp_path / "mixed.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n" + HEADER +
                   "chr1\t500\t.\tCA\tC,TA\t.\tPASS\tSOURCE_SET=GERMLINE,SOMATIC;GERMLINE;SOMATIC\tGT\t0/1\t1/2\n"
                   "chr1\t600\t.\tA\tG\t.\tPASS\tSOURCE_SET=SOMATIC;SOMATIC\tGT\t0/0\t0/1\n")
    out = create_vep_compatible_vcf(str(vcf), None, None, str(tmp_path), "x", str(tmp_path), None,
                                    germlines=True, rna_edit=True)
    with open(out.name) as fh:
        kept = [line.split("\t")[1] for line in fh if not line.startswith("#")]
    assert kept == ["600"]


@pytest.mark.parametrize("record, expected", [
    (("1", "100", "A", "G"), "1_100_A/G"),                                      # SNV
    (("1", "800", "CA", "AC"), "1_800_CA/AC"),                                  # MNV
    (("1", "100", "A", "G,T"), "1_100_A/G/T"),                                  # multi-allelic SNV
    (("10", "102362050", "CT", "C"), "10_102362051_T/-"),                       # deletion: anchor dropped
    (("10", "102476042", "A", "AT"), "10_102476043_-/T"),                       # insertion: anchor dropped
    (("10", "127061929", "ATTTT", "A,ATTTTTT"), "10_127061930_TTTT/-/TTTTTT"),  # multi-allelic indel, shared base
    (("10", "22539912", "TGA", "*,T"), "10_22539913_GA/*/-"),                   # '*' allele is not trimmed
    (("4", "3074945", "A", "G,ACCGCCGCCG"), "4_3074945_A/G/ACCGCCGCCG"),        # no shared first base: untrimmed
    (("1", "100", "AT", "G"), "1_100_AT/G"),                                    # complex indel: untrimmed
    (("1", "100", "A", "<DEL>"), None),                                         # symbolic: VEP names SVs differently
])
def test_vep_default_uploaded_variation_matches_vep(record, expected):
    # Expected names follow ensembl-vep release 95 (Parser/VCF.pm, Parser.pm validate_vf), as seen in pre-ID-join
    # MuPeXI2 *_vep.vep files.
    assert vep_default_uploaded_variation(*record) == expected


def test_kept_vep_file_has_vep_default_names(tmp_path):
    vep, vep_vcf, ids = _write_inputs(tmp_path)
    keep_vep_file(True, vep.name, vep_vcf, str(tmp_path), "P", str(tmp_path))
    rows = [line.rstrip("\n").split("\t") for line in open(tmp_path / "P_vep.vep") if not line.startswith("#")]
    names = {r[0] for r in rows}
    assert "1_101_-/GGC" in names and "1_201_A/-" in names and "1_501_C/-" in names and "1_400_A/G" in names
    assert not any("_mpx" in n for n in names)
    by_name = {r[0]: r for r in rows}
    assert by_name["1_101_-/GGC"][13].endswith("MUPEXI_RECORD_ID={}".format(ids[100]))
    # The ID-keyed file used internally is untouched.
    assert {line.split("\t")[0] for line in open(vep.name) if not line.startswith("#")} == set(ids.values())
