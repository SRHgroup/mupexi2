"""Context variants (germline, and somatic / RNA-edit in superpeptide mode) applied to a primary's peptide.

A context variant never becomes a primary; it only changes the peptide of a somatic or RNA-edit primary that is
within k-mer distance on the same phased copy. These tests cover how such a context is resolved and applied:

* contexts are kept per transcript, because protein positions mean nothing outside the transcript they were
  annotated on, and are only applied to primaries of that same transcript;
* a compound consequence (``missense_variant,splice_region_variant``) is context like any missense row, as the
  primary loop also reads only the first consequence;
* germline inframe insertions / deletions are applied, with every other position shifted accordingly;
* a context never replaces the residue the primary mutation changes.
"""
from collections import defaultdict
from types import SimpleNamespace

from mupexi2.core import (
    build_vep_info,
    chopchop,
    create_vep_compatible_vcf,
    missense_variant_peptide,
    parse_context_protein_change,
    peptide_mutation_position_annotation,
    peptide_selection,
)
from mupexi2.models import ContextMutation, PeptideSequenceInfo, VariantRecord
from mupexi2.vep_strandness_control import VEPStrandnessStats

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDNA_NORMAL\tTUMOR\n"

PROTEIN = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"  # 40 residues
GENE = "ENSG1"
TRANSCRIPT = "ENST1"
PROTEOME = {GENE: {TRANSCRIPT: PROTEIN}}
PEPTIDE_LENGTH = 9
PRIMARY_PROT_POS = 20  # PROTEIN[19] == 'Y'


def make_context(protein_pos, aa_change, source="GERMLINE", consequence="missense_variant",
                 ref_start=None, ref_end=None, alt_aa=None, trans_id=TRANSCRIPT):
    return ContextMutation(
        consequence=consequence,
        protein_pos=str(protein_pos),
        aa_change=aa_change,
        source=source,
        mutation_id="1_{}_{}".format(protein_pos, aa_change),
        t_depth="NA",
        t_alt_count="NA",
        tumor_vaf="NA",
        phase_state=None,
        trans_id=trans_id,
        ref_start=ref_start,
        ref_end=ref_end,
        alt_aa=alt_aa,
    )


def make_primary(nearby_germlines, prot_pos_to=None, aa_mut="K"):
    return VariantRecord(
        gene_id=GENE, trans_id=TRANSCRIPT, mutation_consequence="missense_variant", chr="1", pos="1000",
        cdna_pos="60", prot_pos=PRIMARY_PROT_POS, prot_pos_to=prot_pos_to,
        aa_normal=PROTEIN[PRIMARY_PROT_POS - 1], aa_mut=aa_mut, codon_normal="tAc", codon_mut="aAc",
        alt_allele="A", symbol="GENE1", variant_type="SOMATIC", edit_sig="NA",
        nearby_germlines=nearby_germlines,
    )


def build_peptide(nearby_germlines, prot_pos_to=None, aa_mut="K"):
    return missense_variant_peptide(PROTEOME, make_primary(nearby_germlines, prot_pos_to, aa_mut),
                                    PEPTIDE_LENGTH, PeptideSequenceInfo)


# The long-peptide window of the primary: residues 12..28 of PROTEIN, primary at window position 9.
WINDOW = PROTEIN[PRIMARY_PROT_POS - PEPTIDE_LENGTH:PRIMARY_PROT_POS + PEPTIDE_LENGTH - 1]


def test_parse_context_protein_change_reads_vep_rows():
    assert parse_context_protein_change("40", "K/R") == (40, 40, "R")
    # A pure insertion is reported on the flanking residues and goes in before the second of them.
    assert parse_context_protein_change("10-11", "-/GG") == (11, 10, "GG")
    assert parse_context_protein_change("30-31", "NK/-") == (30, 31, "")
    assert parse_context_protein_change("30-31", "NK/Q") == (30, 31, "Q")
    # Rows whose effect on the protein cannot be read off unambiguously.
    assert parse_context_protein_change("30", "K/*") is None
    assert parse_context_protein_change("30-32", "NK/-") is None
    assert parse_context_protein_change("?-11", "-/GG") is None
    assert parse_context_protein_change("10-12", "-/GG") is None
    assert parse_context_protein_change("40", "K") is None


def test_germline_missense_context_is_applied_at_its_protein_position():
    info = build_peptide({("1", "1006"): make_context(22, "D/E", ref_start=22, ref_end=22, alt_aa="E")})
    expected = list(WINDOW)
    expected[PEPTIDE_LENGTH - 1] = "K"  # the primary
    expected[22 - (PRIMARY_PROT_POS - PEPTIDE_LENGTH) - 1] = "E"  # the germline, two residues downstream
    assert info.mutation_sequence == "".join(expected)
    assert info.relative_germline_positions == [11]
    assert info.relative_context_sources == [(11, "GERMLINE", "1_22_D/E")]
    assert info.mutation_position == PEPTIDE_LENGTH
    assert info.chop_normal_sequence == WINDOW


def test_context_never_replaces_the_primary_residue():
    # A germline SNV in the primary's own codon has the same protein position but a different genomic position,
    # so it is not caught by the genomic-position skip. Applied, it would overwrite the somatic residue and the
    # peptide would carry the germline change alone while still being reported as SOMATIC.
    info = build_peptide({("1", "1001"): make_context(PRIMARY_PROT_POS, "Y/P", ref_start=PRIMARY_PROT_POS,
                                                      ref_end=PRIMARY_PROT_POS, alt_aa="P")})
    assert info.mutation_sequence[PEPTIDE_LENGTH - 1] == "K"
    assert "P" not in info.mutation_sequence[PEPTIDE_LENGTH - 1:PEPTIDE_LENGTH]
    # Nothing was applied, so this is the plain primary peptide.
    assert info.relative_context_sources is None
    assert info.mutation_sequence == WINDOW[:PEPTIDE_LENGTH - 1] + "K" + WINDOW[PEPTIDE_LENGTH:]


def test_mnv_primary_keeps_the_germline_base_it_already_spells_out():
    # Real case (PemBOv 43-DE-B): a somatic MNV chr9:114167913 CA>TG whose second base is a phased germline
    # SNV at 114167914, both annotated at protein position 67. The germline is a different genomic position,
    # so the genomic-position skip does not catch it; applied as context it replaced the somatic residue and
    # 150 rows were reported as SOMATIC while carrying only the germline change. The MNV's own ALT already
    # spells out the tumour haplotype of that codon.
    info = build_peptide({("1", "1001"): make_context(PRIMARY_PROT_POS, "Y/R", ref_start=PRIMARY_PROT_POS,
                                                      ref_end=PRIMARY_PROT_POS, alt_aa="R")})
    assert info.mutation_sequence[PEPTIDE_LENGTH - 1] == "K"
    assert info.relative_context_sources is None


def test_context_in_the_second_codon_of_an_mnv_primary_is_refused():
    # An MNV that spans two codons is reported as e.g. Protein_position 20-21: a context on residue 21 would
    # replace a residue the primary itself changes.
    info = build_peptide({("1", "1004"): make_context(PRIMARY_PROT_POS + 1, "A/P",
                                                      ref_start=PRIMARY_PROT_POS + 1,
                                                      ref_end=PRIMARY_PROT_POS + 1, alt_aa="P")},
                         prot_pos_to=str(PRIMARY_PROT_POS + 1), aa_mut="KH")
    assert info.relative_context_sources is None
    # Without the MNV range the same context is ordinary neighbouring context and is applied.
    applied = build_peptide({("1", "1004"): make_context(PRIMARY_PROT_POS + 1, "A/P",
                                                         ref_start=PRIMARY_PROT_POS + 1,
                                                         ref_end=PRIMARY_PROT_POS + 1, alt_aa="P")})
    assert applied.relative_context_sources == [(PEPTIDE_LENGTH + 1, "GERMLINE", "1_21_A/P")]


def test_multi_residue_context_covering_the_primary_is_refused():
    # An inframe deletion of residues 19-21 would take the primary residue away with it.
    info = build_peptide({("1", "1002"): make_context(19, "VYA/-", consequence="inframe_deletion",
                                                      ref_start=19, ref_end=21, alt_aa="")})
    assert info.relative_context_sources is None
    assert info.mutation_sequence == WINDOW[:PEPTIDE_LENGTH - 1] + "K" + WINDOW[PEPTIDE_LENGTH:]


def test_germline_inframe_insertion_context_shifts_the_primary():
    # Insert GG between residues 17 and 18, i.e. two residues before the primary at 20.
    info = build_peptide({("1", "995"): make_context(18, "-/GG", consequence="inframe_insertion",
                                                     ref_start=18, ref_end=17, alt_aa="GG")})
    insertion_index = 18 - (PRIMARY_PROT_POS - PEPTIDE_LENGTH) - 1  # 0-based window index 6
    expected = WINDOW[:insertion_index] + "GG" + WINDOW[insertion_index:]
    assert info.chop_normal_sequence == expected
    assert len(info.mutation_sequence) == len(WINDOW) + 2
    # The primary moved by the two inserted residues and is still the only difference from the normal sequence.
    assert info.mutation_position == PEPTIDE_LENGTH + 2
    assert info.mutation_sequence[info.mutation_position - 1] == "K"
    assert info.mutation_sequence == expected[:info.mutation_position - 1] + "K" + expected[info.mutation_position:]
    assert info.relative_germline_positions == [insertion_index + 1]


def test_germline_inframe_deletion_context_shifts_the_primary():
    # Delete residues 15-16, upstream of the primary at 20.
    info = build_peptide({("1", "990"): make_context(15, "RS/-", consequence="inframe_deletion",
                                                     ref_start=15, ref_end=16, alt_aa="")})
    deletion_index = 15 - (PRIMARY_PROT_POS - PEPTIDE_LENGTH) - 1  # 0-based window index 3
    expected = WINDOW[:deletion_index] + WINDOW[deletion_index + 2:]
    assert info.chop_normal_sequence == expected
    assert info.mutation_position == PEPTIDE_LENGTH - 2
    assert info.mutation_sequence == expected[:info.mutation_position - 1] + "K" + expected[info.mutation_position:]


def test_inframe_indel_context_keeps_peptides_paired_and_drops_self_peptides():
    # An insertion downstream of the primary lengthens the long peptide past it. The peptides that no longer
    # cover the primary carry germline residues only and must not be reported.
    info = build_peptide({("1", "1010"): make_context(24, "-/GG", consequence="inframe_insertion",
                                                      ref_start=24, ref_end=23, alt_aa="GG")})
    normpeps = chopchop(info.chop_normal_sequence, PEPTIDE_LENGTH)
    mutpeps = chopchop(info.mutation_sequence, PEPTIDE_LENGTH)
    assert len(normpeps) == len(mutpeps)  # the normal sequence carries the germline insertion too
    positions = peptide_mutation_position_annotation(mutpeps, info.mutation_position, PEPTIDE_LENGTH)
    counters = {'mutation_peptide_count': 0, 'mutation_normal_match_count': 0, 'peptide_removal_count': 0}
    peptide_info, counters = peptide_selection(normpeps, mutpeps, positions, counters, info, defaultdict(dict),
                                               make_primary(None), PEPTIDE_LENGTH, set())
    assert counters['peptide_removal_count'] == 2  # the two peptides past the primary
    assert counters['mutation_peptide_count'] == PEPTIDE_LENGTH
    for mutpep, normal_map in peptide_info.items():
        for normpep, entry in normal_map.items():
            assert mutpep != normpep, "a peptide without the primary mutation was reported"
            assert "K" in mutpep
            has_germline, germline_positions = entry[4], entry[5]
            if has_germline == 'Yes':
                for position in germline_positions:
                    assert 1 <= position <= PEPTIDE_LENGTH


def test_superpeptide_indel_context_is_not_applied():
    # Length-changing context from a somatic record is not implemented: its residues belong to no normal
    # peptide, so there would be nothing to pair the mutant peptide with.
    info = build_peptide({("1", "995"): make_context(18, "-/GG", source="SOMATIC",
                                                     consequence="inframe_insertion",
                                                     ref_start=18, ref_end=17, alt_aa="GG")})
    assert info.relative_context_sources is None
    assert len(info.mutation_sequence) == len(WINDOW)


def test_context_outside_the_long_peptide_window_is_dropped():
    # The window ends at residue 28; a context at 30 cannot be placed in it.
    info = build_peptide({("1", "1030"): make_context(30, "L/P", ref_start=30, ref_end=30, alt_aa="P")})
    assert info.relative_context_sources is None


# --------------------------------------------------------------------------------------------------------
# build_vep_info: which context rows are registered, and which primaries they reach
# --------------------------------------------------------------------------------------------------------

def _vep_row(uv, location, allele, transcript, consequence, protein_pos, aa, codons="Aaa/Gaa"):
    return "\t".join([uv, location, allele, GENE, transcript, "Transcript", consequence, "10", "10",
                      protein_pos, aa, codons, "-", "STRAND=1;SYMBOL=GENE1"]) + "\n"


def _inputs(tmp_path, records, rows):
    vcf = tmp_path / "input.vcf"
    lines = ["##fileformat=VCFv4.2\n", HEADER]
    for pos, ref, alt, source, gt in records:
        lines.append(f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tSOURCE_SET={source}\tGT:AD:PS\t"
                     f"0/0:20,0:.\t{gt}:10,10:.\n")
    vcf.write_text("".join(lines))
    vep_vcf = create_vep_compatible_vcf(str(vcf), None, None, str(tmp_path), "x", str(tmp_path), None,
                                        germlines=True, rna_edit=True, rnaedit_known_only=False)
    ids = {}
    with open(vep_vcf.name) as fh:
        for line in fh:
            if not line.startswith("#"):
                fields = line.split("\t")
                ids[int(fields[1])] = fields[2]
    vep = tmp_path / "vep.txt"
    vep.write_text("".join([
        "## ENSEMBL VARIANT EFFECT PREDICTOR\n",
        "#Uploaded_variation\tLocation\tAllele\tGene\tFeature\tFeature_type\tConsequence\tcDNA_position\t"
        "CDS_position\tProtein_position\tAmino_acids\tCodons\tExisting_variation\tExtra\n",
    ] + [row(ids) for row in rows]))
    stats = VEPStrandnessStats(0, 0, 0, 0, 0)
    vep_info, _, _, _ = build_vep_info(SimpleNamespace(name=str(vep)), None, vep_vcf, [PEPTIDE_LENGTH],
                                       "TUMOR", "DNA_NORMAL", {}, False, None, stats)
    return {record.trans_id: record for record in vep_info}


def test_context_is_kept_per_transcript(tmp_path):
    # The same two variants on two transcripts of one gene, at different protein positions. A context may only
    # be applied in the numbering of the transcript it was annotated on.
    records = [(400, "A", "G", "SOMATIC", "0/1"), (405, "C", "T", "GERMLINE", "1/1"),
               (410, "G", "A", "GERMLINE", "1/1")]
    rows = [
        lambda ids: _vep_row(ids[400], "1:400", "G", "ENST1", "missense_variant", "40", "K/E"),
        lambda ids: _vep_row(ids[400], "1:400", "G", "ENST2", "missense_variant", "140", "K/E"),
        lambda ids: _vep_row(ids[405], "1:405", "T", "ENST1", "missense_variant", "42", "G/D"),
        lambda ids: _vep_row(ids[405], "1:405", "T", "ENST2", "missense_variant", "142", "G/D"),
        # Annotated on ENST2 only: it must not reach the ENST1 primary.
        lambda ids: _vep_row(ids[410], "1:410", "A", "ENST2", "missense_variant", "144", "V/I"),
    ]
    primaries = _inputs(tmp_path, records, rows)
    enst1_context = primaries["ENST1"].nearby_germlines
    enst2_context = primaries["ENST2"].nearby_germlines
    assert enst1_context[("1", "405")].protein_pos == "42"
    assert enst1_context[("1", "405")].trans_id == "ENST1"
    assert ("1", "410") not in enst1_context
    assert enst2_context[("1", "405")].protein_pos == "142"
    assert enst2_context[("1", "410")].protein_pos == "144"


def test_compound_consequence_rows_are_registered_as_context(tmp_path):
    # The primary loop reads line[6].split(',')[0], so context registration has to do the same.
    records = [(400, "A", "G", "SOMATIC", "0/1"), (405, "C", "T", "GERMLINE", "1/1"),
               (415, "T", "C", "GERMLINE", "1/1")]
    rows = [
        lambda ids: _vep_row(ids[400], "1:400", "G", "ENST1", "missense_variant", "40", "K/E"),
        lambda ids: _vep_row(ids[405], "1:405", "T", "ENST1", "missense_variant,splice_region_variant",
                             "42", "G/D"),
        lambda ids: _vep_row(ids[415], "1:415", "C", "ENST1", "inframe_insertion", "44-45", "-/GG"),
    ]
    primaries = _inputs(tmp_path, records, rows)
    context = primaries["ENST1"].nearby_germlines
    assert ("1", "405") in context, "compound-consequence missense row was not registered as context"
    assert context[("1", "405")].consequence == "missense_variant"
    insertion = context[("1", "415")]
    assert (insertion.ref_start, insertion.ref_end, insertion.alt_aa) == (45, 44, "GG")


def test_germline_context_rows_still_never_become_primaries(tmp_path):
    records = [(400, "A", "G", "SOMATIC", "0/1"), (415, "T", "C", "GERMLINE", "1/1")]
    rows = [
        lambda ids: _vep_row(ids[400], "1:400", "G", "ENST1", "missense_variant", "40", "K/E"),
        lambda ids: _vep_row(ids[415], "1:415", "C", "ENST1", "inframe_insertion", "44-45", "-/GG"),
    ]
    primaries = _inputs(tmp_path, records, rows)
    assert set(primaries) == {"ENST1"}
    assert primaries["ENST1"].variant_type == "SOMATIC"
    assert primaries["ENST1"].pos == "400"
