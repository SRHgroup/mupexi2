from dataclasses import dataclass, field


@dataclass(frozen=True)
class RunConfig:
    vcf_file: str
    fusion_file: str
    splicing_file: str
    peptide_length: str
    output: str
    logfile: str
    HLA_alleles: str
    config: str
    expression_file: str
    fasta_file_name: str
    webserver: str
    outdir: str
    keep_temp: str
    prefix: str
    print_mismatch: str
    liftover: str
    expression_type: str
    num_mismatches: str
    assembly: str
    fork: str
    species: str
    netmhc_anal: str
    vcf_type: str
    germlines: bool
    rna_edit: bool
    tumor_sample: str
    normal_sample: str
    rnaedit_known_only: bool
    rnaedit_known_key: str
    phasing_mode: str
    superpeptides: bool
    parallel_k: bool
    context_rna_min_depth: int
    context_rna_min_alt_count: int
    context_rna_min_vaf: float
    context_somatic_min_depth: int
    context_somatic_min_alt_count: int
    context_somatic_min_vaf: float
    fusion_confidence: str = 'high'
    fusion_min_split_reads: int = 0
    fusion_min_discordant_mates: int = 0
    arriba_version: str = 'not specified'


@dataclass(frozen=True)
class ContextMutation:
    consequence: str
    protein_pos: str
    aa_change: str
    source: str
    mutation_id: str
    t_depth: object
    t_alt_count: object
    tumor_vaf: object
    # Tumor GT/PS state of this context record's own VCF record (vcf.parse_genotype_state); decides whether it is
    # on the same phased copy as the primary.
    phase_state: object = field(default=None, compare=False)
    # VEP Feature (transcript) the protein coordinates below belong to. Protein positions are transcript specific,
    # so a context may only be applied to a primary annotated on this same transcript.
    trans_id: str = None
    # Residues this context replaces, 1-based and inclusive, in trans_id's protein. A pure insertion has an empty
    # range (ref_end == ref_start - 1): alt_aa goes in before ref_start.
    ref_start: object = None
    ref_end: object = None
    # Residues put in their place ('' for a pure deletion).
    alt_aa: str = None


@dataclass(frozen=True)
class VariantRecord:
    gene_id: str
    trans_id: str
    mutation_consequence: str
    chr: str
    pos: str
    cdna_pos: str
    prot_pos: int
    prot_pos_to: str
    aa_normal: str
    aa_mut: str
    codon_normal: str
    codon_mut: str
    alt_allele: str
    symbol: str
    variant_type: str
    edit_sig: str
    nearby_germlines: dict


@dataclass(frozen=True)
class PeptideSequenceInfo:
    chop_normal_sequence: str
    mutation_sequence: str
    normal_sequence: str
    mutation_position: object
    consequence: str
    relative_germline_positions: object
    relative_context_sources: object


@dataclass(frozen=True)
class PepMatchInfo:
    normal_peptide: str
    mismatch: int
    mismatch_peptide: str
