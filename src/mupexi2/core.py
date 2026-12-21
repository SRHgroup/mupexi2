#!/usr/bin/env python3

"""
MuPeXI - Mutant peptide extractor and Informer
Date: 2026-02-01
By: Grigorii Nos, Enrique Matrinez
MuPeXI.py extracts user defined peptides lengths around missense variant mutations, indels and frameshifts.
Information from each mutation is annotated together with the mutant and normal peptides in the file output.
"""

# Import modules
from __future__ import absolute_import
from __future__ import print_function
from collections import defaultdict, namedtuple
from datetime import datetime
from six.moves import map
from six.moves import range

from Bio.Seq import Seq
from Bio import BiopythonWarning
from six.moves.configparser import ConfigParser
from tempfile import NamedTemporaryFile
import psutil
import sys, re, getopt, itertools, warnings, string, subprocess, os, os.path, math, tempfile, shutil, numpy, pandas
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
import six
from six.moves import zip
import warnings
from .models import RunConfig, ContextMutation, VariantRecord, PeptideSequenceInfo, PepMatchInfo
from .io_utils import open_text_maybe_gzip as _open_text_maybe_gzip
from .vep_strandness_control import VEPStrandnessStats, filter_vep_file_by_rna_edit_strandness
from . import vcf as vcf_utils


def main(args):
    start_time = datetime.now()

    # State input in variables
    input_ = read_options(args)
    version = '2.0.0'

    # Redirect std error when run on webserver
    webserver_err_redirection(input_.webserver)

    # Check input file paths
    species = define_species(input_.species)
    peptide_length = extract_peptide_length(input_.peptide_length)

    paths = check_input_paths(input_, peptide_length, species)
    tmp_dir = create_tmp_dir()
    www_tmp_dir = create_webserver_tmp_dir(input_.webserver)

    # Read in data
    print_ifnot_webserver('\nReading in data', input_.webserver)
    expression = build_expression(input_.expression_file, input_.webserver, input_.expression_type, species)
    proteome_reference, sequence_count = build_proteome_reference(paths.proteome_ref_file, input_.webserver, species)
    genome_reference = build_genome_reference(paths.genome_ref_file, input_.webserver, species)
    cancer_genes = build_cancer_genes(paths.cosmic_file, input_.webserver)

    # Extract reference peptides
    reference_peptides, reference_peptide_counters, \
    reference_peptide_file_names = reference_peptide_extraction(proteome_reference, peptide_length, tmp_dir,
                                                                input_.webserver, input_.keep_temp, input_.prefix,
                                                                input_.outdir, input_.config)

    """
    VEP: Ensembls Variant effect predictor 
    Detecting vcf file input, extracting allele frequencies and running VEP
    """
    start_time_vep = datetime.now()

    if input_.vcf_file is not None:

        print_ifnot_webserver('\nVEP: Starting process for running the Ensembl Variant Effect Predictor',
                              input_.webserver)

        variant_caller = detect_variant_caller(input_.vcf_file, input_.webserver)
        vcf_file = liftover_hg19(input_.liftover, input_.webserver, input_.vcf_file, input_.keep_temp, input_.outdir,
                                 input_.prefix, tmp_dir, input_.config)
        if (input_.germlines or input_.rna_edit) and not vcf_has_sourceset(vcf_file, input_.liftover):
            sys.exit('ERROR: SOURCE_SET is required when --germlines=true or --rna-edit=true')
        phasing_stats = check_phasing_requirements(vcf_file, input_.liftover, input_.webserver, input_.germlines,
                                                   input_.rna_edit, input_.tumor_sample, input_.normal_sample,
                                                   input_.phasing_mode)
        vcf_sorted_file = create_vep_compatible_vcf(vcf_file, input_.webserver, input_.keep_temp, input_.outdir,
                                                    input_.prefix, tmp_dir, input_.liftover, input_.germlines,
                                                    input_.rna_edit, input_.rnaedit_known_only,
                                                    input_.rnaedit_known_key)

        snv_qc = extract_snv_qc(vcf_sorted_file, input_.webserver, variant_caller, input_.tumor_sample,
                                input_.normal_sample)
        raw_vep_file = run_vep(vcf_sorted_file, input_.webserver, tmp_dir, paths.vep_path, paths.vep_dir,
                               input_.keep_temp, input_.prefix, input_.outdir, input_.assembly, input_.fork, species)
        vep_file, vep_strandness_stats = apply_vep_strandness_control(
            raw_vep_file=raw_vep_file,
            vep_compatible_vcf=vcf_sorted_file,
            tmp_dir=tmp_dir,
            webserver=input_.webserver,
            keep_tmp=input_.keep_temp,
            file_prefix=input_.prefix,
            outdir=input_.outdir,
            rna_edit_enabled=input_.rna_edit
        )
        context_qc_thresholds = {
            'RNA_EDIT': {
                'min_depth': input_.context_rna_min_depth,
                'min_alt_count': input_.context_rna_min_alt_count,
                'min_vaf': input_.context_rna_min_vaf
            },
            'SOMATIC': {
                'min_depth': input_.context_somatic_min_depth,
                'min_alt_count': input_.context_somatic_min_alt_count,
                'min_vaf': input_.context_somatic_min_vaf
            }
        }

        vep_info, vep_counters, transcript_info, protein_positions = build_vep_info(
            vep_file, input_.webserver, vcf_sorted_file, peptide_length, input_.tumor_sample, input_.normal_sample,
            phasing_stats, input_.superpeptides, context_qc_thresholds, vep_strandness_stats)

        end_time_vep = datetime.now()

        """
        MuPeX: Mutant peptide extraction
        Extracting user defined peptides lengths around missense variant mutations, indels and frameshifts
        """
        start_time_mupex = datetime.now()
        print_ifnot_webserver('\nMuPeX: Starting mutant peptide extraction for SNV mutations', input_.webserver)

        # extract mutant peptides
        peptide_info, peptide_counters, fasta_printout, \
        pepmatch_file_names = peptide_extraction(peptide_length, vep_info, proteome_reference, genome_reference,
                                                 reference_peptides, reference_peptide_file_names,
                                                 input_.fasta_file_name,
                                                 paths.peptide_match, tmp_dir, input_.webserver, input_.print_mismatch,
                                                 input_.keep_temp, input_.prefix, input_.outdir, input_.num_mismatches,
                                                 input_.superpeptides, input_.parallel_k)

        """
        MuPeI: Mutant peptide Informer 
        Information from each mutation is annotated together with the mutant and normal peptides in the file output
        """
        start_time_mupei = datetime.now()
        print_ifnot_webserver('\nMuPeI: Starting mutant peptide informer', input_.webserver)

        # run netMHCpan
        unique_mutant_peptide_count, peptide_file = write_peptide_file(peptide_info, tmp_dir, input_.webserver,
                                                                       input_.keep_temp, input_.prefix, input_.outdir)
        netMHCpan_runtime, unique_alleles, \
        netMHC_EL_file, netMHC_BA_file = run_netMHCpan(input_.HLA_alleles, paths.netMHC, peptide_file, tmp_dir,
                                                       input_.webserver, input_.keep_temp, input_.prefix,
                                                       input_.outdir, input_.netmhc_anal)
        net_mhc_BA = build_netMHC(netMHC_BA_file, input_.webserver, 'YES') if not netMHC_BA_file is None else None
        net_mhc_EL = build_netMHC(netMHC_EL_file, input_.webserver, 'NO')

        # write files
        output_file = write_output_file(peptide_info=peptide_info, expression=expression, net_mhc_BA=net_mhc_BA,
                                        net_mhc_EL=net_mhc_EL, unique_alleles=unique_alleles, cancer_genes=cancer_genes,
                                        tmp_dir=tmp_dir, webserver=input_.webserver,
                                        print_mismatch=input_.print_mismatch,
                                        snv_qc=snv_qc, expression_file_type=input_.expression_type,
                                        transcript_info=transcript_info, reference_peptides=reference_peptides,
                                        proteome_reference=proteome_reference, protein_positions=protein_positions,
                                        version=version, mode='SNV')

        if 'fus_fasta_printout' not in locals(): fus_fasta_printout = {}

        # print fasta file
    if input_.fusion_file is not None or input_.splicing_file is not None:

        print_ifnot_webserver('\nMuPeX: Starting mutant peptide extraction for junction mutations', input_.webserver)
        warn_on_loosened_fusion_confidence(input_.fusion_confidence, input_.webserver)

        fus_info = []
        fus_transcript_info = defaultdict(dict)
        fus_counter = {}

        def extend_fusion_inputs(path, event_source):
            if path is None:
                return
            input_info, input_transcript_info, input_counter = build_fusion_info(
                fusion_file=path,
                webserver=input_.webserver,
                confidence_tier=input_.fusion_confidence,
                min_split_reads=input_.fusion_min_split_reads,
                min_discordant_mates=input_.fusion_min_discordant_mates,
                event_source=event_source
            )
            fus_info.extend(input_info)
            for event_id, gene_map in input_transcript_info.items():
                for gene_id, transcripts in gene_map.items():
                    fus_transcript_info[event_id].setdefault(gene_id, []).extend(transcripts)
            for frame, count in input_counter.items():
                fus_counter['{}_{}'.format(event_source, frame)] = (
                    fus_counter.get('{}_{}'.format(event_source, frame), 0) + count
                )

        extend_fusion_inputs(input_.fusion_file, 'fusion')
        extend_fusion_inputs(input_.splicing_file, 'splicing')

        fus_peptide_info, fus_peptide_counters, fus_fasta_printout, fus_pepmatch = fusion_peptide_extraction(
            peptide_lengths=peptide_length, fus_info=fus_info,
            reference_peptide_file_names=reference_peptide_file_names,
            fasta_file_name=f'{input_.fasta_file_name}_fus_peptides',
            tmp_dir=tmp_dir, keep_tmp=True, file_prefix=input_.prefix,
            webserver=input_.webserver, num_mismatches=input_.num_mismatches,
            peptide_match=paths.peptide_match, print_mismatch=input_.print_mismatch,
            outdir=input_.outdir)

        # peptide_info.update(fus_peptide_info)

        unique_fus_mutant_peptide_count, fus_peptide_file = write_peptide_file(peptide_info=fus_peptide_info,
                                                                               tmp_dir=tmp_dir,
                                                                               webserver=input_.webserver,
                                                                               keep_tmp=input_.keep_temp,
                                                                               file_prefix='{}_fusions'.format(
                                                                                   input_.prefix), outdir=input_.outdir)

        fus_netMHCpan_runtime, unique_alleles, \
        fus_netMHC_EL_file, fus_netMHC_BA_file = run_netMHCpan(HLA_alleles=input_.HLA_alleles,
                                                               netMHCpan_path=paths.netMHC,
                                                               peptide_file=fus_peptide_file, tmp_dir=tmp_dir,
                                                               webserver=input_.webserver,
                                                               keep_tmp=input_.keep_temp,
                                                               file_prefix='{}_fusions'.format(input_.prefix),
                                                               outdir=input_.outdir, netmhc_anal=input_.netmhc_anal)

        fus_net_mhc_BA = build_netMHC(fus_netMHC_BA_file, input_.webserver,
                                      'YES') if not fus_netMHC_BA_file is None else None
        fus_net_mhc_EL = build_netMHC(fus_netMHC_EL_file, input_.webserver, 'NO')

        fus_output_file = write_output_file(peptide_info=fus_peptide_info, expression=expression,
                                            net_mhc_BA=fus_net_mhc_BA,
                                            net_mhc_EL=fus_net_mhc_EL, unique_alleles=unique_alleles,
                                            cancer_genes=cancer_genes,
                                            tmp_dir=tmp_dir, webserver=input_.webserver, print_mismatch=None,
                                            snv_qc=None,
                                            expression_file_type=input_.expression_type,
                                            transcript_info=fus_transcript_info,
                                            reference_peptides=None, proteome_reference=None, protein_positions=None,
                                            version=version, mode='FUS',
                                            extra_header_lines=fusion_header_lines(input_))

        if 'fasta_printout' not in locals(): fasta_printout = {}

    fasta_printout.update(fus_fasta_printout)

    fasta_file = write_fasta(tmp_dir, fasta_printout, input_.webserver)

    end_time_mupex = datetime.now()

    try:
        log_file = write_log_file(sys.argv, peptide_length, sequence_count, reference_peptide_counters, vep_counters,
                                  # gotta make this possible for fusion onlys
                                  peptide_counters, start_time_mupex, start_time_mupei, start_time, end_time_mupex,
                                  input_.HLA_alleles, netMHCpan_runtime, unique_mutant_peptide_count,
                                  unique_alleles, tmp_dir, input_.webserver, version)
    except:
        log_file = None

    junction_output_name = junction_output_filename(input_.prefix, input_.fusion_file, input_.splicing_file)
    output_files = {None if input_.vcf_file is None else output_file: '{}_snv.mupexi'.format(input_.prefix),
                    None if (input_.fusion_file is None and input_.splicing_file is None) else fus_output_file:
                        junction_output_name}

    move_output_files(outdir=input_.outdir, log_file=log_file, logfile_name=input_.logfile,
                      fasta_file=fasta_file, fasta_file_name=input_.fasta_file_name, output_files=output_files,
                      webserver=input_.webserver, www_tmp_dir=www_tmp_dir)

    write_run_report(
        input_=input_,
        version=version,
        start_time=start_time,
        end_time=end_time_mupex,
        phasing_stats=locals().get('phasing_stats', {}),
        vep_counters=locals().get('vep_counters', None),
        peptide_counters=locals().get('peptide_counters', None),
        fus_counter=locals().get('fus_counter', None)
    )

    # clean up
    clean_up(tmp_dir)

    webserver_print_output(input_.webserver, www_tmp_dir, input_.output, input_.logfile, input_.fasta_file_name)


"""
CHECK FILE PATHS
"""


def read_dataset(file, sep='\t', header=0, index_col=0, comment=None):
    """
    See pandas.read_csv documentation - this is just a wrapper
    :param file:
    :param sep:
    :param header:
    :param index_col:
    :param comment:
    :return:
    """
    return pandas.read_csv(file, sep=sep, header=header, index_col=index_col,
                           na_values=['Na', 'NA', 'NAN', '.'], comment=comment)


def check_input_paths(input_, peptide_lengths, species):
    file_names = defaultdict(dict)  # empty dictionary
    category_list, id_list = create_lits_for_path_checkup(peptide_lengths)

    # parse files stated in config file
    for category, ID in zip(category_list, id_list):
        file_path = config_parse(input_.config, category, ID)
        check_path(file_path)
        file_names[ID] = file_path

    # Exit program if genome or proteome reference is not stated
    if file_names['cDNA'] is None:
        usage()
        sys.exit('cDNA reference file is missing!')
    if file_names['pep'] is None:
        usage()
        sys.exit('Proteome reference file is missing!')

    if input_.expression_file is not None:
        check_path(input_.expression_file)
        check_file_size(input_.webserver, input_.expression_file, 'expression file')

    if input_.vcf_file is not None:  # gotta create check_fusion_file too
        check_vcf_file(input_.vcf_file, input_.liftover, species, input_.webserver)
    if input_.fusion_file is not None:
        check_path(input_.fusion_file)
    if input_.splicing_file is not None:
        check_path(input_.splicing_file)

    check_netMHC_path(file_names['MHC'])
    check_path(input_.outdir)

    # Create and fill named tuple
    Paths = namedtuple('files', ['gene_symbol_file', 'cosmic_file', 'genome_ref_file', 'proteome_ref_file',
                                 'netMHC', 'peptide_match', 'vep_path', 'vep_dir'])
    paths = Paths(file_names['symbol'], file_names['cosmic'], file_names['cDNA'], file_names['pep'],
                  file_names['MHC'], file_names['PM'], file_names['VEP'], file_names['VEPdir'])

    return paths


def create_lits_for_path_checkup(peptide_lengths):
    for length in peptide_lengths:
        category_list = ['netMHC', 'PeptideMatch', 'EnsemblVEP', 'EnsemblVEP', 'References', 'References', 'References']
        id_list = ['MHC', 'PM', 'VEP', 'VEPdir', 'cosmic', 'cDNA', 'pep']
        category_list.append('References')
        id_list.append('pep' + str(length))
    return category_list, id_list


def config_parse(config_file, category, ID):
    # check if config.ini file exists
    if not os.path.exists(config_file):
        usage()
        sys.exit(
            'ERROR: Path to OR config.ini does not exist!\nERROR: Use -c option to specify path/to/config.ini file\n')

    # parse config file
    config = ConfigParser()
    config.read(config_file)
    path = os.path.expandvars(config.get(category, ID)) if config.has_option(category, ID) else None

    return path


def check_path(path):
    if path is not None:
        if not os.path.exists(path):
            usage()
            sys.exit('ERROR: {} path or file does not exist\n'.format(path))


def open_text_maybe_gzip(path):
    return _open_text_maybe_gzip(path)


def check_vcf_file(vcf_file, liftover, species, webserver):
    check_path(vcf_file)

    # Exit program if file size are exceeded
    check_file_size(webserver, vcf_file, 'VCF file')

    with open_text_maybe_gzip(vcf_file) as f:
        first_line = f.readline()
        if not first_line.startswith('##fileformat=VCF'):
            usage()
            sys.exit('ERROR: {} file is not a VCF file\n'.format(vcf_file))
        for line in f.readlines():
            if not webserver is None:
                if species == 'human':
                    if '##reference' in line:
                        if 'GRCh37' in line or 'hg19' in line or 'HG19' in line:
                            if liftover is None and species.assembly == "GRCh38":
                                usage()
                                sys.exit(
                                    'ERROR: The VCF file is aligned to HG19 / GRCh37\nINFO: {}\nINFO: Please run NGS '
                                    'analysis aligning to GRCh38, use the hg19 liftover option (-g/--hg19), or the '
                                    'GRCh37 prediction option (-a/ --assembly GRCh37)\n'.format(line.strip()))
                            else:
                                continue
            if '#CHROM' in line:
                break
            elif not line.startswith('##'):
                usage()
                sys.exit('ERROR: {} file is not a VCF file, #CHROM header is missing\n'.format(vcf_file))


def check_netMHC_path(netMHC_path):
    if 'netH2pan' in netMHC_path:
        print('\tMouse specific MHC binding predictor netH2pan used')
    elif 'netMHCpan' in netMHC_path:
        if not '4.0' in netMHC_path:
            usage()
            sys.exit(
                'ERROR:\tnetMHCpan version 4.0 not stated in path {}\n\tOnly this version is supported'.format(
                    netMHC_path))
    else:
        usage()
        sys.exit(
            'ERROR:\tnetMHCpan / netH2pan not stated in path {} \n\t\tCheck the correct path to the netXpan binding '
            'predictor is annotated in the config.ini'.format(netMHC_path))


def check_file_size(webserver, input_file_path, file_tag):
    if webserver is not None:
        if os.path.getsize(input_file_path) > 20000000:
            sys.exit('STOP: The input {} size exceeds the limit of 20M\n\tPlease check your file\n\t'
                     'If correct use the command-line tool instead or contact us: '
                     'ambj@cbs.dtu.dk or eklund@cbs.dtu.dk'.format(file_tag))


def create_tmp_dir():
    tmp_dir = tempfile.mkdtemp(prefix='MuPeXI_')
    os.system('chmod -R a+rwx {}'.format(tmp_dir))
    return tmp_dir


def print_ifnot_webserver(string, webserver):
    if webserver is None:
        print(string)


def create_webserver_tmp_dir(webserver):
    if webserver is not None:
        www_tmp_dir = tempfile.mkdtemp(prefix='MuPeXI_', dir='/usr/opt/www/pub/CBS/services/MuPeXI-1.1/tmp')
    else:
        www_tmp_dir = None
    return www_tmp_dir


def webserver_err_redirection(webserver):
    if webserver is not None:
        sys.stderr = sys.stdout


def print_mem_usage():
    # total memory usage
    process = psutil.Process(os.getpid())
    process_mb = float(process.memory_info().rss / 1000000)
    print('Total mem usage: {} MB'.format(process_mb))


"""
READ IN DATA
"""


def build_proteome_reference(proteome_ref_file, webserver, species):
    print_ifnot_webserver('\tCreating proteome reference dictionary', webserver)
    proteome_reference = defaultdict(dict)  # empty dictionary
    sequence_count = 0  # sequence count

    with open(proteome_ref_file) as f:
        for line in f.readlines():
            if line.startswith('>'):  # fasta header (>)
                # test species compatibility
                if not species.gene_id_prefix in line:
                    usage()
                    sys.exit(
                        'ERROR: species prefix {} for {} not found in proteome reference file\nINFO: '
                        'use --species option if another species than {} is used'.format(
                            species.gene_id_prefix, species.species, species.species))
                # Save gene and transcript Ensembl ID (re = regular expression)
                geneID = re.search(r'gene:({}\d+)'.format(species.gene_id_prefix), line).group(1).strip()
                transID = re.search(r'transcript:({}\d+)'.format(species.trans_id_prefix), line).group(1).strip()
                # Insert gene and transcript ID in directory, assign empty value
                proteome_reference[geneID][transID] = ""
                sequence_count += 1
            else:
                # Assign amino acid sequence as value in directory (the following lines until next header)
                proteome_reference[geneID][transID] += line.strip()
    return proteome_reference, sequence_count


def build_genome_reference(genome_ref_file, webserver, species):
    print_ifnot_webserver('\tCreating genome reference dictionary', webserver)
    genome_reference = defaultdict(dict)  # empty dictionary

    with open(genome_ref_file) as f:
        for line in f.readlines():
            if line.startswith('>'):  # fasta header (>)
                # test species compatibility
                if not species.gene_id_prefix in line:
                    usage()
                    sys.exit(
                        'ERROR: species prefix {} for {} not found in cDNA reference file\nINFO: '
                        'use --species option if another species than {} is used'.format(
                            species.gene_id_prefix, species.species, species.species))
                # Save gene and transcript Ensembl ID (re = regular expression)
                geneID = re.search(r'gene:({}\d+)'.format(species.gene_id_prefix), line).group(1).strip()
                transID = re.search(r'>({}\d+)'.format(species.trans_id_prefix), line).group(1).strip()
                # Insert gene and transcript ID in directory, assign empty value
                genome_reference[geneID][transID] = ""
            else:
                # Assign amino acid sequence as value in directory (the following lines until next header)
                genome_reference[geneID][transID] += line.strip()
    return genome_reference


def build_expression(expression_file, webserver, expression_type, species):
    if expression_file is not None:
        print_ifnot_webserver('\tCreating expression file dictionary', webserver)
        expression = defaultdict(dict)  # empty dictionary

        with open(expression_file) as f:
            for line in f.readlines():
                line = line.split()
                if not line[0] == 'target_id':
                    check_expression_file_type(expression_type, line, species)
                    # save line information
                    if '.' in line[0]:  # example: ENST00000415118.3
                        ensembl_id = line[0].split('.')[0]
                    else:  # example: ENST00000415118
                        ensembl_id = line[0]
                    mean = line[1]
                    # fill dictionary
                    expression[ensembl_id] = mean
    else:
        expression = None

    return expression


def define_species(species):
    if species == 'human':
        trans_id_prefix = 'ENST'
        gene_id_prefix = 'ENSG'
        assembly = 'GRCh38'
        species = 'homo_sapiens'
    elif species == 'mouse':
        trans_id_prefix = 'ENSMUST'
        gene_id_prefix = 'ENSMUSG'
        assembly = 'GRCm38'
        species = 'mus_musculus'
    elif species == 'mouse_balbc':
        trans_id_prefix = 'MGP_BALBcJ_T'
        gene_id_prefix = 'MGP_BALBcJ_G'
        assembly = 'BALB_cJ_v1'
        species = 'mus_musculus_balbcj'
    elif species == 'mouse_black6':
        trans_id_prefix = 'MGP_C57BL6NJ_T'
        gene_id_prefix = 'MGP_C57BL6NJ_G'
        assembly = 'C57BL_6NJ_v1'
        species = 'mus_musculus_c57bl6nj'
    else:
        usage()
        sys.exit('ERROR:\tSpecies {} not recognized \n'.format(species))

    Species = namedtuple('species', ['gene_id_prefix', 'trans_id_prefix', 'assembly', 'species'])
    species = Species(gene_id_prefix, trans_id_prefix, assembly, species)

    return species


def check_expression_file_type(expression_type, line, species):
    if expression_type == 'gene':
        if species.trans_id_prefix in line[0]:
            usage()
            sys.exit(
                'ERROR:\tEnsembl transcript id detected: {}\n\tWhile expression type option "gene" was used\n'.format(
                    line[0]))
    if expression_type == 'transcript':
        if species.gene_id_prefix in line[0]:
            usage()
            sys.exit(
                'ERROR:\tEnsembl gene id detected: {}\n\tWhile expression type option "transcript" was used\n'.format(
                    line[0]))


def build_cancer_genes(cosmic_file, webserver):
    if cosmic_file is not None:
        print_ifnot_webserver('\tCreating cancer genes list', webserver)
        cancer_genes = set()

        with open(cosmic_file) as f:
            for line in f.readlines():
                if not line.startswith('Gene Symbol'):
                    gene_symbol = line.split()[0].strip()
                    cancer_genes.add(gene_symbol)
    else:
        cancer_genes = None

    return cancer_genes


def extract_peptide_length(peptide_length):
    peptide_length_list = list()
    if isinstance(peptide_length, int):
        peptide_length_list.append(peptide_length)
    else:
        if any(i.isdigit() for i in peptide_length):
            if '-' in peptide_length:
                length_range = list(map(int, peptide_length.split('-')))
                assert length_range[1] > length_range[
                    0], 'peptide length range should be stated from lowest to highest. your input: {}'.format(
                    peptide_length)
                peptide_length_list = list(range(length_range[0], length_range[1] + 1))
            elif ',' in peptide_length:
                peptide_length_list = list(map(int, peptide_length.split(',')))
            else:
                peptide_length_list.append(int(peptide_length))
        else:
            sys.exit('ERROR: peptide_length argument must contain integers')

    if sum(n < 0 for n in peptide_length_list) > 0:
        sys.exit('ERROR: peptide_length argument must not have negative numbers')

    return peptide_length_list


"""
VEP
"""


def detect_variant_caller(vcf_file, webserver):
    print_ifnot_webserver('\tDetecting variant caller', webserver)
    with open_text_maybe_gzip(vcf_file) as f:
        for line in f.readlines():
            if any(ids in line for ids in ['ID=MuTect2,', 'ID=Mutect2,']):
                variant_caller = 'MuTect2'
                print_ifnot_webserver('\t\tMuTect2', webserver)
                break
            if 'ID=MuTect,' in line:
                variant_caller = 'MuTect'
                print_ifnot_webserver('\t\tMuTect', webserver)
                break
            elif not line.startswith('##'):
                variant_caller = None
                print_ifnot_webserver(
                    '\t\tVariant caller not detected in VCF file.\n\t\tNOTE:\tGenomic allele frequency is only '
                    'taken into account\n\t\t\twith variant calls from MuTect or MuTect2!',
                    webserver)
                break
    return variant_caller


def parse_info_field(info_field):
    return vcf_utils.parse_info_field(info_field)


def infer_source_set_from_info(info_field):
    return vcf_utils.infer_source_set_from_info(info_field)


def vcf_has_sourceset(vcf_file, liftover):
    vcf_file_name = vcf_file if liftover is None else vcf_file.name
    with open_text_maybe_gzip(vcf_file_name) as f:
        for line in f:
            if line.startswith('#'):
                continue
            columns = line.strip().split('\t')
            if len(columns) > 7 and 'SOURCE_SET=' in columns[7]:
                return True
    return False


def parse_genotype_state(gt_value, ps_value):
    return vcf_utils.parse_genotype_state(gt_value, ps_value)


def should_apply_context_variant(primary_state, context_state):
    return vcf_utils.should_apply_context_variant(primary_state, context_state)


def check_phasing_requirements(vcf_file, liftover, webserver, germlines=False, rna_edit=False, tumor_sample=None,
                               normal_sample=None, phasing_mode='auto'):
    vcf_file_name = vcf_file if liftover is None else vcf_file.name
    phasing_stats = {
        'germline_het_records': 0,
        'phased_het_records': 0,
        'phased_with_ps_het_records': 0,
        'unphased_primary_records': 0
    }
    with open_text_maybe_gzip(vcf_file_name) as f:
        tumor_idx = None
        format_idx = None
        for line in f:
            if line.startswith('##'):
                continue
            if line.startswith('#'):
                header = [re.sub(r'\n|#', '', field) for field in line.split('\t')]
                format_idx = header.index('FORMAT')
                tumor_idx, _, _, _ = resolve_sample_indices(header, tumor_sample, normal_sample)
                continue

            fields = line.rstrip('\n').split('\t')
            if tumor_idx is None or format_idx is None:
                continue
            source_set = infer_source_set_from_info(fields[7])
            if source_set not in ('GERMLINE', 'SOMATIC', 'RNA_EDIT', 'UNKNOWN'):
                continue

            format_keys = fields[format_idx].split(':')
            sample_values = fields[tumor_idx].split(':') if len(fields) > tumor_idx else []
            sample_map = dict(zip(format_keys, sample_values))
            state = parse_genotype_state(sample_map.get('GT', ''), sample_map.get('PS', ''))

            if source_set == 'GERMLINE' and state['is_het']:
                phasing_stats['germline_het_records'] += 1
                if state['has_pipe']:
                    phasing_stats['phased_het_records'] += 1
                if state['is_phased']:
                    phasing_stats['phased_with_ps_het_records'] += 1
            elif source_set in ('SOMATIC', 'RNA_EDIT') and not state['is_hom_alt'] and not state['is_phased']:
                phasing_stats['unphased_primary_records'] += 1

    total_het = phasing_stats['germline_het_records']
    phased_het = phasing_stats['phased_het_records']
    if total_het == 0 or phased_het == 0:
        vcf_phasing_status = 'NONE'
    elif phased_het == total_het:
        vcf_phasing_status = 'FULL'
    else:
        vcf_phasing_status = 'PARTIAL'

    if germlines and phasing_mode == 'strict' and vcf_phasing_status != 'FULL':
        sys.exit('ERROR: phasing-mode=strict requires full phasing of heterozygous germline variants '
                 '(found status: {})'.format(vcf_phasing_status))

    if germlines and total_het > 0 and vcf_phasing_status != 'FULL':
        print_ifnot_webserver(
            '\tWARNING: VCF is partially phased (whatshap). Unphased heterozygous germline variants will be ignored '
            'as context; only hom-alt or same-PS+hap germlines are applied.',
            webserver)
    if (not germlines) and rna_edit and phasing_stats['unphased_primary_records'] > 0:
        print_ifnot_webserver(
            '\tWARNING: Primary variants include unphased records. Processing will continue without adjacent '
            'context substitutions.',
            webserver)

    print_ifnot_webserver('\tPhasing stats: status={} germline_het={} phased_het={} phased_with_ps_het={}'.format(
        vcf_phasing_status,
        phasing_stats['germline_het_records'],
        phasing_stats['phased_het_records'],
        phasing_stats['phased_with_ps_het_records']),
        webserver)
    phasing_stats['vcf_phasing_status'] = vcf_phasing_status
    return phasing_stats


def liftover_hg19(liftover, webserver, vcf_file, keep_tmp, outdir, file_prefix, tmp_dir, config_file):
    if liftover is not None:
        print_ifnot_webserver('\tPerforming Liftover', webserver)
        chain_file = config_parse(config_file, 'LiftOver', 'chain')
        fasta_file = config_parse(config_file, 'LiftOver', 'fasta')
        picard_path = config_parse(config_file, 'LiftOver', 'picard')
        java8 = config_parse(config_file, 'LiftOver', 'java8')
        check_path(chain_file)
        check_path(fasta_file)

        vcf_liftover_file = NamedTemporaryFile(delete=False, dir=tmp_dir, suffix='.vcf')
        rejected_records_file = NamedTemporaryFile(delete=False, dir=tmp_dir, suffix='.vcf')

        # Run picard tools lift-over - only on web-server.
        p1 = subprocess.Popen([java8, '-jar', '{}/picard.jar'.format(picard_path), 'LiftoverVcf',
                               'I={}'.format(vcf_file),
                               'O={}'.format(vcf_liftover_file.name),
                               'CHAIN={}'.format(chain_file),
                               'REJECT={}'.format(rejected_records_file.name),
                               'REFERENCE_SEQUENCE={}'.format(fasta_file)],
                              stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE,
                              text=True)  # so the message below is readable rather than a bytes repr
        output, error = p1.communicate()
        vcf_liftover_file.close()

        # Picard writes the lifted VCF to O=, so a tiny file means it produced little but a header.
        if p1.returncode != 0 or os.stat(vcf_liftover_file.name).st_size <= 23000:
            sys.exit('ERROR: Liftover not functioning\nLiftOver {}'.format((error or '').strip()))

        keep_temp_file(keep_tmp, 'vcf', vcf_liftover_file.name, file_prefix, outdir, None, 'vcf_liftover')
        keep_temp_file(keep_tmp, 'vcf', rejected_records_file.name, file_prefix, outdir, None,
                       'rejected_records_liftover')

        vcf_final_file = vcf_liftover_file
    else:
        vcf_final_file = vcf_file

    return vcf_final_file


def vep_record_id(chrom, pos, record_index):
    return '{}_{}_mpx{}'.format(chrom, pos, record_index)


def create_vep_compatible_vcf(vcf_file, webserver, keep_tmp, outdir, file_prefix, tmp_dir, liftover, germlines=False,
                              rna_edit=False, rnaedit_known_only=True, rnaedit_known_key='KNOWN_RNAEDIT_DB'):
    print_ifnot_webserver('\tChange VCF to the VEP compatible', webserver)
    vcf_file_name = vcf_file if liftover is None else vcf_file.name
    vcf_sorted_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
    record_index = 0
    mixed_pass_records = []
    with open_text_maybe_gzip(vcf_file_name) as source, open(vcf_sorted_file.name, 'w') as out:
        for line in source:
            if line.startswith('#'):
                out.write(line)
                continue

            columns = line.rstrip('\n').split('\t')
            if len(columns) < 8:
                continue

            chrom = re.sub(r'^chr', '', columns[0])
            if re.match(r'^0[0-9]+$', chrom):
                chrom = chrom.lstrip('0')
            columns[0] = chrom if chrom else '0'

            source_set = infer_source_set_from_info(columns[7])
            filter_value = columns[6].strip()
            info_fields = parse_info_field(columns[7])
            keep_record = False

            if source_set == 'SOMATIC':
                keep_record = filter_value == 'PASS'
            elif source_set == 'GERMLINE':
                keep_record = germlines and filter_value == 'PASS'
            elif source_set == 'RNA_EDIT':
                if rna_edit:
                    keep_record = (rnaedit_known_key in info_fields) if rnaedit_known_only else True
            elif source_set == 'MIXED':
                # Germline + somatic/RNA-edit in one record: a germline allele could become a primary. Fail closed.
                if filter_value == 'PASS':
                    mixed_pass_records.append('{}:{} {}>{}'.format(columns[0], columns[1], columns[3], columns[4]))
            else:
                # Legacy mutect2 style: keep PASS.
                keep_record = filter_value == 'PASS'

            if keep_record:
                # A unique ID per record, which VEP echoes back as Uploaded_variation. build_vep_info joins VEP rows
                # to their source record by this ID: VEP's Location drops the anchor base of indels and is not
                # unique per record, so a (chrom, POS) join mislabels indels.
                record_index += 1
                columns[2] = vep_record_id(columns[0], columns[1], record_index)
                out.write('\t'.join(columns) + '\n')
    vcf_sorted_file.close()
    if mixed_pass_records:
        print_ifnot_webserver('\tWARNING: excluded {} PASS record(s) whose SOURCE_SET joins GERMLINE with SOMATIC/RNA_EDIT '
                              '(e.g. {}): their alleles cannot be attributed to a callset, so they are used neither as '
                              'primary mutations nor as context'.format(len(mixed_pass_records), mixed_pass_records[0]),
                              webserver)

    keep_temp_file(keep_tmp, 'vcf', vcf_sorted_file.name, file_prefix, outdir, None, 'vep_compatible_vcf')

    return vcf_sorted_file


def resolve_sample_indices(header, tumor_sample=None, normal_sample=None):
    try:
        return vcf_utils.resolve_sample_indices(header, tumor_sample, normal_sample)
    except ValueError as e:
        sys.exit('ERROR: {}'.format(e))


def extract_tumor_vaf(vcf_sorted_file, webserver, variant_caller, tumor_prefix='_T'):
    """
    :param vcf_sorted_file: vcf file as the output of create_vep_compatible_vcf() function
    :param webserver: bool, whether you perform analysis on the webserver
    :param variant_caller: str, what program was used for the variant colling, Mutec and Mutec2 preffered
    :param tumor_prefix: str, prefix in the VCF file that identifies column with tumor mutational metrics
    :return: defaultdict, dict with mutation_id : tumor_vaf values
    """

    print_ifnot_webserver('\tExtracting allele frequencies', webserver)
    allele_fractions = defaultdict(dict)

    if variant_caller not in ('MuTect', 'MuTect2'):
        allele_fractions = None  # no variant caller detected
    else:
        with open(vcf_sorted_file.name) as f:
            for line in f.readlines():
                if line.startswith('##'):
                    continue
                elif line.startswith('#'):
                    header = line.split('\t')
                    header = [re.sub(r'\n|#', '', file) for file in header]

                    chr_i = header.index('CHROM')
                    pos_i = header.index('POS')
                    ref_i = header.index('REF')
                    alt_i = header.index('ALT')
                    format_i = header.index('FORMAT')

                    tumor_meta_i = [i for i, item in enumerate(header) if item.endswith(tumor_prefix)][0]
                else:
                    columns = line.split('\t')
                    chromosome = columns[chr_i].strip()
                    genomic_position = columns[pos_i].strip()
                    reference_allele = columns[ref_i].strip()
                    altered_allele = columns[alt_i].strip()
                    format_fields = columns[format_i].strip().split(':')
                    if not len(reference_allele) == len(altered_allele):
                        altered_allele = altered_allele[1:] if len(reference_allele) < len(
                            altered_allele) else altered_allele
                        altered_allele = '-' if len(reference_allele) > len(altered_allele) else altered_allele
                    if variant_caller == 'MuTect':
                        allele_fraction = columns[tumor_meta_i].split(':')[
                            format_fields.index('FA')].strip()  # GT:AD:BQ:DP:FA
                    elif variant_caller == 'MuTect2':
                        allele_fraction = columns[tumor_meta_i].split(':')[
                            format_fields.index('AF')].strip()  # GT:AD:AF:ALT_F1R2:ALT_F2R1:FOXOG:QSS:REF_F1R2:REF_F2R1
                    ID = '{chromosome}_{genomic_position}_{altered_allele}'.format(
                        chromosome=chromosome,
                        genomic_position=genomic_position if not altered_allele == '-' else int(genomic_position) + 1,
                        altered_allele=altered_allele)
                    allele_fractions[ID] = allele_fraction

    return allele_fractions


def extract_snv_qc(vcf_sorted_file, webserver, variant_caller, tumor_sample=None, normal_sample=None):
    """
    :param vcf_sorted_file: vcf file as the output of create_vep_compatible_vcf() function
    :param webserver: bool, whether you perform analysis on the webserver
    :param variant_caller: str, what program was used for the variant colling, MuTect and MuTect2 preffered

    :return: defaultdict, dict of dicts
    {mutation_id : {tumor_vaf, normal_vaf, tumor_depth, normal_depth, alt_read_counts}}
    """

    print_ifnot_webserver('\tExtracting SNV QC metrics', webserver)
    snv_qc = defaultdict(dict)
    with open(vcf_sorted_file.name) as f:
        for line in f.readlines():
            if line.startswith('##'):
                continue
            elif line.startswith('#'):
                header = line.split('\t')
                header = [re.sub(r'\n|#', '', file) for file in header]

                chr_i = header.index('CHROM')
                pos_i = header.index('POS')
                ref_i = header.index('REF')
                alt_i = header.index('ALT')
                info_i = header.index('INFO')
                format_i = header.index('FORMAT')

                tumor_meta_i, normal_meta_i, detected_tumor, detected_normal = resolve_sample_indices(
                    header, tumor_sample, normal_sample)
                if tumor_sample is None or normal_sample is None:
                    print_ifnot_webserver('\t\tUsing samples tumor="{}" normal="{}" for QC'.format(
                        detected_tumor, detected_normal), webserver)
            else:
                columns = line.split('\t')
                chromosome = columns[chr_i].strip()
                genomic_position = columns[pos_i].strip()
                reference_allele = columns[ref_i].strip()
                altered_allele = columns[alt_i].strip()
                source_set = infer_source_set_from_info(columns[info_i].strip())
                if source_set == 'GERMLINE':
                    continue

                if not len(reference_allele) == len(altered_allele):
                    altered_allele = altered_allele[1:] if len(reference_allele) < len(altered_allele) else altered_allele
                    altered_allele = '-' if len(reference_allele) > len(altered_allele) else altered_allele

                format_fields = columns[format_i].strip().split(':')
                tumor_values = columns[tumor_meta_i].strip().split(':')
                normal_values = columns[normal_meta_i].strip().split(':')
                tumor_map = dict(zip(format_fields, tumor_values))
                normal_map = dict(zip(format_fields, normal_values))

                preferred_vaf_key = 'FA' if variant_caller == 'MuTect' else 'AF'
                vaf_column = preferred_vaf_key if preferred_vaf_key in format_fields else (
                    'AF' if 'AF' in format_fields else ('FA' if 'FA' in format_fields else None))

                def parse_ad(ad_value):
                    if ad_value is None or ad_value in ('.', './.'):
                        return None
                    parts = ad_value.split(',')
                    if len(parts) < 2:
                        return None
                    try:
                        ref = int(parts[0])
                        alt = int(parts[1])
                    except ValueError:
                        return None
                    return ref, alt

                tumor_ad = parse_ad(tumor_map.get('AD'))
                normal_ad = parse_ad(normal_map.get('AD'))

                if vaf_column is not None:
                    tumor_vaf = tumor_map.get(vaf_column, 'NA')
                    normal_vaf = normal_map.get(vaf_column, 'NA')
                else:
                    tumor_vaf = 'NA'
                    normal_vaf = 'NA'

                if tumor_vaf in ('NA', '.', './.') and tumor_ad is not None:
                    t_depth_calc = tumor_ad[0] + tumor_ad[1]
                    tumor_vaf = '{:.6g}'.format(float(tumor_ad[1]) / t_depth_calc) if t_depth_calc > 0 else 'NA'
                if normal_vaf in ('NA', '.', './.') and normal_ad is not None:
                    n_depth_calc = normal_ad[0] + normal_ad[1]
                    normal_vaf = '{:.6g}'.format(float(normal_ad[1]) / n_depth_calc) if n_depth_calc > 0 else 'NA'

                t_alt_count = tumor_ad[1] if tumor_ad is not None else 'NA'
                t_depth = (tumor_ad[0] + tumor_ad[1]) if tumor_ad is not None else 'NA'
                n_depth = (normal_ad[0] + normal_ad[1]) if normal_ad is not None else 'NA'

                ID = '{chromosome}_{genomic_position}_{altered_allele}'.format(
                    chromosome=chromosome,
                    genomic_position=genomic_position if not altered_allele == '-' else int(genomic_position) + 1,
                    altered_allele=altered_allele)
                snv_qc[ID] = {'tumor_vaf': tumor_vaf, 'normal_vaf': normal_vaf,
                              't_depth': t_depth, 'n_depth': n_depth, 't_alt_count': t_alt_count}

    return snv_qc


def run_vep(vcf_sorted_file, webserver, tmp_dir, vep_path, vep_dir, keep_tmp, file_prefix, outdir, input_assembly, fork,
            species):
    print_ifnot_webserver('\tRunning VEP', webserver)
    vep_file = NamedTemporaryFile(delete=False, dir=tmp_dir)

    assembly = species.assembly if input_assembly is None else input_assembly

    popen_args = [
        vep_path,
        '-fork', str(fork),
        '--offline',
        '--quiet',
        '--assembly', assembly,
        '--species', species.species,
        '--dir', vep_dir,
        '-i', vcf_sorted_file.name,
        '--force_overwrite',
        '--symbol',  # print gene symbol in output
        '-o', vep_file.name]

    # text=True so stderr arrives as str: VEP writes its annotation to -o, so these pipes carry only
    # diagnostics. Comparing a str against undecoded bytes below used to raise TypeError, which made the
    # assembly hint unreachable and buried the real VEP message under a traceback.
    p1 = subprocess.Popen(popen_args,
                          stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE,
                          text=True)
    output, error = p1.communicate()
    vep_file.close()

    # An empty output file alone does not catch everything: VEP can fail after writing something, so the
    # exit status is checked too.
    if p1.returncode != 0 or os.stat(vep_file.name).st_size == 0:
        error = (error or '').strip()
        message = ['\nERROR:\tVEP {}'.format('exited with status {}'.format(p1.returncode)
                                             if p1.returncode != 0 else 'output file empty'),
                   'VEP:\t{}'.format(error)]
        if 'use an undefined value as a symbol reference at' in error:
            message.append('NOTE:\tCheck the VCF file have been generated with the GRCh38 assembly '
                           '- or use the liftover option')
        # Exits 1 because the argument is a non-empty string. A bare sys.exit() reports a failed VEP run
        # as success, which turns a dead cohort job into a silently incomplete one under SLURM.
        sys.exit('\n'.join(message))

    return vep_file


def vep_default_uploaded_variation(chrom, pos, ref, alt):
    """The Uploaded_variation Ensembl VEP gives a VCF record without an ID.

    Mirrors ensembl-vep (release 95) Parser/VCF.pm create_VariationFeatures, which drops the first base when all
    non-'*' alleles of an indel record share it, and Parser.pm validate_vf, which names the variant
    chrom_start_allele-string. Returns None for structural/symbolic records, which VEP names differently.
    """
    if re.search(r'[<>\[\]]', alt):
        return None
    start = int(pos)
    alts = alt.split(',')
    is_indel = any(a.startswith(('D', 'I')) or len(a) != len(ref) for a in alts)
    if len(alts) > 1:
        if is_indel and len({allele[:1] for allele in [ref] + alts if '*' not in allele}) == 1:
            ref = ref[1:] or '-'
            start += 1
            alts = [a if '*' in a else (a[1:] or '-') for a in alts]
    elif is_indel and ref[:1] == alts[0][:1]:
        ref = ref[1:] or '-'
        alts = [alts[0][1:] or '-']
        start += 1
    return '{}_{}_{}'.format(chrom, start, '/'.join([ref] + alts))


def keep_vep_file(keep_tmp, vep_file_name, vep_compatible_vcf, tmp_dir, file_prefix, outdir):
    """Keep the VEP file (-t) with VEP's default Uploaded_variation names.

    Internally VEP rows carry the per-record ID from create_vep_compatible_vcf. Tools that read the kept
    <prefix>_vep.vep parse chrom_start_REF/ALT out of Uploaded_variation, so the kept copy gets VEP's default name
    back, plus MUPEXI_RECORD_ID=<id> in Extra to trace each row to its record in <prefix>_vep_compatible_vcf.vcf.
    """
    if keep_tmp is None:
        return
    default_names = {}
    with open(vep_compatible_vcf.name) as vcf:
        for line in vcf:
            if line.startswith('#'):
                continue
            columns = line.rstrip('\n').split('\t')
            if len(columns) < 5:
                continue
            name = vep_default_uploaded_variation(columns[0], columns[1], columns[3], columns[4])
            if name is not None:
                default_names[columns[2]] = name
    kept = NamedTemporaryFile(delete=False, dir=tmp_dir, mode='w')
    with open(vep_file_name) as source, kept:
        for line in source:
            if line.startswith('#'):
                kept.write(line)
                continue
            fields = line.rstrip('\n').split('\t')
            record_id = fields[0].strip()
            if record_id in default_names and len(fields) > 13:
                fields[0] = default_names[record_id]
                tag = 'MUPEXI_RECORD_ID={}'.format(record_id)
                fields[13] = tag if fields[13].strip() in ('', '-') else '{};{}'.format(fields[13], tag)
            kept.write('\t'.join(fields) + '\n')
    keep_temp_file(keep_tmp, 'vep', kept.name, file_prefix, outdir, None, 'vep')


def apply_vep_strandness_control(raw_vep_file, vep_compatible_vcf, tmp_dir, webserver, keep_tmp, file_prefix, outdir,
                                 rna_edit_enabled=False):
    if not rna_edit_enabled:
        keep_vep_file(keep_tmp, raw_vep_file.name, vep_compatible_vcf, tmp_dir, file_prefix, outdir)
        return raw_vep_file, VEPStrandnessStats(
            total_vep_rows_read=0,
            total_unique_uploaded_variations=0,
            rna_edit_uploaded_variations_considered=0,
            rna_edit_variations_with_strand_conflict=0,
            vep_rows_dropped_by_strandness_control=0
        )

    filtered_vep_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
    filtered_vep_file.close()
    strandness_stats = filter_vep_file_by_rna_edit_strandness(
        input_path=raw_vep_file.name,
        output_path=filtered_vep_file.name,
        vcf_path=vep_compatible_vcf.name
    )
    print_ifnot_webserver(
        '\tVEP strandness control: read {} rows across {} Uploaded_variation values; {} RNA_EDIT mutations considered; {} had transcript rows on both strands; {} rows dropped'.format(
            strandness_stats.total_vep_rows_read,
            strandness_stats.total_unique_uploaded_variations,
            strandness_stats.rna_edit_uploaded_variations_considered,
            strandness_stats.rna_edit_variations_with_strand_conflict,
            strandness_stats.vep_rows_dropped_by_strandness_control,
        ),
        webserver
    )
    keep_vep_file(keep_tmp, filtered_vep_file.name, vep_compatible_vcf, tmp_dir, file_prefix, outdir)
    return filtered_vep_file, strandness_stats


def build_vep_info(vep_file, webserver, vep_compatible_vcf, peptide_length, tumor_sample=None, normal_sample=None,
                   phasing_stats=None, superpeptides=False, context_qc_thresholds=None, vep_strandness_stats=None):
    print_ifnot_webserver('\tCreating mutation information dictionary', webserver)
    vep_info = []  # empty list
    previous_mutation_id = previous_mutation_id_vep = ''  # empty string
    transcript_info = defaultdict(dict)
    protein_positions = defaultdict(lambda: defaultdict(dict))
    if phasing_stats is None:
        phasing_stats = {}
    phasing_stats.setdefault('skipped_unphased_het_germline_context', 0)
    phasing_stats.setdefault('applied_context_records', 0)
    phasing_stats.setdefault('skipped_context_qc_records', 0)

    non_used_mutation_count, misssense_variant_count, inframe_insertion_count, \
    inframe_deletion_count, frameshift_variant_count = 0, 0, 0, 0, 0

    if context_qc_thresholds is None:
        context_qc_thresholds = {
            'RNA_EDIT': {'min_depth': 0, 'min_alt_count': 0, 'min_vaf': 0.0},
            'SOMATIC': {'min_depth': 0, 'min_alt_count': 0, 'min_vaf': 0.0}
        }
    if vep_strandness_stats is None:
        vep_strandness_stats = VEPStrandnessStats(
            total_vep_rows_read=0,
            total_unique_uploaded_variations=0,
            rna_edit_uploaded_variations_considered=0,
            rna_edit_variations_with_strand_conflict=0,
            vep_rows_dropped_by_strandness_control=0
        )

    with open(vep_file.name) as f, open(vep_compatible_vcf.name) as vcf:

        # VEP rows are joined to their source VCF record by the record ID that create_vep_compatible_vcf wrote and
        # VEP echoes as Uploaded_variation, never by position (see create_vep_compatible_vcf).
        vcf_records = {}
        duplicate_record_ids = set()
        sourceset_mode = False
        context_positions = {}
        format_idx = None
        tumor_idx = None

        for line in vcf.readlines():
            if line.startswith('#'):
                if line.startswith('#CHROM'):
                    header = [re.sub(r'\n|#', '', field) for field in line.split('\t')]
                    format_idx = header.index('FORMAT')
                    tumor_idx, _, _, _ = resolve_sample_indices(header, tumor_sample, normal_sample)
                continue
            columns = line.rstrip('\n').split("\t")
            if len(columns) < 8:
                continue
            record_id = columns[2].strip()
            source_set = infer_source_set_from_info(columns[7])
            info_dict = parse_info_field(columns[7])
            if 'SOURCE_SET' in info_dict:
                sourceset_mode = True
            phase_state = None
            tumor_vaf = 'NA'
            t_depth = 'NA'
            t_alt_count = 'NA'
            if format_idx is not None and tumor_idx is not None:
                format_keys = columns[format_idx].split(':')
                sample_values = columns[tumor_idx].split(':') if len(columns) > tumor_idx else []
                sample_map = dict(zip(format_keys, sample_values))
                phase_state = parse_genotype_state(sample_map.get('GT', ''), sample_map.get('PS', ''))
                tumor_ad = sample_map.get('AD', '')
                if tumor_ad not in ('', '.', './.'):
                    ad_parts = tumor_ad.split(',')
                    if len(ad_parts) >= 2:
                        try:
                            ref_count = int(ad_parts[0])
                            alt_count = int(ad_parts[1])
                            t_alt_count = alt_count
                            t_depth = ref_count + alt_count
                        except ValueError:
                            pass
                if 'AF' in sample_map and sample_map['AF'] not in ('', '.', './.'):
                    tumor_vaf = sample_map['AF']
                elif 'FA' in sample_map and sample_map['FA'] not in ('', '.', './.'):
                    tumor_vaf = sample_map['FA']
                elif t_depth not in ('NA', 0) and t_depth != 0 and t_alt_count != 'NA':
                    tumor_vaf = '{:.6g}'.format(float(t_alt_count) / float(t_depth))
            if record_id in ('', '.') or record_id in vcf_records or record_id in duplicate_record_ids:
                # Without a unique ID a VEP row cannot be traced back to this record; such rows are left unresolved.
                duplicate_record_ids.add(record_id)
                vcf_records.pop(record_id, None)
                continue
            vcf_records[record_id] = {
                'source': source_set,
                'edit_sig': info_dict.get('EDIT_SIG', 'NA') if source_set == 'RNA_EDIT' else 'NA',
                'phase_state': phase_state,
                't_depth': t_depth,
                't_alt_count': t_alt_count,
                'tumor_vaf': tumor_vaf,
            }

        for line in f.readlines():
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            # The primary loop reads the first consequence of a comma-separated list; context registration has to
            # agree with it, or a row like 'missense_variant,splice_region_variant' is never used as context.
            ctx_consequence = fields[6].split(',')[0].strip()
            if ctx_consequence not in ('missense_variant', 'inframe_insertion', 'inframe_deletion'):
                continue
            record = vcf_records.get(fields[0].strip())
            if record is None or record['source'] not in ('GERMLINE', 'SOMATIC', 'RNA_EDIT'):
                continue
            ctx_transcript = fields[4].strip()
            if not ctx_transcript:
                continue
            protein_change = parse_context_protein_change(fields[9].strip(), fields[10].strip())
            if protein_change is None:
                continue
            ref_start, ref_end, alt_aa = protein_change
            chrom_pos = tuple(fields[1].split(':', 1))
            ctx_id = '{}_{}_{}'.format(chrom_pos[0], chrom_pos[1], fields[10].strip())
            # Protein coordinates differ between transcripts of the same gene, so a context is stored per
            # transcript and only applied to primaries annotated on that same transcript.
            context_positions[(chrom_pos[0], chrom_pos[1], ctx_transcript)] = ContextMutation(
                consequence=ctx_consequence,
                protein_pos=str(ref_start),
                aa_change=fields[10].strip(),
                source=record['source'],
                mutation_id=ctx_id,
                t_depth=record['t_depth'],
                t_alt_count=record['t_alt_count'],
                tumor_vaf=record['tumor_vaf'],
                phase_state=record['phase_state'],
                trans_id=ctx_transcript,
                ref_start=ref_start,
                ref_end=ref_end,
                alt_aa=alt_aa
            )

    unresolved_primary_ids = set()
    unknown_source_primary_ids = set()
    with open(vep_file.name) as f:

        for i, line in enumerate(f.readlines()):
            if line.startswith('#'):  # skip lines starting with #
                continue
            # Go to the next line if it is not a missense variant mutations
            mutation_consequence = ['missense_variant', 'inframe_insertion', 'inframe_deletion', 'frameshift_variant']
            mutation_id = line.split('\t')[0].strip()
            if not any(wanted_consequence in line for wanted_consequence in mutation_consequence):
                if not mutation_id == previous_mutation_id:
                    non_used_mutation_count += 1
                    # save previous mutation ID
                    previous_mutation_id = mutation_id
                continue
            if 'stop' in line:
                continue
            line = line.split('\t')
            # save relevant information from line
            mutation_consequence = line[6].split(',')[0].strip()
            chr_, genome_pos = line[1].split(':')
            alt_allele = line[2].strip()
            geneID = line[3].strip()
            transID = line[4].strip()
            prot_pos = line[9].strip()
            cdna_pos = line[7].strip()
            symbol = re.search(r'SYMBOL=(\d*\w*\d*\w*\d*\w*)',
                               line[13]).group(1).strip() if not re.search(r'SYMBOL', line[13]) is None else '-'
            aa_normal, aa_mutation = line[10].split('/')
            codon_normal, codon_mut = line[11].split('/')
            if '-' in line[9]:
                prot_pos, prot_pos_to = line[9].split('-')
            else:
                prot_pos, prot_pos_to = line[9].strip(), None
            record = vcf_records.get(mutation_id)
            if record is None:
                # A row that cannot be traced to its VCF record must never be guessed into a primary.
                unresolved_primary_ids.add(mutation_id)
                continue
            variant_type = record['source']
            if variant_type not in ('SOMATIC', 'RNA_EDIT', 'UNKNOWN'):
                # Germline variants are context-only and never become primary output rows.
                continue
            if variant_type == 'UNKNOWN' and sourceset_mode:
                # With SOURCE_SET present, only records tagged SOMATIC or RNA_EDIT may be primaries.
                unknown_source_primary_ids.add(mutation_id)
                continue
            edit_sig = record['edit_sig']
            primary_phase_state = record['phase_state']
            nearby_germlines = get_nearby_germlines(chr_, genome_pos, context_positions, peptide_length,
                                                    primary_phase_state, None, phasing_stats,
                                                    include_all_sources=superpeptides,
                                                    context_qc_thresholds=context_qc_thresholds,
                                                    transcript=transID)
            mutation_id_vep = '{}_{}_{}/{}'.format(chr_, genome_pos, aa_normal, aa_mutation)
            # Generate dict of dicts (dependent on both mutation ID and gene ID)
            # then set the default value of the key to be a list and append the transcript id
            transcript_info[mutation_id_vep].setdefault(geneID, []).append(transID)
            # ad protein position
            protein_positions[mutation_id_vep][geneID][transID] = prot_pos
            # append information from the line to the list of named tuples - fill tuple
            vep_info.append(
                VariantRecord(
                    gene_id=geneID,
                    trans_id=transID,
                    mutation_consequence=mutation_consequence,
                    chr=chr_,
                    pos=genome_pos,
                    cdna_pos=cdna_pos,
                    prot_pos=int(prot_pos),
                    prot_pos_to=prot_pos_to,
                    aa_normal=aa_normal,
                    aa_mut=aa_mutation,
                    codon_normal=codon_normal,
                    codon_mut=codon_mut,
                    alt_allele=alt_allele,
                    symbol=symbol,
                    variant_type=variant_type,
                    edit_sig=edit_sig,
                    nearby_germlines=nearby_germlines
                ))

            # count independent mutation mutation consequences
            if (not mutation_id_vep == previous_mutation_id_vep) and mutation_consequence == 'missense_variant':
                misssense_variant_count += 1
            if (not mutation_id_vep == previous_mutation_id_vep) and mutation_consequence == 'inframe_insertion':
                inframe_insertion_count += 1
            if (not mutation_id_vep == previous_mutation_id_vep) and mutation_consequence == 'inframe_deletion':
                inframe_deletion_count += 1
            if (not mutation_id_vep == previous_mutation_id_vep) and mutation_consequence == 'frameshift_variant':
                frameshift_variant_count += 1

            # save previous mutation ID
            previous_mutation_id_vep = mutation_id_vep

    if unknown_source_primary_ids:
        print_ifnot_webserver('\tWARNING: skipped {} protein-changing VCF record(s) without SOURCE_SET=SOMATIC or '
                              'RNA_EDIT (e.g. {}); only those may become primary mutations'.format(
                                  len(unknown_source_primary_ids), min(unknown_source_primary_ids)), webserver)
    if unresolved_primary_ids:
        message = ('{} protein-changing VEP Uploaded_variation value(s) (e.g. {}) do not match a unique record ID in '
                   'the VEP-compatible VCF'.format(len(unresolved_primary_ids), min(unresolved_primary_ids)))
        if not vep_info:
            sys.exit('\nERROR: {}. MuPeXI joins VEP rows to VCF records by ID; was the VEP file produced from this '
                     'VCF?\n'.format(message))
        print_ifnot_webserver('\tWARNING: skipped {}'.format(message), webserver)

    if not vep_info:
        sys.exit(
            '\nNO RELEVANT MUTATIONS (missense variant, inframe insertion / deletion or frameshift variant) '
            'found in VEP file.\nMuPeXI run stopped\nPrint temporary files to check if this is correct (option -t)\n')

    # Count unique gene and transcript IDs
    gene_IDs, transcript_IDs = set(), set()
    for mutation in vep_info:
        gene_IDs.add(mutation.gene_id)
        transcript_IDs.add(mutation.trans_id)
    gene_count, transcript_Count = len(gene_IDs), len(transcript_IDs)

    # Create and fill counter named tuple
    VEPCounters = namedtuple('vep_counters',
                             ['non_used_mutation_count', 'misssense_variant_count', 'gene_count', 'transcript_Count',
                              'inframe_insertion_count', 'inframe_deletion_count', 'frameshift_variant_count',
                              'total_vep_rows_read', 'total_unique_uploaded_variations',
                              'rna_edit_uploaded_variations_considered',
                              'rna_edit_variations_with_strand_conflict',
                              'vep_rows_dropped_by_strandness_control'])
    vep_counters = VEPCounters(non_used_mutation_count, misssense_variant_count, gene_count, transcript_Count,
                               inframe_insertion_count, inframe_deletion_count, frameshift_variant_count,
                               vep_strandness_stats.total_vep_rows_read,
                               vep_strandness_stats.total_unique_uploaded_variations,
                               vep_strandness_stats.rna_edit_uploaded_variations_considered,
                               vep_strandness_stats.rna_edit_variations_with_strand_conflict,
                               vep_strandness_stats.vep_rows_dropped_by_strandness_control)

    print_ifnot_webserver('\tContext stats: skipped_unphased_het_germline_context={} skipped_context_qc_records={} applied_context_records={}'.format(
        phasing_stats.get('skipped_unphased_het_germline_context', 0),
        phasing_stats.get('skipped_context_qc_records', 0),
        phasing_stats.get('applied_context_records', 0)), webserver)

    return vep_info, vep_counters, transcript_info, protein_positions


def parse_context_protein_change(protein_position, amino_acids):
    """Resolve a VEP context row to the protein residues it replaces and the residues it puts there.

    Returns (ref_start, ref_end, alt_aa) in 1-based protein coordinates of the row's own transcript, where
    normal residues ref_start..ref_end (inclusive) become alt_aa. A pure insertion gets an empty reference
    range (ref_end == ref_start - 1) and goes in before ref_start. Returns None for a row whose effect on the
    protein cannot be read off unambiguously (stop codons, unknown residues, ranges that disagree with the
    reported amino acids), so that such a row is never applied to a peptide.
    """
    aa_parts = amino_acids.split('/')
    if len(aa_parts) != 2:
        return None
    ref_aa, alt_aa = aa_parts[0].strip(), aa_parts[1].strip()
    ref_aa = '' if ref_aa == '-' else ref_aa
    alt_aa = '' if alt_aa == '-' else alt_aa
    if re.match(r'^[A-Z]*$', ref_aa) is None or re.match(r'^[A-Z]*$', alt_aa) is None:
        return None
    if not ref_aa and not alt_aa:
        return None
    pos_parts = protein_position.strip().split('-')
    if len(pos_parts) > 2 or not all(part.isdigit() for part in pos_parts):
        return None
    pos_start = int(pos_parts[0])
    pos_end = int(pos_parts[-1])
    if pos_end < pos_start or pos_start < 1:
        return None
    if not ref_aa:
        # VEP reports a pure insertion between two residues as the flanking range, e.g. 10-11 with '-/GG'.
        if pos_end != pos_start + 1:
            return None
        return (pos_end, pos_end - 1, alt_aa)
    if len(ref_aa) != pos_end - pos_start + 1:
        return None
    return (pos_start, pos_end, alt_aa)


#### function to get germlines surrounding a somatic with a given peptide length. returns a dict with position:AAchange

def get_nearby_germlines(chrom, pos, germline_positions, peptide_length, primary_phase_state=None, variant_phase=None,
                         phasing_stats=None, include_all_sources=False, context_qc_thresholds=None, transcript=None):
    def parse_interval(pos_str):
        if pos_str is None:
            return None
        token = str(pos_str).strip()
        if not token:
            return None
        if '-' in token:
            pieces = token.split('-')
            if len(pieces) != 2:
                return None
            try:
                a = int(pieces[0])
                b = int(pieces[1])
            except ValueError:
                return None
            return (min(a, b), max(a, b))
        try:
            x = int(token)
        except ValueError:
            return None
        return (x, x)

    def interval_distance(a1, a2, b1, b2):
        if a2 < b1:
            return b1 - a2
        if b2 < a1:
            return a1 - b2
        return 0

    nearby_germlines = {}
    max_distance = peptide_length[-1] * 3
    variant_phase = variant_phase if variant_phase is not None else {}
    phasing_stats = phasing_stats if phasing_stats is not None else {}
    context_qc_thresholds = context_qc_thresholds if context_qc_thresholds is not None else {}
    phasing_stats.setdefault('skipped_unphased_het_germline_context', 0)
    phasing_stats.setdefault('applied_context_records', 0)
    phasing_stats.setdefault('skipped_context_qc_records', 0)
    pos_interval = parse_interval(pos)
    if pos_interval is None:
        return None

    for context_key, info in germline_positions.items():
        g_chrom, g_pos = context_key[0], context_key[1]
        source_set = info.source
        if (not include_all_sources) and source_set != 'GERMLINE':
            continue
        if g_chrom == chrom and str(g_pos) == str(pos):
            continue
        if transcript is not None:
            # Protein positions only mean something within the transcript they were annotated on.
            context_transcript = getattr(info, 'trans_id', None)
            if context_transcript is None and len(context_key) > 2:
                context_transcript = context_key[2]
            if context_transcript != transcript:
                continue
        candidate_phase_state = getattr(info, 'phase_state', None)
        if candidate_phase_state is None:
            candidate_phase_state = variant_phase.get((g_chrom, g_pos), None)
        is_near = False
        g_interval = parse_interval(g_pos)
        if g_interval is None:
            continue
        if g_chrom == chrom and interval_distance(pos_interval[0], pos_interval[1], g_interval[0], g_interval[1]) <= max_distance:
            is_near = True
        if not is_near:
            continue

        if source_set in ('SOMATIC', 'RNA_EDIT'):
            thresholds = context_qc_thresholds.get(source_set, {})

            def to_float(value):
                if value in (None, 'NA', '.', './.', ''):
                    return None
                try:
                    return float(value)
                except (TypeError, ValueError):
                    return None

            t_depth = to_float(info.t_depth)
            t_alt_count = to_float(info.t_alt_count)
            tumor_vaf = to_float(info.tumor_vaf)
            min_depth = float(thresholds.get('min_depth', 0))
            min_alt_count = float(thresholds.get('min_alt_count', 0))
            min_vaf = float(thresholds.get('min_vaf', 0.0))
            fails_qc = (
                (min_depth > 0 and (t_depth is None or t_depth < min_depth)) or
                (min_alt_count > 0 and (t_alt_count is None or t_alt_count < min_alt_count)) or
                (min_vaf > 0 and (tumor_vaf is None or tumor_vaf < min_vaf))
            )
            if fails_qc:
                phasing_stats['skipped_context_qc_records'] += 1
                continue

        can_apply = should_apply_context_variant(primary_phase_state, candidate_phase_state)
        if can_apply:
            nearby_germlines[(g_chrom, g_pos)] = info
            phasing_stats['applied_context_records'] += 1
        elif candidate_phase_state is not None and candidate_phase_state.get('is_het', False) and \
                not candidate_phase_state.get('is_phased', False):
            phasing_stats['skipped_unphased_het_germline_context'] += 1
    nearby_germlines = dict(sorted(nearby_germlines.items()))
    if not nearby_germlines:
        nearby_germlines = None
    return nearby_germlines


######
# FUS
######


def normalize_junction_reading_frame(reading_frame):
    frame = str(reading_frame).strip().lower().replace('_', '-')
    if frame in ('inframe', 'in-frame', 'in-frame-fusion'):
        return 'in-frame'
    if frame in ('outframe', 'out-of-frame', 'outofframe', 'frameshift', 'out-frame'):
        return 'out-of-frame'
    return frame


# Arriba's confidence tiers, strongest first. A --fusion-confidence value is a floor, so 'medium' accepts
# high and medium. Arriba validates roughly 2/3 of high, 1/3 of medium and 5-10% of low calls against a
# genomic rearrangement, and the score already folds in read counts, split/discordant balance, anchor length,
# breakpoint distance and event type -- which raw read counts do not.
FUSION_CONFIDENCE_TIERS = ('high', 'medium', 'low')


def fusion_header_lines(input_):
    """Provenance for the fusion output header.

    The default acceptance criterion delegates to Arriba's confidence heuristic, so a change to that
    heuristic in a future Arriba release would silently change MuPeXI2's default behaviour. Arriba does not
    write its version into fusions.tsv, so it has to be supplied with --arriba-version; the criteria
    themselves are recorded automatically.
    """
    criteria = ['confidence>={}'.format(input_.fusion_confidence)]
    if input_.fusion_min_split_reads > 0:
        criteria.append('split_reads>={}'.format(input_.fusion_min_split_reads))
    if input_.fusion_min_discordant_mates > 0:
        criteria.append('discordant_mates>={}'.format(input_.fusion_min_discordant_mates))
    return [('ARRIBA', input_.arriba_version), ('FUSION_FILTER', format_fusion_criteria(criteria))]


def warn_on_loosened_fusion_confidence(confidence_tier, webserver):
    """Name Arriba's own validation rates whenever the default 'high' floor is relaxed."""
    if confidence_tier == 'medium':
        print_ifnot_webserver(
            '\tWARNING: --fusion-confidence medium accepts fusion calls that Arriba validates against\n'
            '\t         genomic rearrangements only ~1/3 of the time (high: ~2/3). Expect a higher\n'
            '\t         false-positive rate among fusion-derived peptides.', webserver)
    elif confidence_tier == 'low':
        print_ifnot_webserver(
            '\tWARNING: --fusion-confidence low accepts calls validated 5-10% of the time. Not\n'
            '\t         recommended outside exploratory analysis.', webserver)


def optional_field(row, column, default='-'):
    """A column's value for one row, or `default` where the column is absent or empty."""
    if column not in row.index:
        return default
    value = row[column]
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return default
    text = str(value).strip()
    return text if text else default


def format_fusion_criteria(criteria):
    """Render the acceptance criteria for a log line or the output header.

    The first criterion is the confidence tier and the rest are read thresholds, which are ORed with each
    other because Arriba accepts split-read-only evidence.
    """
    if not criteria:
        return 'none'
    if len(criteria) == 1:
        return criteria[0]
    return '{} AND ({})'.format(criteria[0], ' OR '.join(criteria[1:]))


def normalize_fusion_confidence(value):
    """Arriba's confidence as one of FUSION_CONFIDENCE_TIERS, or 'low' for anything unrecognised.

    An unreadable tier is treated as the weakest one so that it is only ever accepted by a user who explicitly
    asked for low confidence; it is never silently promoted into a stricter tier.
    """
    text = '' if value is None else str(value).strip().lower()
    return text if text in FUSION_CONFIDENCE_TIERS else 'low'


def accepted_confidence_tiers(minimum_tier):
    """The tiers a --fusion-confidence floor accepts, cumulatively."""
    return set(FUSION_CONFIDENCE_TIERS[:FUSION_CONFIDENCE_TIERS.index(minimum_tier) + 1])


def filter_fusion_calls(fus_df, confidence_tier, min_split_reads, min_discordant_mates, event_source,
                        webserver):
    """Apply the junction acceptance criteria and return (kept rows, human-readable description).

    The caller's own confidence tier is the only criterion applied by default, for both fusion and splicing
    input. MuPeXI2 adds no read floor of its own: Arriba's min_support and discordant_mates filters already
    bind upstream, and read counts are a proxy for expression rather than for truth. The read thresholds
    exist so a user can tighten, and the ones actually set are combined with OR, not AND -- Arriba treats
    split-read-only evidence as acceptable and discordant-only evidence as suspect, so requiring both would
    reject calls the caller considers valid.
    """
    applied = []
    if confidence_tier is not None:
        if 'confidence' in fus_df.columns:
            tiers = fus_df['confidence'].map(normalize_fusion_confidence)
            unreadable = sorted({str(raw).strip() for raw in fus_df['confidence']
                                 if normalize_fusion_confidence(raw) == 'low'
                                 and str(raw).strip().lower() != 'low'})
            if unreadable:
                print_ifnot_webserver(
                    '\tWARNING: unrecognised {} confidence value(s) {}; treated as low confidence'.format(
                        event_source, ', '.join(repr(value) for value in unreadable[:5])),
                    webserver)
            fus_df = fus_df[tiers.isin(accepted_confidence_tiers(confidence_tier))]
            applied.append('confidence>={}'.format(confidence_tier))
        else:
            print_ifnot_webserver(
                '\tWARNING: {} input has no "confidence" column, so --fusion-confidence cannot be applied. '
                'Only the read thresholds you set are used; by default that is no filtering at all.'.format(
                    event_source),
                webserver)

    # Only thresholds that are actually set take part; a threshold of 0 is "no floor", and ORing it in would
    # make every other threshold unreachable.
    read_masks = []
    if min_split_reads > 0:
        read_masks.append(fus_df['split_reads'] >= min_split_reads)
        applied.append('split_reads>={}'.format(min_split_reads))
    if min_discordant_mates > 0:
        read_masks.append(fus_df['discordant_mates'] >= min_discordant_mates)
        applied.append('discordant_mates>={}'.format(min_discordant_mates))
    if read_masks:
        combined = read_masks[0]
        for mask in read_masks[1:]:
            combined = combined | mask
        fus_df = fus_df[combined]

    return fus_df, format_fusion_criteria(applied)


def build_fusion_info(fusion_file, webserver, discarded_fusion_file=None, confidence_tier='high',
                      min_split_reads=0, min_discordant_mates=0, event_source='fusion'):
    fus_df = read_dataset(fusion_file, index_col=None)
    if discarded_fusion_file is not None:
        if os.path.exists(discarded_fusion_file):
            fus_df = pandas.concat([fus_df, read_dataset(discarded_fusion_file, index_col=None)], axis=0)
        else:
            print_ifnot_webserver(
                '\tWARNING: discarded fusion file not found ({}); continuing with --fusion-file only'.format(
                    discarded_fusion_file
                ),
                webserver
            )

    if 'gene1' in fus_df.columns and '#gene1' not in fus_df.columns:
        fus_df = fus_df.rename(columns={'gene1': '#gene1'})
    required_cols = ['#gene1', 'gene2', 'gene_id1', 'gene_id2', 'transcript_id1', 'transcript_id2',
                     'discordant_mates', 'split_reads1', 'split_reads2', 'reading_frame', 'site1', 'site2',
                     'breakpoint1', 'breakpoint2', 'peptide_sequence']
    missing_cols = [col for col in required_cols if col not in fus_df.columns]
    if missing_cols:
        sys.exit('ERROR: {} input is missing required Arriba-like column(s): {}'.format(
            event_source, ', '.join(missing_cols)))

    fus_df = fus_df.query('peptide_sequence.notna()', engine='python')  ### warning ###
    fus_df['split_reads'] = fus_df['split_reads1'] + fus_df['split_reads2']
    fus_df['reading_frame'] = fus_df['reading_frame'].map(normalize_junction_reading_frame)

    calls_before_filter = len(fus_df)
    fus_df, filter_description = filter_fusion_calls(
        fus_df, confidence_tier=confidence_tier, min_split_reads=min_split_reads,
        min_discordant_mates=min_discordant_mates, event_source=event_source, webserver=webserver)
    print_ifnot_webserver('\t\t{} calls: {} of {} coding calls accepted [{}]'.format(
        event_source, len(fus_df), calls_before_filter, filter_description), webserver)

    fus_info = []  # empty list
    accepted_reading_frames = []
    # Creating named tuple
    Fusion_Info = namedtuple('Fusion_info',
                             ['fusion_id', 'gene_id1', 'gene_id2', 'trans_id1', 'trans_id2',
                              'junction_coverage', 'spanning_coverage', 'reading_frame',
                              'sites', 'breakpoints', 'protein_sequence', 'left_breakpoint_distance', 'symbols',
                              'normal_peptide', 'mismatches', 'event_source', 'confidence', 'fusion_type'])

    fus_transcript_info = defaultdict(dict)
    protein_positions = defaultdict(lambda: defaultdict(dict))

    for index, row in fus_df.iterrows():

        protein_sequence = str(row['peptide_sequence']).strip()
        reading_frame = row['reading_frame']

        if '|' not in protein_sequence:
            continue
        pipe_pos = protein_sequence.find('|')
        pipe_at_left_edge = pipe_pos == 0
        pipe_at_right_edge = pipe_pos == len(protein_sequence) - 1
        if pipe_at_right_edge:
            continue
        if reading_frame == 'in-frame' and pipe_at_left_edge:
            continue

        geneID1 = row['gene_id1']
        geneID2 = row['gene_id2']
        transID1 = row['transcript_id1']
        transID2 = row['transcript_id2']
        # Junction reads are the split reads crossing the breakpoint; spanning reads are the discordant mates
        # spanning it. These two were assigned the other way round, so both output columns were mislabelled.
        junction_coverage = row['split_reads']
        spanning_coverage = row['discordant_mates']
        confidence = normalize_fusion_confidence(row['confidence']) if 'confidence' in fus_df.columns else '-'
        fusion_type = optional_field(row, 'type')
        sites = '{}|{}'.format(row['site1'], row['site2'])
        breakpoints = '{}|{}'.format(row['breakpoint1'], row['breakpoint2'])
        normal_peptide = None
        mismatches = None

        left_breakpoint_distance = ''

        symbols = '{}|{}'.format(row['#gene1'], row['gene2'])

        fusion_id = '{}_{}'.format(symbols, breakpoints)

        fus_info.append(Fusion_Info(fusion_id, geneID1, geneID2, transID1, transID2,
                                    junction_coverage, spanning_coverage, reading_frame,
                                    sites, breakpoints, protein_sequence, left_breakpoint_distance, symbols,
                                    normal_peptide, mismatches, event_source, confidence, fusion_type))
        accepted_reading_frames.append(reading_frame)

        fus_transcript_info[fusion_id].setdefault('{}|{}'.format(geneID1, geneID2), []).append([transID1, transID2])

    if not fus_info:
        print_ifnot_webserver('\nNO RELEVANT FUSIONS found', webserver=webserver)

    fus_counter = pandas.Series(accepted_reading_frames).value_counts().to_dict()

    return fus_info, fus_transcript_info, fus_counter


"""
MuPeX
"""


def reference_peptide_extraction(proteome_reference, peptide_length, tmp_dir, webserver, keep_tmp, file_prefix, outdir,
                                 config_file):
    print_ifnot_webserver('\tExtracting all possible peptides from reference', webserver)
    reference_peptides = set()
    reference_peptide_count = 0
    reference_peptide_file_names = defaultdict(dict)  # empty dictionary

    # loop trough the proteome reference and chop up in all peptides
    for length in peptide_length:
        # check if peptide references are stated in config file
        reference_peptide_file_path = config_parse(config_file, 'References', 'pep' + str(length))
        # Create peptide reference file if not stated in the config file
        if not reference_peptide_file_path is None:
            print_ifnot_webserver('\t\tPeptide reference file of {} aa are stated in config file'.format(length),
                                  webserver)
            reference_peptide_file_names[length] = reference_peptide_file_path
            with open(reference_peptide_file_path) as f:
                for line in f.readlines():
                    reference_peptides.add(line.strip())
                    reference_peptide_count += 1
        else:
            reference_length_peptides = set()
            print_ifnot_webserver('\t\tPeptides of {} aa are being extracted'.format(length), webserver)
            reference_peptides_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
            for geneID in proteome_reference:
                for transID in proteome_reference[geneID]:
                    aa_sequence = proteome_reference[geneID][transID]
                    peptide_list = chopchop(aa_sequence, length)
                    for pep in peptide_list:
                        if not len(pep) == length:
                            continue
                        if '*' in pep:
                            continue
                        if 'X' in pep:
                            continue
                        if 'U' in pep:
                            continue
                        reference_peptide_count += 1
                        reference_length_peptides.add(pep)
                        reference_peptides.add(pep)
            reference_peptides_file.write(str.encode('{}\n'.format('\n'.join(reference_length_peptides))))
            reference_peptides_file.close()
            reference_peptide_file_names[length] = reference_peptides_file

    ReferencePetideCounters = namedtuple('reference_peptide_counters', ['total_peptide_count', 'unique_peptide_count'])
    reference_peptide_counters = ReferencePetideCounters(reference_peptide_count, len(reference_peptides))

    keep_temp_file(keep_tmp, 'txt', reference_peptide_file_names, file_prefix, outdir, peptide_length,
                   'reference_peptide')

    return reference_peptides, reference_peptide_counters, reference_peptide_file_names


def chopchop(aaSeq, peptide_length, mut_type='SNV', reading_frame='in-frame'):
    if mut_type == 'SNV':
        peptides = []
        for i in range(len(aaSeq)):
            pep = aaSeq[i:i + peptide_length]
            if len(pep) < peptide_length:
                break
            peptides.append(pep)

    elif mut_type == 'FUS':

        if reading_frame == 'in-frame':
            pep_range = peptide_length - 1
        elif reading_frame == 'out-of-frame':
            pep_range = len(aaSeq) - 1
        else:
            sys.exit('reading_frame argument must be either in-frame or out-of-frame')

        if '|' in aaSeq:
            peptides = []
            breakpoint_pos = aaSeq.find('|')
            if reading_frame == 'out-of-frame' and breakpoint_pos == 0:
                downstream_sequence = aaSeq.replace('|', '')
                for i in range(len(downstream_sequence)):
                    pep = downstream_sequence[i:i + peptide_length]
                    if len(pep) < peptide_length:
                        break
                    peptides.append('|' + pep)
                return peptides

            for i in range(pep_range):

                pep_start = (breakpoint_pos - (peptide_length - i - 1))

                if i < peptide_length - 1:
                    pep_end = breakpoint_pos + i + 2
                else:
                    pep_end = breakpoint_pos + i + 1

                fus_seq_i = aaSeq[pep_start:pep_end]

                if len(fus_seq_i.replace('|', '')) != peptide_length:
                    continue

                peptides.append(fus_seq_i)
        else:
            warnings.warn('Fusion protein sequence must have | as a breakpoint symbol')
    else:
        sys.exit('mut_type argument should be either SNV or FUS')

    return peptides


def _run_single_k_task(p_length, vep_info, proteome_reference, genome_reference, reference_peptides,
                       reference_peptide_file_names, fasta_file_name, peptide_match, tmp_dir, webserver,
                       print_mismatch, num_mismatches, superpeptides):
    p_peptide_count, p_normal_match_count, p_removal_count = 0, 0, 0
    p_peptide_info = defaultdict(dict)
    p_fasta_printout = defaultdict(dict) if not fasta_file_name is None else None
    p_pepmatch_file_names = defaultdict(dict)
    mutated_peptides_missing_normal = set()
    last_mutation_info = None

    for mutation_info in vep_info:
        last_mutation_info = mutation_info
        intermediate_peptide_counters = {'mutation_peptide_count': 0, 'mutation_normal_match_count': 0,
                                         'peptide_removal_count': 0}
        peptide_sequence_info = mutation_sequence_creation(mutation_info, proteome_reference, genome_reference,
                                                           p_length, superpeptides)
        if peptide_sequence_info is not None:
            peptide_sequence_info_list = peptide_sequence_info if isinstance(peptide_sequence_info, list) else [peptide_sequence_info]
            for psi in peptide_sequence_info_list:
                if p_fasta_printout is not None:
                    p_fasta_printout = long_peptide_fasta_creation(psi, mutation_info, p_fasta_printout)
                normpeps = chopchop(psi.chop_normal_sequence, p_length)
                mutpeps = chopchop(psi.mutation_sequence, p_length)
                peptide_mutation_position = peptide_mutation_position_annotation(
                    mutpeps, psi.mutation_position, p_length)
                p_peptide_info, intermediate_peptide_counters = peptide_selection(
                    normpeps, mutpeps, peptide_mutation_position, intermediate_peptide_counters,
                    psi, p_peptide_info, mutation_info, p_length, reference_peptides)
                mutated_peptides_missing_normal = normal_peptide_identification(
                    p_peptide_info, mutated_peptides_missing_normal, mutpeps, mutation_info)

        p_peptide_count += intermediate_peptide_counters['mutation_peptide_count']
        p_normal_match_count += intermediate_peptide_counters['mutation_normal_match_count']
        p_removal_count += intermediate_peptide_counters['peptide_removal_count']

    if last_mutation_info is not None:
        p_peptide_info, p_pepmatch_file_names = normal_peptide_correction(
            mutated_peptides_missing_normal, last_mutation_info, p_length, reference_peptide_file_names,
            p_peptide_info, peptide_match, tmp_dir, p_pepmatch_file_names, webserver, print_mismatch,
            num_mismatches)

    return {
        'p_length': p_length,
        'peptide_info': p_peptide_info,
        'peptide_count': p_peptide_count,
        'normal_match_count': p_normal_match_count,
        'removal_count': p_removal_count,
        'fasta_printout': p_fasta_printout,
        'pepmatch_file_name': None if p_pepmatch_file_names.get(p_length, None) is None else
        (p_pepmatch_file_names[p_length] if isinstance(p_pepmatch_file_names[p_length], str)
         else p_pepmatch_file_names[p_length].name),
    }


def peptide_extraction(peptide_lengths, vep_info, proteome_reference, genome_reference, reference_peptides,
                       reference_peptide_file_names, fasta_file_name, peptide_match, tmp_dir, webserver, print_mismatch,
                       keep_tmp, file_prefix, outdir, num_mismatches, superpeptides=False, parallel_k=False):
    print_ifnot_webserver('\tPeptide extraction begun', webserver)
    peptide_count, normal_match_count, removal_count = 0, 0, 0
    peptide_info = defaultdict(dict)  # empty dictionary
    fasta_printout = defaultdict(dict) if not fasta_file_name is None else None
    pepmatch_file_names = defaultdict(dict)  # empty dictionary
    reference_peptide_file_paths = {}
    for k, v in reference_peptide_file_names.items():
        reference_peptide_file_paths[k] = v if isinstance(v, str) else v.name

    if parallel_k and len(peptide_lengths) > 1:
        detected_cpus = os.cpu_count() or 1
        requested_workers = len(peptide_lengths)
        print_ifnot_webserver(
            '\tparallel-k requested: k_count={} detected_cpus={}'.format(
                requested_workers, detected_cpus),
            webserver
        )
        if detected_cpus < requested_workers:
            sys.exit(
                'ERROR: --parallel-k true requires >= {} CPUs for k-length set {}, but detected {} CPUs. '
                'Either request more CPUs or disable --parallel-k.'.format(
                    requested_workers, peptide_lengths, detected_cpus
                )
            )
        max_workers = min(requested_workers, detected_cpus)
        futures = []
        with ProcessPoolExecutor(max_workers=max_workers) as executor:
            for p_length in peptide_lengths:
                futures.append(executor.submit(
                    _run_single_k_task, p_length, vep_info, proteome_reference, genome_reference,
                    reference_peptides, reference_peptide_file_paths, fasta_file_name, peptide_match, tmp_dir,
                    webserver, print_mismatch, num_mismatches, superpeptides))
            single_results = [f.result() for f in as_completed(futures)]
        single_results = sorted(single_results, key=lambda x: x['p_length'])
    else:
        single_results = [_run_single_k_task(
            p_length, vep_info, proteome_reference, genome_reference, reference_peptides,
            reference_peptide_file_paths, fasta_file_name, peptide_match, tmp_dir, webserver, print_mismatch,
            num_mismatches, superpeptides) for p_length in peptide_lengths]

    for res in single_results:
        for mutpep, norm_map in res['peptide_info'].items():
            peptide_info[mutpep].update(norm_map)
        peptide_count += res['peptide_count']
        normal_match_count += res['normal_match_count']
        removal_count += res['removal_count']
        if fasta_printout is not None and res['fasta_printout'] is not None:
            fasta_printout.update(res['fasta_printout'])
        pepmatch_file_names[res['p_length']] = res['pepmatch_file_name']

    # Create and fill counter named-tuple
    PeptideCounters = namedtuple('peptide_counters', ['peptide_count', 'normal_match_count', 'removal_count'])
    peptide_counters = PeptideCounters(peptide_count, normal_match_count, removal_count)

    keep_temp_file(keep_tmp, 'txt', pepmatch_file_names, file_prefix, outdir, peptide_lengths, 'pepmatch')

    return peptide_info, peptide_counters, fasta_printout, pepmatch_file_names


##### VERY BAD DESCISION, BETTER REDO DICT OF DICTS STRUCTURE AND STORE NORM PEPTIDE WITHIN A NAMED TUPLE
def unlist_dict_of_dicts(dicti):
    for key, value in dicti.items():
        for key2, value2 in value.items():

            if isinstance(value2[0], list):
                dicti[key][key2][0] = dicti[key][key2][0][0]
                print('w', key2, value2[0])
    return dicti


def fusion_call_rank(fusion_info_tuple):
    """Sort key for choosing between fusion calls that produce the same peptide: smaller is better."""
    confidence = getattr(fusion_info_tuple, 'confidence', '-')
    tier = FUSION_CONFIDENCE_TIERS.index(confidence) if confidence in FUSION_CONFIDENCE_TIERS else len(
        FUSION_CONFIDENCE_TIERS)

    def as_int(value):
        try:
            return int(value)
        except (TypeError, ValueError):
            return 0

    return (tier,
            -as_int(fusion_info_tuple.junction_coverage),
            -as_int(fusion_info_tuple.spanning_coverage),
            str(fusion_info_tuple.fusion_id))


def fusion_call_outranks(candidate, incumbent):
    return fusion_call_rank(candidate) < fusion_call_rank(incumbent)


def fusion_peptide_extraction(peptide_lengths, fus_info, fasta_file_name, reference_peptide_file_names,
                              tmp_dir, keep_tmp, file_prefix, webserver, num_mismatches,
                              peptide_match, print_mismatch, outdir):
    print_ifnot_webserver('\tFusion Peptide extraction begun', webserver)
    peptide_info = defaultdict(dict)  # empty dictionary
    fasta_printout = defaultdict(dict) if not fasta_file_name is None else None
    pepmatch_file_names = defaultdict(dict)  # empty dictionary

    for p_length in peptide_lengths:
        print_ifnot_webserver('\t\tFusion Peptides of {} aa are being extracted'.format(p_length), webserver)

        for fusion_info_i in fus_info:
            protein_sequence = fusion_info_i.protein_sequence.replace('*', '').replace('?', '').upper()

            peptides = chopchop(aaSeq=protein_sequence, peptide_length=p_length,
                                mut_type='FUS', reading_frame=fusion_info_i.reading_frame)

            for pep in peptides:
                left_breakpoint_dis = pep.find('|')
                pep = pep.replace('|', '')

                fusion_info_i = fusion_info_i._replace(left_breakpoint_distance=left_breakpoint_dis)

                # Distinct fusion calls can yield the same peptide -- most often two different gene pairs at
                # one breakpoint, which no caller-side filter would collapse. The output must carry each
                # peptide once, so keep the best-supported call rather than whichever happened to be read
                # last, and break remaining ties on the id so a rerun reports the same one.
                existing = peptide_info.get(pep, {}).get(pep)
                if existing is None or fusion_call_outranks(fusion_info_i, existing):
                    peptide_info[pep] = {pep: fusion_info_i}

                fasta_printout[
                    f'>DTU_FUSION_{fusion_info_i.fusion_id}_length={p_length}_LBD={left_breakpoint_dis}'] = pep

        peptide_info, pepmatch_file_names = normal_peptide_correction(
            mutated_peptides_missing_normal=set(peptide_info.keys()),
            mutation_info=fus_info,
            peptide_length=p_length,
            reference_peptide_file_names=reference_peptide_file_names,
            peptide_info=peptide_info,
            peptide_match=peptide_match, tmp_dir=tmp_dir,
            pepmatch_file_names=pepmatch_file_names,
            webserver=webserver, print_mismatch=print_mismatch,
            num_mismatches=num_mismatches,
            mode='FUS')

    peptide_info = unlist_dict_of_dicts(peptide_info)

    keep_temp_file(keep_tmp, 'txt', pepmatch_file_names, file_prefix, outdir, peptide_lengths, 'pepmatch')
    peptide_counters = len(peptide_info)

    return peptide_info, peptide_counters, fasta_printout, pepmatch_file_names


# peptide_extraction
def mutation_sequence_creation(mutation_info, proteome_reference, genome_reference, peptide_length, superpeptides=False):
    if mutation_info.mutation_consequence == 'missense_variant':
        peptide_sequence_info = missense_variant_peptide(proteome_reference, mutation_info, peptide_length,
                                                         PeptideSequenceInfo, superpeptides)
    elif mutation_info.mutation_consequence == 'inframe_insertion':
        peptide_sequence_info = insertion_peptide(proteome_reference, mutation_info, peptide_length,
                                                  PeptideSequenceInfo)
    elif mutation_info.mutation_consequence == 'inframe_deletion':
        peptide_sequence_info = deletion_peptide(proteome_reference, mutation_info, peptide_length, PeptideSequenceInfo)
    elif mutation_info.mutation_consequence == 'frameshift_variant':
        peptide_sequence_info = frame_shift_peptide(genome_reference, proteome_reference, mutation_info, peptide_length,
                                                    PeptideSequenceInfo)
    else:
        peptide_sequence_info = None

    return peptide_sequence_info


# missense_variant_peptide
ContextEdit = namedtuple('context_edit', ['start', 'end', 'alt', 'source', 'mutation_id'])


# missense_variant_peptide
def resolve_context_edits(nearby_germlines, lower_index, window_length, primary_prot_pos, primary_prot_end=None):
    """Turn the context variants of a primary into edits of its long-peptide window.

    Coordinates are 0-based window coordinates: normal_sequence[start:end] becomes alt. Residue p of the
    protein sits at window index p - 1 - lower_index. A context is dropped unless its whole effect fits inside
    the window, and never replaces a residue the primary mutation changes (primary_prot_pos..primary_prot_end,
    a range for an MNV that spans two codons).
    """
    primary_prot_end = primary_prot_pos if primary_prot_end is None else primary_prot_end
    edits = []
    if not nearby_germlines:
        return edits
    for key, info in sorted(nearby_germlines.items()):
        ref_start = getattr(info, 'ref_start', None)
        ref_end = getattr(info, 'ref_end', None)
        alt_aa = getattr(info, 'alt_aa', None)
        if ref_start is None or ref_end is None or alt_aa is None:
            # A context without resolved protein coordinates can only be read as a single-residue substitution.
            if info.consequence != 'missense_variant' or not str(info.protein_pos).isdigit():
                continue
            ref_start = ref_end = int(info.protein_pos)
            alt_aa = info.aa_change.split('/')[-1]
        ref_length = ref_end - ref_start + 1
        if ref_length > 0 and ref_start <= primary_prot_end and ref_end >= primary_prot_pos:
            # A context must never take the place of a primary residue: the peptide would then carry the
            # context change alone while still being reported as the primary mutation's peptide. Two variants
            # in one codon cannot be combined from VEP's per-variant amino acids either, and an MNV primary
            # already spells out the tumour haplotype of every base it covers.
            continue
        if len(alt_aa) != max(ref_length, 0) and info.source != 'GERMLINE':
            # Length-changing context is only implemented for germline variants (see missense_variant_peptide).
            continue
        start = ref_start - 1 - lower_index
        end = start + max(ref_length, 0)
        if start < 0 or end > window_length:
            continue
        edits.append(ContextEdit(start, end, alt_aa, info.source, info.mutation_id))

    accepted = []
    last_end = -1
    for edit in sorted(edits, key=lambda e: (e.start, e.end)):
        if edit.start < last_end:
            # Two context variants touching the same residues cannot be combined reliably.
            continue
        accepted.append(edit)
        last_end = max(last_end, edit.end)
    return accepted


# missense_variant_peptide
def apply_window_edits(sequence, edits):
    """Apply non-overlapping, position-sorted edits to a sequence.

    Returns the edited sequence and, per edit, the 1-based position its first residue got in it, so that a
    context keeps its reported position when another context changed the residue count before it.
    """
    pieces = []
    positions = []
    cursor = 0
    length = 0
    for edit in edits:
        pieces.append(sequence[cursor:edit.start])
        length += edit.start - cursor
        positions.append(length + 1)
        pieces.append(edit.alt)
        length += len(edit.alt)
        cursor = edit.end
    pieces.append(sequence[cursor:])
    return ''.join(pieces), positions


# peptide_extraction > mutation_sequence_creation
def missense_variant_peptide(proteome_reference, mutation_info, peptide_length, PeptideSequenceInfo, superpeptides=False):
    asserted_proteome = reference_assertion(proteome_reference, mutation_info, reference_type='proteome')
    aaseq = asserted_proteome[0]
    index = index_creator(mutation_info.prot_pos, peptide_length, aaseq, cdna_pos_start=None, index_type='amino_acid',
                          codon=None, frame_type=None)
    normal_sequence = aaseq[index.lower_index:index.higher_index]
    primary_index = index.mutation_peptide_position - 1
    base_mutation_sequence = normal_sequence[:primary_index] + mutation_info.aa_mut + \
        normal_sequence[primary_index + 1:]
    consequence = 'M'
    relative_germline_positions = None
    relative_context_sources = None

    primary_prot_end = int(mutation_info.prot_pos)
    if mutation_info.prot_pos_to is not None and str(mutation_info.prot_pos_to).strip().isdigit():
        primary_prot_end = max(primary_prot_end, int(mutation_info.prot_pos_to))
    context_edits = resolve_context_edits(mutation_info.nearby_germlines, index.lower_index, len(normal_sequence),
                                          int(mutation_info.prot_pos), primary_prot_end)
    primary_edit = ContextEdit(primary_index, primary_index + 1, mutation_info.aa_mut, 'PRIMARY', None)
    all_edits = sorted(context_edits + [primary_edit], key=lambda e: (e.start, e.end))
    mutation_sequence, edit_positions = apply_window_edits(normal_sequence, all_edits)
    mutation_position = index.mutation_peptide_position
    if context_edits:
        relative_germline_positions = []
        relative_context_sources = []
        for edit, position in zip(all_edits, edit_positions):
            if edit.source == 'PRIMARY':
                # A germline inframe indel before the primary moves it within the long peptide.
                mutation_position = position
                continue
            if edit.source == 'GERMLINE':
                relative_germline_positions.append(position)
            relative_context_sources.append((position, edit.source, edit.mutation_id))

    # The normal sequence is chopped in step with the mutated one, so a context that changes the residue count
    # (a germline inframe indel) has to be applied to it as well; germline residues are the patient's own.
    # Length-changing somatic / RNA-edit context is not applied at all (resolve_context_edits drops it): its
    # residues are not part of any normal peptide, so there would be nothing to pair the mutant peptide with.
    length_changing_edits = [edit for edit in context_edits if len(edit.alt) != edit.end - edit.start]
    if length_changing_edits:
        chop_normal_sequence, _ = apply_window_edits(normal_sequence, length_changing_edits)
    else:
        chop_normal_sequence = normal_sequence

    base_info = PeptideSequenceInfo(normal_sequence, base_mutation_sequence, normal_sequence,
                                    index.mutation_peptide_position, consequence, None, None)
    context_info = PeptideSequenceInfo(chop_normal_sequence, mutation_sequence, normal_sequence,
                                       mutation_position, consequence, relative_germline_positions,
                                       relative_context_sources)
    has_non_germline_context = False
    if relative_context_sources is not None:
        has_non_germline_context = any([src in ('SOMATIC', 'RNA_EDIT') for _, src, _ in relative_context_sources])
    if superpeptides and has_non_germline_context and mutation_sequence != base_mutation_sequence:
        return [base_info, context_info]
    return context_info if mutation_sequence != base_mutation_sequence else base_info


# peptide_extraction > mutation_sequence_creation
def insertion_peptide(proteome_reference, mutation_info, peptide_length, PeptideSequenceInfo):
    asserted_proteome = reference_assertion(proteome_reference, mutation_info, reference_type='proteome')
    aaseq = asserted_proteome[0]
    index = index_creator(mutation_info.prot_pos, peptide_length, aaseq, cdna_pos_start=None, index_type='amino_acid',
                          codon=None, frame_type=None)
    normal_sequence = aaseq[index.lower_index:index.higher_index]
    relative_germline_positions = None
    relative_context_sources = None

    if mutation_info.aa_normal == '-':
        mutation_sequence = normal_sequence[:index.mutation_peptide_position] + \
                            mutation_info.aa_mut + normal_sequence[index.mutation_peptide_position:]
    else:
        mutation_sequence = normal_sequence[
                            :index.mutation_peptide_position - 1] + \
                            mutation_info.aa_mut + normal_sequence[index.mutation_peptide_position:]

    chop_normal_sequence = '-' * len(mutation_sequence)
    insertion_range = '{}:{}'.format(index.mutation_peptide_position,
                                     index.mutation_peptide_position + len(mutation_info.aa_mut))
    consequence = 'I'

    # Return long peptide (created) and information
    return PeptideSequenceInfo(chop_normal_sequence, mutation_sequence, normal_sequence, insertion_range, consequence,
                               relative_germline_positions, relative_context_sources)


# peptide_extraction > mutation_sequence_creation
def deletion_peptide(proteome_reference, mutation_info, peptide_length, PeptideSequenceInfo):
    asserted_proteome = reference_assertion(proteome_reference, mutation_info, reference_type='proteome')
    aaseq = asserted_proteome[0]
    index = index_creator(mutation_info.prot_pos, peptide_length, aaseq, cdna_pos_start=None, index_type='amino_acid',
                          codon=None, frame_type=None)
    normal_sequence = aaseq[index.lower_index:index.higher_index]
    relative_germline_positions = None
    relative_context_sources = None

    if mutation_info.aa_mut == '-':
        mutation_sequence = normal_sequence[:index.mutation_peptide_position - 1] + normal_sequence[
                                                                                    index.mutation_peptide_position:]
    else:
        mutation_sequence = normal_sequence[
                            :index.mutation_peptide_position - 1] + \
                            mutation_info.aa_mut + normal_sequence[index.mutation_peptide_position +
                                                                   len(mutation_info.aa_mut):]

    chop_normal_sequence = '-' * len(mutation_sequence)
    consequence = 'D'

    # Return long peptide (created) and information
    return PeptideSequenceInfo(chop_normal_sequence, mutation_sequence, normal_sequence,
                               index.mutation_peptide_position - 1, consequence, relative_germline_positions,
                               relative_context_sources)


# peptide_extraction > mutation_sequence_creation
def frame_shift_peptide(genome_reference, proteome_reference, mutation_info, peptide_length, PeptideSequenceInfo):
    asserted_genome = reference_assertion(genome_reference, mutation_info, reference_type='genome')
    asserted_proteome = reference_assertion(proteome_reference, mutation_info, reference_type='proteome')
    seq = asserted_genome[0]
    cdna_pos_start = asserted_genome[1]
    cdna_pos_end = asserted_genome[2]
    aaseq = asserted_proteome[0]

    aa_index = index_creator(mutation_info.prot_pos, peptide_length, aaseq, cdna_pos_start=None,
                             index_type='amino_acid', codon=None, frame_type=None)
    normal_sequence = aaseq[aa_index.lower_index:aa_index.higher_index]
    relative_germline_positions = None
    relative_context_sources = None

    if mutation_info.codon_mut.islower():  # frame shift deletion
        n_index = index_creator(mutation_info.prot_pos, peptide_length, aaseq, mutation_info.codon_normal,
                                cdna_pos_start, index_type='nucleotide', frame_type=None)
        mutation_sequence = seq[
                            n_index.lower_index:n_index.cdna_codon_position] + \
                            mutation_info.codon_mut.lower() + seq[n_index.cdna_codon_position + 3:]
    else:  # frame shift insertion
        n_index = index_creator(mutation_info.prot_pos, peptide_length, aaseq, mutation_info.codon_mut, cdna_pos_start,
                                index_type='nucleotide', frame_type='frameshift_insertion')
        new_codon = re.search(r'([A-Z]+)', mutation_info.codon_mut).group(1).strip()
        if mutation_info.codon_normal == '-':
            mutation_sequence = seq[n_index.lower_index - 3:cdna_pos_start] + new_codon.lower() + seq[cdna_pos_end - 1:]
        else:
            mutation_sequence = seq[n_index.lower_index:cdna_pos_start] + new_codon.lower() + seq[cdna_pos_end - 1:]

    detect_stop_codon(mutation_sequence, mutation_info)

    # BIO PYTHON:
    # ignore biopython warnings (as we intentionally create sequences not multiple by three)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', BiopythonWarning)
        # When mutation sequence is obtained, translate the sequence using biopython
        dna_sequence = Seq(mutation_sequence)  # , generic_dna)
        mutation_aaseq = str(dna_sequence.translate(to_stop=True))

    chop_normal_sequence = '-' * len(mutation_aaseq)
    consequence = 'F'
    frameshift_range = '{}:{}'.format(aa_index.mutation_peptide_position, len(mutation_aaseq))

    # Return long peptides and information
    return PeptideSequenceInfo(chop_normal_sequence, mutation_aaseq, normal_sequence, frameshift_range, consequence,
                               relative_germline_positions, relative_context_sources)


# peptide_extraction > mutation_sequence_creation > frame_shift_peptide
def detect_stop_codon(mutation_sequence, mutation_info):
    # check if the mutation generates a stop-codon
    pos = 1
    for nucleotide in mutation_sequence:
        # find the mutation - annotated with lowercase
        if nucleotide.islower():
            for i in [0, 1, 2]:
                # i identify if codon is within the reading frame
                codon_value = float(pos + i - 3) / 3
                if codon_value.is_integer():
                    codon = mutation_sequence[pos + i - 3: pos + i]
                    # see if the codon is a stop codon
                    if codon.upper() in ['TAA', 'TAG', 'TGA']:
                        print(
                            '\t\tNOTE:\tFrameshift mutation {}/{} in {} is generating the stop codon '
                            '{}\n\t\t\tNo peptides generated from this mutation'.format(
                                mutation_info.aa_normal, mutation_info.aa_mut, mutation_info.trans_id, codon))
        pos = pos + 1


# peptide_extraction
def long_peptide_fasta_creation(peptide_sequence_info, mutation_info, fasta_printout):
    header = '>DTU|{trans_id}_{pos}|{cons}_{mut_change}'.format(cons=peptide_sequence_info.consequence,
                                                                pos=mutation_info.pos,
                                                                mut_change=mutation_info.aa_normal +
                                                                           str(peptide_sequence_info.mutation_position)
                                                                           + mutation_info.aa_mut,
                                                                trans_id=mutation_info.trans_id)
    seq = peptide_sequence_info.mutation_sequence
    fasta_printout[header] = seq

    return fasta_printout


# peptide_extraction
def peptide_mutation_position_annotation(mutpeps, long_peptide_position, peptide_length):
    peptide_mutation_positions = []
    for i in range(len(mutpeps)):
        if type(long_peptide_position) is int:
            pep_mut_pos = long_peptide_position - i
        else:
            start = int(long_peptide_position.split(':')[0])
            end = int(long_peptide_position.split(':')[1])
            final_end = (end - i) if (end - i) < peptide_length else peptide_length
            final_start = (start - i) if (start - i) > 0 else 1
            pep_mut_pos = '{}:{}'.format(int(final_start), int(final_end))
        peptide_mutation_positions.append(pep_mut_pos)
    return peptide_mutation_positions


# peptide_extraction
def peptide_selection(normpeps, mutpeps, peptide_mutation_position, intermediate_peptide_counters,
                      peptide_sequence_info, peptide_info, mutation_info, p_length, reference_peptides):
    if len(peptide_sequence_info.mutation_sequence) < p_length:
        print('\t\tNOTE:\tMutation peptide sequence {} length is smaller than defined peptide length {}'.format(
            peptide_sequence_info.mutation_sequence, p_length))

    for normpep, mutpep, mutpos in zip(normpeps, mutpeps, peptide_mutation_position):
        if '*' in normpep or '*' in mutpep:  # removing peptides from pseudogenes including a *
            intermediate_peptide_counters['peptide_removal_count'] += 1
            continue
        if 'X' in normpep or 'X' in mutpep:
            intermediate_peptide_counters['peptide_removal_count'] += 1
            continue
        if 'U' in normpep or 'U' in mutpep:  # removing peptides with U - non normal AA
            intermediate_peptide_counters['peptide_removal_count'] += 1
            continue
        if peptide_sequence_info.consequence == 'M' and (int(mutpos) < 1 or int(mutpos) > p_length):
            # The peptide does not cover the primary mutation. A germline inframe insertion applied as context
            # lengthens the long peptide, and the peptides beyond the primary are self peptides.
            intermediate_peptide_counters['peptide_removal_count'] += 1
            continue
        if mutpep in reference_peptides:  # Counting peptides matching a 100 % normal - Not removing
            intermediate_peptide_counters['mutation_normal_match_count'] += 1
        intermediate_peptide_counters['mutation_peptide_count'] += 1

        pep_match_info = None  # empty variable
        #### check and annotate if the germline mutation,in case its there, is inside of the chopped peptide
        has_germline = 'No'
        germline_positions = []
        context_source_counts = {'S': 0, 'G': 0, 'R': 0}
        context_type_list = []
        context_id_list = []
        if peptide_sequence_info.consequence == 'M':
            # Window of the long peptide that this chopped peptide covers, in 1-based long-peptide
            # coordinates. The primary sits at mutation_position, which a length-changing context can move.
            start_pos = int(peptide_sequence_info.mutation_position) - int(mutpos) + 1
            end_pos = start_pos + p_length - 1
        if peptide_sequence_info.relative_germline_positions is not None:
            if len(peptide_sequence_info.relative_germline_positions) > 0:
                for germ_pos in peptide_sequence_info.relative_germline_positions:
                    if germ_pos >= start_pos and germ_pos <=end_pos:
                        has_germline = 'Yes'
                        germline_positions.append(germ_pos - start_pos + 1)
        if peptide_sequence_info.relative_context_sources is not None:
            for context_pos, context_source, context_mutation_id in peptide_sequence_info.relative_context_sources:
                if context_pos >= start_pos and context_pos <= end_pos:
                    if context_source == 'GERMLINE':
                        context_source_counts['G'] += 1
                        context_type_list.append('G')
                    elif context_source == 'SOMATIC':
                        context_source_counts['S'] += 1
                        context_type_list.append('S')
                    elif context_source == 'RNA_EDIT':
                        context_source_counts['R'] += 1
                        context_type_list.append('R')
                    context_id_list.append(context_mutation_id)
        superpeptide = 'Yes' if (context_source_counts.get('S', 0) + context_source_counts.get('R', 0)) > 0 else 'No'
        context_mutation_types = ':'.join(context_type_list) if len(context_type_list) > 0 else 'NA'
        context_mutation_ids = ':'.join(context_id_list) if len(context_id_list) > 0 else 'NA'


        # fill dictionary
        peptide_info[mutpep][normpep] = [mutation_info, peptide_sequence_info, mutpos, pep_match_info, has_germline,
                                         germline_positions, context_source_counts, superpeptide,
                                         context_mutation_types, context_mutation_ids]

    return peptide_info, intermediate_peptide_counters


# peptide_extraction
def normal_peptide_identification(peptide_info, mutated_peptides_missing_normal, mutpeps, mutation_info):
    if not mutation_info.mutation_consequence == 'missense_variant':
        for mutpep in mutpeps:
            if mutpep in peptide_info:  # check that mutated peptide is in the final dictionary of wanted peptides
                mutated_peptides_missing_normal.add(mutpep)
    return mutated_peptides_missing_normal


# peptide_extraction
def normal_peptide_correction(mutated_peptides_missing_normal, mutation_info, peptide_length,
                              reference_peptide_file_names, peptide_info, peptide_match, tmp_dir, pepmatch_file_names,
                              webserver, print_mismatch, num_mismatches, mode='SNV'):
    """
    make 
    """

    # write input file
    mutpeps_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
    mutpeps_file.write(str.encode('{}\n'.format('\n'.join(mutated_peptides_missing_normal))))
    mutpeps_file.close()

    pepmatch_file = run_peptide_match(mutpeps_file, peptide_length, peptide_match, reference_peptide_file_names,
                                      mutation_info, tmp_dir, webserver, print_mismatch, num_mismatches)
    pep_match = build_pepmatch(pepmatch_file, peptide_length, print_mismatch)
    pepmatch_file_names[peptide_length] = pepmatch_file
    
    # insert normal in peptide info
    for mutated_peptide in pep_match:
        
        if not pep_match[mutated_peptide]:
            continue
        else:
            assert mutated_peptide in peptide_info, 'Mutated peptide "{}" not stated in peptide_info data structure'.format(
                    mutated_peptide)
                
            if mode == 'SNV':
                
                #for normal_peptide in peptide_info[mutated_peptide].keys():
                #    # renaming normal key, thereby inserting the normal peptide
                #    peptide_info[mutated_peptide][pep_match[mutated_peptide].normal_peptide] = peptide_info[
                #        mutated_peptide].pop(normal_peptide)
                #    peptide_info[mutated_peptide][pep_match[mutated_peptide].normal_peptide][3] = pep_match[mutated_peptide]
                
                            # Get the new key value from pep_match
                new_key = pep_match[mutated_peptide].normal_peptide

                # Dynamically get the 'invalid' key and replace it directly in peptide_info[mutated_peptide]
                for old_key in peptide_info[mutated_peptide].keys():
                #    if old_key == '---------' or some_other_condition_for_identifying_the_key:
                    # Copy the value associated with the old key to the new key
                    peptide_info[mutated_peptide][new_key] = peptide_info[mutated_peptide][old_key]

                    # Remove the old key
                    del peptide_info[mutated_peptide][old_key]
                    break  # Exit after finding the first matching key
        
            elif mode == 'FUS':    
                
                fusion_info_i = list(peptide_info[mutated_peptide].values())[0]

                #print('mismatches', pep_match[mutated_peptide].mismatch)
                #print('normal pep', pep_match[mutated_peptide].normal_peptide)

                mismatch = pep_match[mutated_peptide].mismatch
                normal_peptide = pep_match[mutated_peptide].normal_peptide

                fusion_info_i = fusion_info_i._replace(mismatches=mismatch) 
                fusion_info_i = fusion_info_i._replace(normal_peptide=normal_peptide)

                peptide_info[mutated_peptide] = {
                    #pep_match[mutated_peptide].normal_peptide:peptide_info[mutated_peptide][mutated_peptide] # very weird bug here!!
                    pep_match[mutated_peptide].normal_peptide: fusion_info_i
                    }
                
    return peptide_info, pepmatch_file_names

# peptide_extraction > normal_peptide_correction
def run_peptide_match(mutpeps_file, peptide_length, peptide_match, reference_peptide_file_names, mutation_info, tmp_dir,
                      webserver, print_mismatch, num_mismatches):
    reference_peptide_file = reference_peptide_file_names[peptide_length]
    print_ifnot_webserver('\t\tRunning {} aa normal peptide match'.format(peptide_length), webserver)
    reference_peptide_file_name = reference_peptide_file.name if not type(
        reference_peptide_file) == str else reference_peptide_file
    pepmatch_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
    if not print_mismatch is None:
        process_pepmatch = subprocess.Popen(
            [peptide_match, '-mm', '-thr', str(num_mismatches), mutpeps_file.name, reference_peptide_file_name],
            stdout=pepmatch_file)
    else:
        process_pepmatch = subprocess.Popen(
            [peptide_match, '-thr', str(num_mismatches), mutpeps_file.name, reference_peptide_file_name],
            stdout=pepmatch_file)
    process_pepmatch.communicate()  # now wait
    pepmatch_file.close()
    return pepmatch_file


# peptide_extraction > normal_peptide_correction
def build_pepmatch(pepmatch_file, peptide_length, print_mismatch):
    pep_match = defaultdict(dict)  # empty dictionary

    with open(pepmatch_file.name) as f:
        for line in f.readlines():
            if re.search(r'^Hit\s', line):
                line = [x.strip() for x in line.split()]
                # save information
                mutated_peptide = line[2]
                normal_peptide = line[3]
                mismatch_peptide = line[4] if print_mismatch is not None else '-' * len(normal_peptide)
                mismatch = line[5] if print_mismatch is None else line[6]
            elif re.search(r'^No Hit found\s', line):
                line = [x.strip() for x in line.split()]
                mutated_peptide = line[3]
                normal_peptide = '-' * len(mutated_peptide)
                mismatch_peptide = '-' * len(mutated_peptide)
                mismatch = 5
            else:
                continue
            pep_match_info = PepMatchInfo(normal_peptide, int(mismatch), mismatch_peptide)
            # fill dictionary
            pep_match[mutated_peptide] = pep_match_info
    return pep_match


# missense_variant_peptide / insertion_peptide / deletion_peptide / frame_shift_peptide
def index_creator(protein_position, peptide_length, aaseq, codon, cdna_pos_start, index_type, frame_type):
    if index_type == 'amino_acid':
        lower_index = max(protein_position - peptide_length, 0)
        higher_index = min(protein_position + (peptide_length - 1), len(aaseq))
        mutation_peptide_position = protein_position - lower_index
        Index = namedtuple('index', ['lower_index', 'higher_index', 'mutation_peptide_position'])
        index = Index(lower_index, higher_index, mutation_peptide_position)
    elif index_type == 'nucleotide':
        codon_position = find_codon_position(codon, frame_type)
        cdna_codon_position = (cdna_pos_start - 1) - codon_position
        cda_transcription_start_position = cdna_codon_position - ((protein_position - 1) * 3)
        lower_index = max(cdna_codon_position - (peptide_length * 3 - 3), cda_transcription_start_position)
        Index = namedtuple('index', ['lower_index', 'cdna_codon_position'])
        index = Index(lower_index, cdna_codon_position)
    return index


# missense_variant_peptide / insertion_peptide / deletion_peptide / frame_shift_peptide > index_creator
def find_codon_position(codon, frame_type):
    for i in range(len(codon)):
        if codon[i].isupper():
            break
    if frame_type == 'frameshift_insertion':
        i -= 1
    return i


# missense_variant_peptide / insertion_peptide / deletion_peptide / frame_shift_peptide
def reference_assertion(reference, mutation_info, reference_type):
    # Check gene id and transcript id exists in proteome_reference dictionary
    assert mutation_info.gene_id in reference, '{gene_id}: This gene is not in the reference gene set. Check that ' \
                                               'you have used the right reference corresponding ' \
                                               'to the one used when running VEP'.format(
        gene_id=mutation_info.gene_id)
    assert mutation_info.trans_id in reference[
        mutation_info.gene_id], '{trans_id}: This transcript is not in the reference gene set. Check that you have ' \
                                'used the right reference corresponding to the one used when running VEP'.format(
        trans_id=mutation_info.trans_id)
    seq = reference[mutation_info.gene_id][mutation_info.trans_id]
    asserted_output = [seq]

    if reference_type == 'proteome':
        # Check mutation is within length of amino acid sequence
        assert len(
            seq) >= mutation_info.prot_pos, 'amino acid sequence length ({}) less than mutation position {}'.format(
            len(seq), mutation_info.prot_pos)

    elif reference_type == 'genome':
        # Check mutation site is within length of cDNA sequence
        cdna_pos_start = int(mutation_info.cdna_pos.split('-')[0])
        cdna_pos_end = int(mutation_info.cdna_pos.split('-')[1]) if '-' in mutation_info.cdna_pos else cdna_pos_start
        assert len(seq) >= cdna_pos_start, 'cDNA sequence length ({}) less than mutation position start {}'.format(
            len(seq), cdna_pos_start)
        assert len(seq) >= cdna_pos_end, 'cDNA sequence length ({}) less ' \
                                         'than mutation position end {}'.format(len(seq), cdna_pos_end)
        asserted_output.extend([cdna_pos_start, cdna_pos_end])

    return asserted_output


# main
def write_fasta(tmp_dir, fasta_printout, webserver):
    if fasta_printout is not None:
        print_ifnot_webserver('\tWriting Fasta file', webserver)
        fasta_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
        for header in fasta_printout:
            fasta_file.write(
                str.encode('{Header}\n{Sequence}\n'.format(Header=header, Sequence=fasta_printout[header])))
        fasta_file.close()
    else:
        fasta_file = None
    return fasta_file


"""
MuPeI
"""


def write_peptide_file(peptide_info, tmp_dir, webserver, keep_tmp, file_prefix, outdir):
    print_ifnot_webserver('\tWriting temporary peptide file', webserver)

    unique_mutant_peptide_count = 0
    peptide_file_names = defaultdict(dict)  # empty dictionary
    peptides = set()

    for mutant_peptide in peptide_info:
        unique_mutant_peptide_count += 1
        peptides.add(mutant_peptide)
        for normal_peptide in peptide_info[mutant_peptide]:
            peptides.add(normal_peptide)

    # write temporary peptide file
    peptide_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
    peptide_file.write(str.encode('{}\n'.format('\n'.join(peptides))))
    peptide_file.close()

    keep_temp_file(keep_tmp, 'txt', peptide_file.name, file_prefix, outdir, None, 'peptide_netMHCinput')

    return unique_mutant_peptide_count, peptide_file


def run_netMHCpan(HLA_alleles, netMHCpan_path, peptide_file, tmp_dir, webserver, keep_tmp, file_prefix, outdir,
                  netmhc_anal):
    # isolate unique HLAalleles
    unique_alleles_set = set(HLA_alleles.split(','))
    unique_alleles = ','.join(map(str, unique_alleles_set))

    netMHCpan_start = datetime.now()

    print_ifnot_webserver(f'\t{file_prefix} Running NetMHCpan eluted ligand prediction', webserver)
    netMHC_EL_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
    process_netMHC_EL = subprocess.Popen([netMHCpan_path, '-p', '-a', unique_alleles, '-f', peptide_file.name],
                                         stdout=netMHC_EL_file)
    process_netMHC_EL.communicate()  # now wait
    netMHC_EL_file.close()
    keep_temp_file(keep_tmp, 'txt', netMHC_EL_file.name, file_prefix, outdir, None, 'netMHCpan_EL')

    # running binding affinity prediction if user specified all analysis
    if netmhc_anal is not None:
        netMHC_BA_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
        print_ifnot_webserver('\tRunning NetMHCpan binding affinity prediction', webserver)
        process_netMHC = subprocess.Popen([netMHCpan_path, '-p', '-a', unique_alleles, '-BA', '-f', peptide_file.name],
                                          stdout=netMHC_BA_file)
        process_netMHC.communicate()  # now wait
        netMHC_BA_file.close()
        keep_temp_file(keep_tmp, 'txt', netMHC_BA_file.name, file_prefix, outdir, None, 'netMHCpan_BA')
    else:
        netMHC_BA_file = None

    netMHCpan_runtime = datetime.now() - netMHCpan_start
    return netMHCpan_runtime, unique_alleles, netMHC_EL_file, netMHC_BA_file


def build_netMHC(netMHC_file, webserver, affinity):
    netmhc_anal = 'binding affinity prediction' if affinity == 'YES' else 'eluted ligand prediction'
    print_ifnot_webserver('\tCreating NetMHCpan {} file dictionary'.format(netmhc_anal), webserver)
    net_mhc = defaultdict(dict)  # empty dictionary
    NetMHCInfo = namedtuple('NetMHCInfo', ['affinity', 'rank', 'score'])

    # Account for different column output between netMHCpan output when running affinity predictions or not
    af = 12 if affinity == 'YES' else None
    r = 13 if affinity == 'YES' else 12

    # Build dictionary
    if netMHC_file is not None:
        with open(netMHC_file.name) as f:
            for line in f.readlines():
                if re.search(r'^\s+1\s', line):
                    line = [x.strip() for x in line.split()]
                    if 'PEPLIST' in line[10]:
                        line[2] = '-' * len(line[2]) if line[2].startswith('XXXX') else line[2]
                        # save information
                        HLA_allele = line[1].replace('*', '')
                        peptide = line[2]
                        affinity = float(line[af]) if af is not None else None
                        rank = float(line[r])
                        score = float(line[11])
                        # fill tuple
                        netmhc_info = NetMHCInfo(affinity, rank, score)
                        # fill dictionary
                        net_mhc[HLA_allele][peptide] = netmhc_info
    else:
        net_mhc = None

    return net_mhc


def primary_origin_label(variant_type):
    """Mutation_Origin of a primary mutation. Germline variants are context only and can never be primaries."""
    if variant_type == 'RNA_EDIT':
        return 'RNA_EDIT'
    if variant_type in ('SOMATIC', 'UNKNOWN'):
        return 'SOMATIC'
    raise ValueError('a {} variant reached the primary mutation output; only somatic and RNA-edit variants may be '
                     'primaries'.format(variant_type))


def extract_snv_info(snv_info_tuple, mutant_peptide, normal_peptide, proteome_reference, protein_positions,
                     transcript_info,
                     snv_qc, cancer_genes, reference_peptides, webserver, print_mismatch, printed_ids):
    mutation_info = snv_info_tuple[0]  # redo it
    peptide_sequence_info = snv_info_tuple[1]

    pep_match_info = snv_info_tuple[3]
    peptide_position = snv_info_tuple[2]
    has_germline = snv_info_tuple[4]
    germline_positions = snv_info_tuple[5]
    context_source_counts = snv_info_tuple[6] if len(snv_info_tuple) > 6 else {'S': 0, 'G': 0, 'R': 0}
    superpeptide = snv_info_tuple[7] if len(snv_info_tuple) > 7 else 'No'
    context_mutation_types = snv_info_tuple[8] if len(snv_info_tuple) > 8 else 'NA'
    context_mutation_ids = snv_info_tuple[9] if len(snv_info_tuple) > 9 else 'NA'
    primary_origin = primary_origin_label(mutation_info.variant_type)
    s_count = (1 if primary_origin == 'SOMATIC' else 0) + int(context_source_counts.get('S', 0))
    g_count = int(context_source_counts.get('G', 0))
    r_count = (1 if primary_origin == 'RNA_EDIT' else 0) + int(context_source_counts.get('R', 0))
    n_mutations = 'S={}:G={}:R={}'.format(s_count, g_count, r_count)

    mutation_id_vep = '{}_{}_{}/{}'.format(mutation_info.chr, mutation_info.pos, mutation_info.aa_normal,
                                           mutation_info.aa_mut)
    unique_peptide_id = '{}|{}'.format(mutation_id_vep, peptide_position)

    # Extract mismatches
    Mismatches = pep_match_info.mismatch if not pep_match_info is None else 1
    # Print normal peptide or normal peptide only showing mis matched (...X...XX...)
    Norm_peptide = mismatch_snv_normal_peptide_conversion(normal_peptide, peptide_position,
                                                          peptide_sequence_info.consequence,
                                                          pep_match_info) if not print_mismatch is None else normal_peptide
    # Extract transcript IDs including the peptide
    transcript_ids = extract_transcript_ids(mutation_info.gene_id,
                                            transcript_info[mutation_id_vep][mutation_info.gene_id],
                                            proteome_reference, normal_peptide,
                                            peptide_sequence_info.consequence)
    snv_qcs = state_snv_qc(snv_qc, mutation_info)

    # Extract cancer genes if file is given
    if not cancer_genes is None:
        cancer_gene = 'Yes' if mutation_info.symbol in cancer_genes else 'No'
    else:
        cancer_gene = '-'

    return {**{
        'Norm_peptide': Norm_peptide, 'Gene_ID': mutation_info.gene_id,
        'mutation_id_vep': mutation_id_vep, 'Transcript_ID': mutation_info.trans_id,
        'Mutation_Origin': primary_origin,
        'unique_peptide_id': unique_peptide_id,
        'superpeptide': superpeptide,
        'context_mutation_types': context_mutation_types,
        'context_mutation_ids': context_mutation_ids,
        'n_mutations': n_mutations,
        'edit_sig': mutation_info.edit_sig if mutation_info.variant_type == 'RNA_EDIT' else 'NA',
        'Amino_Acid_Change': '{}/{}'.format(mutation_info.aa_normal, mutation_info.aa_mut),
        'peptide_position': peptide_position, 'Chr': mutation_info.chr,
        'Genomic_Position': mutation_info.pos, 'Protein_position': mutation_info.prot_pos,
        'Mutation_Consequence': mutation_info.mutation_consequence,
        'Gene_Symbol': '-' if mutation_info.symbol is None else mutation_info.symbol,
        'Cancer_Driver_Gene': cancer_gene, 'Mismatches': Mismatches,
        'Proteome_Peptide_Match': 'Yes' if mutant_peptide in reference_peptides else 'No'},
         **snv_qcs,
        'has_germline': has_germline,
        'Germline_positions':germline_positions}


def extract_fusion_info(fusion_info_tuple, cancer_genes, printed_ids):
    fusion_id = fusion_info_tuple.fusion_id
    Gene_ID = fusion_info_tuple.gene_id1
    Gene_ID2 = fusion_info_tuple.gene_id2

    Transcript_ID = fusion_info_tuple.trans_id1
    Transcript_ID2 = fusion_info_tuple.trans_id2

    Chr = re.sub(':.+', '', fusion_info_tuple.breakpoints)
    Chr2 = re.sub('.+\\||:.+[0-9]$', '', fusion_info_tuple.breakpoints)

    Mutation_Consequence = '{}_fusion'.format(fusion_info_tuple.reading_frame)
    sites = fusion_info_tuple.sites
    left_breakpoint_distance = fusion_info_tuple.left_breakpoint_distance

    junction_coverage = fusion_info_tuple.junction_coverage
    spanning_coverage = fusion_info_tuple.spanning_coverage
    reading_frame = fusion_info_tuple.reading_frame
    breakpoints = fusion_info_tuple.breakpoints
    protein_sequence = fusion_info_tuple.protein_sequence
    left_breakpoint_distance = fusion_info_tuple.left_breakpoint_distance

    Gene_Symbols = fusion_info_tuple.symbols
    Gene_Symbol = re.sub(r'\|.+', '', Gene_Symbols)
    Gene_Symbol2 = re.sub(r'.+\|', '', Gene_Symbols)

    normal_peptide = fusion_info_tuple.normal_peptide
    Mismatches = fusion_info_tuple.mismatches
    event_source = getattr(fusion_info_tuple, 'event_source', 'fusion')
    mutation_origin = 'NEOSPLICING' if event_source == 'splicing' else 'FUSION'
    Mutation_Consequence = '{}_{}'.format(fusion_info_tuple.reading_frame, event_source)

    # Extract cancer genes if file is given
    if not cancer_genes is None:
        cancer_gene = 'Yes' if any([item in cancer_genes for item in [Gene_Symbol, Gene_Symbol2]]) else 'No'
    else:
        cancer_gene = '-'

    return {'fusion_id': fusion_id, 'Gene_ID': Gene_ID, 'Gene_ID2': Gene_ID2,
            'Transcript_ID': Transcript_ID, 'Transcript_ID2': Transcript_ID2,
            'Chr': Chr, 'Chr2': Chr2, 'Mutation_Consequence': Mutation_Consequence,
            'Mutation_Origin': mutation_origin,
            'sites': sites, 'left_breakpoint_distance': left_breakpoint_distance,
            'junction_coverage': junction_coverage, 'spanning_coverage': spanning_coverage,
            'confidence': getattr(fusion_info_tuple, 'confidence', '-'),
            'reading_frame': reading_frame,
            'type': getattr(fusion_info_tuple, 'fusion_type', '-'),
            'breakpoints': breakpoints, 'protein_sequence': protein_sequence, 'Cancer_Driver_Gene': cancer_gene,
            'Mismatches': Mismatches, 'Norm_peptide': normal_peptide,
            'Gene_Symbol': Gene_Symbol, 'Gene_Symbol2': Gene_Symbol2}  # gotta add mismatches here too


def write_output_file(peptide_info, expression, net_mhc_BA, net_mhc_EL,
                      unique_alleles, cancer_genes, tmp_dir,
                      webserver, print_mismatch, snv_qc, expression_file_type, transcript_info,
                      reference_peptides, proteome_reference, protein_positions,
                      version, mode='SNV', extra_header_lines=None):
    print_ifnot_webserver(f'\tWriting output file for {mode}-derived peptides', webserver)
    printed_ids = set()
    rows = []

    mupexi_core_cols = ['HLA_allele', 'Mut_peptide', 'Norm_peptide', 'Mismatches',
                        'Cancer_Driver_Gene', 'Expression_Level', 'Expression_score',
                        'Chr', 'Gene_ID', 'Gene_Symbol', 'Transcript_ID',
                        'Mutation_Consequence', 'Mutation_Origin', 'superpeptide', 'context_mutation_types',
                        'context_mutation_ids', 'n_mutations', 'edit_sig', 'has_germline',
                        'Germline_positions']  # mismatches should be in the core

    net_mhc_EL_cols = ['Mut_MHCrank_EL', 'Mut_MHCscore_EL', 'Mutant_affinity_score']
    net_mhc_BA_cols = ['Mut_MHCrank_BA', 'Mut_MHCscore_BA', 'Mut_MHCaffinity']

    normal_mhc_EL_cols = ['Norm_MHCrank_EL', 'Norm_MHCscore_EL', 'Normal_affinity_score']
    normal_mhc_BA_cols = ['Norm_MHCrank_BA', 'Norm_MHCscore_BA', 'Norm_MHCaffinity']

    snv_cols = ['mutation_id_vep', 'Amino_Acid_Change', 'peptide_position',
                'unique_peptide_id',
                'tumor_vaf', 'normal_vaf', 't_depth', 'n_depth', 't_alt_count',
                'Genomic_Position', 'Protein_position', 'priority_Score']  # priority score should also be in core cols

    fusion_cols = ['fusion_id', 'Chr2', 'breakpoints',
                   'Gene_ID2', 'Transcript_ID2', 'Gene_Symbol2',
                   'junction_coverage', 'spanning_coverage', 'confidence', 'reading_frame', 'type',
                   'left_breakpoint_distance', 'sites']

    # Create data frame
    if net_mhc_BA is None:
        if mode == 'SNV':
            cols = mupexi_core_cols + net_mhc_EL_cols + normal_mhc_EL_cols + snv_cols
        elif mode == 'FUS':
            cols = mupexi_core_cols + net_mhc_EL_cols + normal_mhc_EL_cols + fusion_cols
    else:
        if mode == 'SNV':
            cols = mupexi_core_cols + net_mhc_EL_cols + \
                   net_mhc_BA_cols + normal_mhc_BA_cols + normal_mhc_EL_cols + snv_cols
        elif mode == 'FUS':
            cols = mupexi_core_cols + net_mhc_EL_cols + \
                   normal_mhc_EL_cols + normal_mhc_BA_cols + net_mhc_BA_cols + fusion_cols

        # Extract data
        for mutant_peptide in peptide_info:
            for normal_peptide in peptide_info[mutant_peptide]:
                for hla in unique_alleles.split(','):

                    mutant_netmhc_info = net_mhc_EL[hla][mutant_peptide]
                    normal_netmhc_info = net_mhc_EL[hla][normal_peptide]
                    mutant_netmhc_BA_info = net_mhc_BA[hla][mutant_peptide]
                    normal_netmhc_BA_info = net_mhc_BA[hla][normal_peptide]

                    if mode == 'SNV':
                        # Checking concordance between MHC files  and intermediatepeptide_info file
                        assert hla in net_mhc_EL, 'Allele "{}" not stated in NetMHCpan output'.format(hla)
                        assert mutant_peptide in net_mhc_EL[
                            hla], 'Mutant peptide "{}" not found in NetMHCpan output'.format(
                            mutant_peptide)
                        assert mutant_peptide in net_mhc_EL[
                            hla], 'Normal peptide "{}" not found in NetMHCpan output'.format(
                            mutant_peptide)

                        row_content = extract_snv_info(snv_info_tuple=peptide_info[mutant_peptide][normal_peptide],
                                                       mutant_peptide=mutant_peptide, normal_peptide=normal_peptide,
                                                       proteome_reference=proteome_reference,
                                                       protein_positions=protein_positions,
                                                       transcript_info=transcript_info,
                                                       snv_qc=snv_qc,  # start here
                                                       cancer_genes=cancer_genes, reference_peptides=reference_peptides,
                                                       webserver=webserver, print_mismatch=print_mismatch,
                                                       printed_ids=printed_ids
                                                       )

                        # Extract expression value if file is given expression_file_type, expression,
                        # gene_id, webserver, transcripts, printed_ids
                        if expression is not None:
                            Expression_Level = extract_expression_value(expression_file_type=expression_file_type,
                                                                        expression=expression,
                                                                        transcripts=
                                                                        transcript_info[row_content['mutation_id_vep']][
                                                                            row_content['Gene_ID']],
                                                                        gene_id=row_content['Gene_ID'],
                                                                        webserver=webserver, printed_ids=printed_ids)

                            # calculate priority score rank_normal, rank_mutant
                            expression_score, priority_score = score_creation(rank_normal=normal_netmhc_info.rank,
                                                                              rank_mutant=mutant_netmhc_info.rank,
                                                                              expression_sum=Expression_Level,
                                                                              gene_symbol=row_content['Gene_Symbol'],
                                                                              mismatches=row_content['Mismatches'],
                                                                              tumor_vaf=row_content[
                                                                                  'tumor_vaf'],
                                                                              reference_peptides=reference_peptides,
                                                                              mutant_peptide=mutant_peptide)
                        else:
                            Expression_Level = None
                            expression_score = None
                            priority_score = None

                        row_content.update({'HLA_allele': hla, 'Mut_peptide': mutant_peptide,
                                            'Mut_MHCrank_EL': mutant_netmhc_info.rank,
                                            'Mut_MHCscore_EL': mutant_netmhc_info.score,
                                            'Normal_affinity_score': normal_netmhc_info.affinity,
                                            'Mutant_affinity_score': mutant_netmhc_info.affinity,
                                            'Norm_MHCrank_EL': normal_netmhc_info.rank,
                                            'Norm_MHCscore_EL': normal_netmhc_info.score,
                                            'Expression_Level': '-' if Expression_Level is None else Expression_Level,
                                            'Expression_score': expression_score, 'priority_Score': priority_score})

                        if net_mhc_BA is not None:
                            # Checking concordance between MHC files  and intermediatepeptide_info file
                            assert hla in net_mhc_BA, 'Allele "{}" not stated in NetMHCpan output'.format(hla)
                            assert mutant_peptide in net_mhc_BA[
                                hla], 'Mutant peptide "{}" not found in NetMHCpan output'.format(
                                mutant_peptide)
                            assert normal_peptide in net_mhc_BA[
                                hla], 'Normal peptide "{}" not found in NetMHCpan output'.format(normal_peptide)

                            row_content.update({'Mut_MHCrank_BA': mutant_netmhc_BA_info.rank,
                                                'Mut_MHCscore_BA': mutant_netmhc_BA_info.score,
                                                'Mut_MHCaffinity': mutant_netmhc_BA_info.affinity,
                                                'Norm_MHCrank_BA': normal_netmhc_BA_info.rank,
                                                'Norm_MHCscore_BA': normal_netmhc_BA_info.score,
                                                'Norm_MHCaffinity': normal_netmhc_BA_info.affinity})

                    elif mode == 'FUS':
                        # Checking concordance between MHC files  and intermediatepeptide_info file
                        assert hla in net_mhc_EL, 'Allele "{}" not stated in NetMHCpan output'.format(hla)
                        assert mutant_peptide in net_mhc_EL[
                            hla], 'Mutant peptide "{}" not found in NetMHCpan output'.format(
                            mutant_peptide)

                        row_content = extract_fusion_info(
                            fusion_info_tuple=peptide_info[mutant_peptide][normal_peptide],
                            cancer_genes=cancer_genes, printed_ids=printed_ids)

                        if expression is not None:

                            try:
                                Expression_Level = extract_expression_value(expression_file_type=expression_file_type,
                                                                            expression=expression,
                                                                            gene_id=None, webserver=webserver,
                                                                            printed_ids=printed_ids,
                                                                            transcripts=[row_content['Transcript_ID'],
                                                                                         row_content['Transcript_ID2']])
                            except:
                                Expression_Level = '-'
                        else:
                            Expression_Level = None

                        row_content.update({'HLA_allele': hla, 'Mut_peptide': mutant_peptide,
                                            'Mut_MHCrank_EL': mutant_netmhc_info.rank,
                                            'Mut_MHCscore_EL': mutant_netmhc_info.score,
                                            'Mutant_affinity_score': mutant_netmhc_info.affinity,
                                            'Norm_MHCrank_EL': normal_netmhc_info.rank,
                                            'Normal_affinity_score': normal_netmhc_info.affinity,
                                            'Norm_MHCscore_EL': normal_netmhc_info.score,
                                            'Expression_Level': Expression_Level,
                                            'Expression_score': Expression_Level})

                        if net_mhc_BA is not None:
                            # Checking concordance between MHC files  and intermediatepeptide_info file
                            assert hla in net_mhc_BA, 'Allele "{}" not stated in NetMHCpan output'.format(hla)
                            assert mutant_peptide in net_mhc_BA[
                                hla], 'Mutant peptide "{}" not found in NetMHCpan output'.format(
                                mutant_peptide)

                            row_content.update({'Mut_MHCrank_BA': mutant_netmhc_BA_info.rank,
                                                'Mut_MHCscore_BA': mutant_netmhc_BA_info.score,
                                                'Mut_MHCaffinity': mutant_netmhc_BA_info.affinity,
                                                'Norm_MHCrank_BA': normal_netmhc_BA_info.rank,
                                                'Norm_MHCscore_BA': normal_netmhc_BA_info.score,
                                                'Norm_MHCaffinity': normal_netmhc_BA_info.affinity})

                    rows.append({col: row_content.get(col, None) for col in cols})

    df = pandas.DataFrame.from_records(rows, columns=cols)

    # Sort, round up prioritization score
    print_ifnot_webserver('\tSorting output file', webserver)

    if mode == 'SNV':
        df_sorted = df.sort_values('priority_Score',
                                   ascending=False) if not pandas.__version__ == '0.16.0' else df.sort(
            columns='priority_Score', ascending=False)
        # df_sorted.loc[:, 'priority_Score'] = df_sorted.priority_Score.multiply(100).round().astype(int)
        # df_sorted.loc[:, 'Mismatches'] = df_sorted.Mismatches.astype(int)
    else:
        df_sorted = df

    # Print data frame to intermediate file
    df_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
    df_sorted.to_csv(df_file.name, sep='\t', index=False)
    df_file.close()

    # Print header to output file
    header_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
    # Any caller-supplied provenance (e.g. the fusion caller version and the acceptance criteria) goes
    # directly under VERSION, so a reader can tell which upstream heuristic produced these calls.
    # Braces are doubled because the assembled header goes through .format() below and these values come
    # from the command line.
    version_line = "# VERSION:\tMuPeXI {version}\n".format(version=version)
    for label, value in (extra_header_lines or []):
        version_line += "# {label}:\t{value}\n".format(
            label=label, value=str(value).replace('{', '{{').replace('}', '}}'))
    header = "# Mode:\t{mode}\t\n" + version_line + "# CALL:\t\t{call}\n# DATE:\t\t{day} " \
             "{date} of {month} {year}\n# TIME:\t\t{print_time}\n# PWD:\t\t{pwd}\n"
    header_file.write(str.encode(header.format(mode=mode,
                                               call=' '.join(map(str, sys.argv)),
                                               day=datetime.now().strftime("%A"),
                                               month=datetime.now().strftime("%B"),
                                               year=datetime.now().strftime("%Y"),
                                               date=datetime.now().strftime("%d"),
                                               print_time=datetime.now().strftime("%T"),
                                               pwd=os.getcwd())))
    header_file.close()

    # combining header and data frame file
    output_file = NamedTemporaryFile(delete=False, dir=tmp_dir)
    process_cat_files = subprocess.Popen(['cat', header_file.name, df_file.name], stdout=output_file)
    process_cat_files.communicate()
    output_file.close()

    return output_file


def state_tumor_vaf(allele_fractions, mutation_info):
    # check IDs frim allele_fractions dict are in mutation info, forones missing in mutation_info - fill with NA
    # create ID
    allele_fraction_id = '{chromosome}_{genomic_position}_{altered_allele}'.format(
        chromosome=mutation_info.chr,
        genomic_position=mutation_info.pos if not '-' in mutation_info.pos else mutation_info.pos.split('-')[0],
        altered_allele=mutation_info.alt_allele)
    # extract fraction
    if allele_fractions is not None:
        if allele_fraction_id in allele_fractions:
            tumor_vaf = allele_fractions[allele_fraction_id]
        else:
            tumor_vaf = 0
            print('\tAllele frequency for id {} not found; annotated as 0'.format(allele_fraction_id))
    else:
        tumor_vaf = 0

    return tumor_vaf


def state_snv_qc(snv_qc, mutation_info):
    # fills snv_qc info or a single peptide/mutation while writing the output file
    # checks IDs from allele_fractions dict are in mutation info, for ones missing in mutation_info - fill with NA
    # returns a dict {tumor_vaf, :normal_vaf, t_depth, n_depth, t_alt_count}

    snv_qc_id = '{chromosome}_{genomic_position}_{altered_allele}'.format(
        chromosome=mutation_info.chr,
        genomic_position=mutation_info.pos if not '-' in mutation_info.pos else mutation_info.pos.split('-')[0],
        altered_allele=mutation_info.alt_allele)
    # extract fraction
    qc_none = {'tumor_vaf': None, 'normal_vaf': None,
               't_depth': None, 'n_depth': None, 't_alt_count': None}

    if snv_qc is not None:
        if snv_qc_id in snv_qc:
            snv_qcs = snv_qc[snv_qc_id]
        else:
            snv_qcs = qc_none
            if not hasattr(state_snv_qc, '_missing_qc_ids'):
                state_snv_qc._missing_qc_ids = set()
            if snv_qc_id not in state_snv_qc._missing_qc_ids:
                print('\tSNV QC for id {} not found; annotated as NA'.format(snv_qc_id))
                state_snv_qc._missing_qc_ids.add(snv_qc_id)
    else:
        snv_qcs = qc_none

    return snv_qcs


def extract_expression_value(expression_file_type, expression, gene_id, webserver, transcripts, printed_ids):
    expression_sum = None
    if not expression is None:
        if expression_file_type == 'transcript':
            # should I remove .[0-9]+ here or while adding tr id in the beginning?
            transcripts = [re.sub('\\..+', '', x) for x in transcripts]

            for trans_id in transcripts:
                if not trans_id in expression:
                    if not trans_id in printed_ids:
                        print_ifnot_webserver(
                            '\t\t{} not found in expression file\n\t\t\t"-" annotated '
                            'or value not included in expression sum'.format(trans_id), webserver)
                        printed_ids.add(trans_id)
                else:
                    if expression_sum is None:
                        expression_sum = float(expression[trans_id])
                    else:
                        expression_sum += float(expression[trans_id])
        elif expression_file_type == 'gene':
            if gene_id not in expression:
                if gene_id not in printed_ids:
                    print_ifnot_webserver('\t\t{} not found in expression file, "-" annotated'.format(gene_id),
                                          webserver)
                    printed_ids.add(gene_id)
            else:
                expression_sum = expression[gene_id]

    return expression_sum


def extract_transcript_ids(gene_id, trans_ids, proteome_reference, normal_peptide, consequence):
    peptide_trans_ids = []

    # Find transcript id's including the entire peptide.
    if not consequence == 'M':
        peptide_trans_ids = trans_ids
    else:
        for transID in trans_ids:
            aa_sequence = proteome_reference[gene_id][transID]
            if normal_peptide in aa_sequence:
                peptide_trans_ids.append(transID)

    return peptide_trans_ids


def extract_protein_position(transcript_ids, mutation_id_vep, gene_id, protein_positions):
    protein_positions_extracted = []
    for trans_id in transcript_ids:
        protein_positions_extracted.append(protein_positions[mutation_id_vep][gene_id][trans_id])

    return protein_positions_extracted


def score_creation(rank_normal, rank_mutant, expression_sum, gene_symbol, mismatches, tumor_vaf,
                   reference_peptides, mutant_peptide):
    expression = 0 if expression_sum is None else float(expression_sum)
    normal_match = 0 if mutant_peptide in reference_peptides else 1

    # define constants
    k_expression_adjustment = 0.1  #
    k_rank_adjustment = 0.5  #

    affinity_mutant_score = logistic_funtion(rank_mutant)
    affinity_normal_score = logistic_funtion(rank_normal)
    expression_score = hyperbolic_tangent_function(expression + k_expression_adjustment, expression_sum)

    # calculate priority score
    if tumor_vaf is not None and affinity_normal_score is not None:
        if ',' in tumor_vaf:
            tumor_vaf = tumor_vaf.replace(',','.')
        priority_score = affinity_mutant_score * expression_score * (
                1 - ((2 ** - mismatches) * affinity_normal_score)) * float(tumor_vaf) * normal_match
    else:
        priority_score = None
    # Scores = namedtuple('scores', ['affinity_mutant_score', 'affinity_normal_score', 'expression_score'])
    # scores = Scores(affinity_mutant_score, affinity_normal_score, expression_score)

    return expression_score, priority_score


def logistic_funtion(rank_mutant):
    affinity_score = 1 / (1 + math.exp(5 * (float(rank_mutant) - 2)))
    return affinity_score


def hyperbolic_tangent_function(expression, expression_sum):
    expression_score = 1 if expression_sum is None else math.tanh(expression)
    return expression_score


def mismatch_snv_normal_peptide_conversion(normal_peptide, peptide_position, consequence, pep_match_info):
    if consequence == 'M':
        dot_line = '.' * len(normal_peptide)
        normal_mismatch_peptide = dot_line[0:peptide_position - 1] + normal_peptide[peptide_position - 1] + dot_line[
                                                                                                            peptide_position:]
    else:
        normal_mismatch_peptide = pep_match_info.mismatch_peptide
    return normal_mismatch_peptide


def write_log_file(argv, peptide_length, sequence_count, reference_peptide_counters, vep_counters, peptide_counters,
                   start_time_mupex, start_time_mupei, start_time, end_time_mupex, HLAalleles, netMHCpan_runtime,
                   unique_mutant_peptide_count, unique_alleles, tmp_dir, webserver, version):
    print_ifnot_webserver('\tWriting log file\n', webserver)  # gotta make log with fusions
    log_file = NamedTemporaryFile(delete=False, dir=tmp_dir)

    log = """
        # VERSION:  MuPeXI {version}
        # CALL:     {call}
        # DATE:     {day} {date} of {month} {year}
        # TIME:     {print_time}
        # PWD:      {pwd}

        ----------------------------------------------------------------------------------------------------------
                                                        MuPeX
        ----------------------------------------------------------------------------------------------------------

          Reading protein reference file:            Found {sequence_count} sequences, with {reference_peptide_count} {peptide_length}mers
                                                           of which {unique_reference_peptide_count} were unique peptides
          Reading VEP file:                          Read {total_vep_rows_read} transcript annotation row(s) spanning
                                                           {total_unique_uploaded_variations} Uploaded_variation value(s)
                                                     RNA_EDIT strandness control considered {rna_edit_uploaded_variations_considered} Uploaded_variation value(s)
                                                     {rna_edit_variations_with_strand_conflict} mutation(s) had transcript rows on both strands;
                                                           {vep_rows_dropped_by_strandness_control} row(s) were dropped by strandness control
                                                     Found {non_used_mutation_count} irrelevant (synonymous) mutation consequences which were discarded
                                                     Found {misssense_variant_count} missense variant mutation(s) 
                                                           {inframe_insertion_count} insertion(s)
                                                           {inframe_deletion_count} deletion(s)
                                                           {frameshift_variant_count} frameshift variant mutation(s)
                                                     These non-synonymous mutations where found in {gene_count} genes and {transcript_Count} transcripts
          Checking peptides:                         {normal_match_count} peptides matched a normal peptide. 
                                                     {removal_count} peptides included unsupported symbols (e.g. *, X, U) and were discarded 
          Final Result:                              {peptide_count} potential mutant peptides
          MuPeX Runtime:                             {time_mupex}

        ----------------------------------------------------------------------------------------------------------
                                                        MuPeI
        ----------------------------------------------------------------------------------------------------------

          Reading through MuPex file:                Found {peptide_count} peptides of which {unique_mutant_peptide_count} were unique
          Detecting HLA alleles:                     Detected the following {num_of_HLAalleles} HLA alleles:
                                                        {HLAalleles}
                                                        of which {num_of_unique_alleles} were unique
          Running NetMHCpan 4.0:                     Analyzed {num_of_unique_alleles} HLA allele(s)
                                                     NetMHCpan runtime: {netMHCpan_runtime}
          MuPeI Runtime:                             {time_mupei}
          TOTAL Runtime:                             {time}
          """
    log_file.write(str.encode(
        log.format(version=version,
                   call=' '.join(map(str, argv)),
                   sequence_count=sequence_count,
                   reference_peptide_count=reference_peptide_counters.total_peptide_count,
                   unique_reference_peptide_count=reference_peptide_counters.unique_peptide_count,
                   peptide_length=peptide_length,
                   non_used_mutation_count=vep_counters.non_used_mutation_count,
                   misssense_variant_count=vep_counters.misssense_variant_count,
                   inframe_insertion_count=vep_counters.inframe_insertion_count,
                   inframe_deletion_count=vep_counters.inframe_deletion_count,
                   frameshift_variant_count=vep_counters.frameshift_variant_count,
                   total_vep_rows_read=vep_counters.total_vep_rows_read,
                   total_unique_uploaded_variations=vep_counters.total_unique_uploaded_variations,
                   rna_edit_uploaded_variations_considered=vep_counters.rna_edit_uploaded_variations_considered,
                   rna_edit_variations_with_strand_conflict=vep_counters.rna_edit_variations_with_strand_conflict,
                   vep_rows_dropped_by_strandness_control=vep_counters.vep_rows_dropped_by_strandness_control,
                   gene_count=vep_counters.gene_count,
                   transcript_Count=vep_counters.transcript_Count,
                   normal_match_count=peptide_counters.normal_match_count,
                   removal_count=peptide_counters.removal_count,
                   peptide_count=peptide_counters.peptide_count,
                   time_mupex=end_time_mupex - start_time_mupex,
                   unique_mutant_peptide_count=unique_mutant_peptide_count,
                   num_of_HLAalleles=len(HLAalleles.split(',')),
                   num_of_unique_alleles=len(unique_alleles.split(',')),
                   HLAalleles=HLAalleles,
                   netMHCpan_runtime=netMHCpan_runtime,
                   time_mupei=datetime.now() - start_time_mupei,
                   time=datetime.now() - start_time,
                   day=datetime.now().strftime("%A"),
                   month=datetime.now().strftime("%B"),
                   year=datetime.now().strftime("%Y"),
                   date=datetime.now().strftime("%d"),
                   print_time=datetime.now().strftime("%T"),
                   pwd=os.getcwd()
                   )))
    log_file.close()
    return log_file


def move_output_files(outdir, log_file, logfile_name, fasta_file, fasta_file_name, output_files,
                      webserver, www_tmp_dir):
    # moving output files to user defined dir or webserver dir
    move_to_dir = outdir if webserver is None else www_tmp_dir

    if log_file is not None:
        shutil.move(log_file.name, '{}/{}'.format(move_to_dir, logfile_name))

    for file, output_file_name in output_files.items():
        if file is None:
            continue
        else:
            shutil.move(file.name, '{}/{}'.format(move_to_dir, output_file_name))

    if fasta_file_name is not None:
        shutil.move(fasta_file.name, '{}/{}'.format(move_to_dir, fasta_file_name))

    if webserver is not None:
        os.system('chmod -R a+rwx {}'.format(www_tmp_dir))


def junction_output_filename(prefix, fusion_file, splicing_file):
    if fusion_file is not None and splicing_file is not None:
        return '{}_neojunctions.mupexi'.format(prefix)
    if splicing_file is not None:
        return '{}_neospl.mupexi'.format(prefix)
    if fusion_file is not None:
        return '{}_fus.mupexi'.format(prefix)
    return None


def write_run_report(input_, version, start_time, end_time, phasing_stats=None, vep_counters=None,
                     peptide_counters=None, fus_counter=None):
    report_path = os.path.join(input_.outdir, '{}_run_report.json'.format(input_.prefix))

    vep_payload = None
    if vep_counters is not None:
        try:
            vep_payload = vep_counters._asdict()
        except Exception:
            vep_payload = str(vep_counters)

    peptide_payload = None
    if peptide_counters is not None:
        try:
            peptide_payload = peptide_counters._asdict()
        except Exception:
            peptide_payload = str(peptide_counters)

    report = {
        'tool': 'mupexi2',
        'version': version,
        'started_at': start_time.isoformat(),
        'ended_at': end_time.isoformat(),
        'duration_seconds': (end_time - start_time).total_seconds(),
        'command': ' '.join(sys.argv),
        'environment': {
            'python': sys.version.split()[0],
            'platform': sys.platform,
            'pandas': getattr(pandas, '__version__', 'unknown'),
            'numpy': getattr(numpy, '__version__', 'unknown')
        },
        'run_config': {
            'splicing_file': input_.splicing_file,
            'vcf_type': input_.vcf_type,
            'germlines': input_.germlines,
            'rna_edit': input_.rna_edit,
            'superpeptides': input_.superpeptides,
            'parallel_k': input_.parallel_k,
            'peptide_length': input_.peptide_length,
            'tumor_sample': input_.tumor_sample,
            'normal_sample': input_.normal_sample,
            'rnaedit_known_only': input_.rnaedit_known_only,
            'rnaedit_known_key': input_.rnaedit_known_key,
            'phasing_mode': input_.phasing_mode,
            'context_rna_min_depth': input_.context_rna_min_depth,
            'context_rna_min_alt_count': input_.context_rna_min_alt_count,
            'context_rna_min_vaf': input_.context_rna_min_vaf,
            'context_somatic_min_depth': input_.context_somatic_min_depth,
            'context_somatic_min_alt_count': input_.context_somatic_min_alt_count,
            'context_somatic_min_vaf': input_.context_somatic_min_vaf,
            'fusion_confidence': input_.fusion_confidence,
            'fusion_min_split_reads': input_.fusion_min_split_reads,
            'fusion_min_discordant_mates': input_.fusion_min_discordant_mates,
            'arriba_version': input_.arriba_version
        },
        'phasing_stats': phasing_stats if phasing_stats is not None else {},
        'vep_counters': vep_payload,
        'peptide_counters': peptide_payload,
        'fusion_counters': fus_counter if fus_counter is not None else {}
    }

    with open(report_path, 'w') as f:
        json.dump(report, f, indent=2, sort_keys=True)


def keep_temp_file(keep_temp, file_extension, file_name, file_prefix, move_to_dir, peptide_lengths, filetype):
    if keep_temp is not None:
        if peptide_lengths is None:
            shutil.copy(file_name, '{}/{}_{}.{}'.format(move_to_dir, file_prefix, filetype, file_extension))
        else:
            for p_length in peptide_lengths:
                file_ = file_name[p_length]
                if type(file_) == str:
                    shutil.copy(file_,
                                '{}/{}_{}_{}.{}'.format(move_to_dir, file_prefix, filetype, p_length, file_extension))
                else:
                    shutil.copy(file_.name,
                                '{}/{}_{}_{}.{}'.format(move_to_dir, file_prefix, filetype, p_length, file_extension))


def clean_up(tmp_dir):
    shutil.rmtree(tmp_dir)


def webserver_print_output(webserver, www_tmp_dir, output, logfile, fasta_file_name):
    # If webserver copy log and output files to www_tmp_dir
    if webserver is not None:
        dir_name = os.path.basename(os.path.normpath(www_tmp_dir))

        os.system('cat {}/{}'.format(www_tmp_dir, logfile))

        print('\n-------------------------------------------------------------\n')

        print('\nLink to MuPeXI output file <a href="/services/MuPeXI-1.1/tmp/{}/{}">MuPeXI.out</a>\n'.format(dir_name,
                                                                                                              output))
        print('Link to MuPeXI log file <a href="/services/MuPeXI-1.1/tmp/{}/{}">MuPeXI.log</a>\n'.format(dir_name,
                                                                                                         logfile))
        if fasta_file_name is not None:
            print(
                'Link to Fasta file with peptide info '
                '<a href="/usr/opt/www/pub/CBS/services/MuPeXI-1.1/tmp/{}/{}">Fasta file</a>\n'.format(
                    dir_name, fasta_file_name))


def usage():
    usage = """
        MuPeXI2 - Mutant Peptide Extractor and Informer

        Usage:
          {call} [options]

        Input requirement:
          At least one of --vcf-file, --fusion-file, or --splicing must be provided.

        Core input options:
          -v, --vcf-file <file>         SNV/indel VCF input
          -z, --fusion-file <file>      Arriba-like fusion TSV input
          -S, --splicing <file>         Arriba-like neosplicing junction TSV input
          -a, --alleles <list>          Comma-separated HLA alleles                [default: HLA-A02:01]
          -l, --length <spec>           Peptide length(s): 9 | 9-11 | 9,10,11      [default: 9]
          -e, --expression-file <file>  Expression table (ENST/ENSG <tab> mean)
          -E, --expression-type <type>  transcript|gene                              [default: transcript]

        Output/control options:
          -o, --output-file <name>      Output filename                              [default: <prefix>.mupexi]
          -d, --out-dir <dir>           Output directory                             [default: cwd]
          -p, --prefix <name>           Prefix for output artifacts                  [default: first input basename]
          -L, --log-file <name>         Log filename                                 [default: <prefix>.log]
          -f, --make-fasta              Also emit FASTA with long peptides
          -t, --keep-temp               Keep temporary files
          -M, --mismatch-only           Print mismatch-only normal peptides
          -n, --netmhc-full-anal        Run full NetMHCpan EL+BA mode

        Reference/runtime options:
          -c, --config-file <file>      Config ini path                              [default: package config.ini]
          -A, --assembly <name>         VEP assembly                                 [default: species default]
          -s, --species <name>          human|mouse|mouse_black6|mouse_balbc        [default: human]
          -F, --fork <int>              VEP fork count (>1)                          [default: 2]
          -g, --liftover                Liftover hg19 input VCF to GRCh38
          -w, --webface                 Webserver mode

        Multi-source VCF options:
          --vcf-type <type>             mutect2|merged                               [default: mutect2]
          --vcf_type <type>             Alias for --vcf-type
          --germlines <bool>            Include GERMLINE context                     [default: false]
          --rna-edit <bool>             Include RNA_EDIT primary variants            [default: false]
          --rna_edit <bool>             Alias for --rna-edit
          --tumor-sample <name>         Explicit tumor sample column name
          --normal-sample <name>        Explicit normal sample column name
          --rnaedit-known-only          Keep only known RNA_EDIT sites               [default: true]
          --rnaedit-allow-novel         Include novel RNA_EDIT sites
          --rnaedit-known-key <key>     INFO field for known RNA edits               [default: KNOWN_RNAEDIT_DB]
          --phasing-mode <mode>         auto|strict                                   [default: auto]

        Fusion / junction options (apply to both --fusion-file and --splicing):
          --fusion-confidence <tier>    Min caller confidence: high|medium|low        [default: high]
                                        Cumulative; medium accepts high+medium. Warns when loosened.
                                        The only acceptance criterion applied by default.
          --fusion-min-split-reads <n>  Extra split-read floor (0 = none)             [default: 0]
          --fusion-min-discordant-mates <n> Extra discordant-mate floor (0 = none)    [default: 0]
                                        Optional; MuPeXI2 applies no read floor of its own by default.
                                        Thresholds you set are combined with OR, not AND, so split-read-only
                                        calls that the caller considers valid are not rejected.
          --arriba-version <str>        Arriba version, recorded in the output header [default: not specified]

        Context/superpeptide options:
          --superpeptides <bool>        Allow phased nearby S/R context variants     [default: false]
          --parallel-k <bool>           Run k=length jobs in parallel                [default: false]
          --parallel_k <bool>           Alias for --parallel-k
          --context-rna-min-depth <n>   Min tumor depth for RNA_EDIT context         [default: 0]
          --context-rna-min-alt-count <n> Min tumor alt count for RNA_EDIT context   [default: 0]
          --context-rna-min-vaf <f>     Min tumor VAF for RNA_EDIT context           [default: 0]
          --context-somatic-min-depth <n> Min tumor depth for SOMATIC context        [default: 0]
          --context-somatic-min-alt-count <n> Min tumor alt count for SOMATIC context [default: 0]
          --context-somatic-min-vaf <f> Min tumor VAF for SOMATIC context            [default: 0]

        Help:
          -h, --help                    Show this message
        """
    print((usage.format(call=sys.argv[0], path='/'.join(sys.argv[0].split('/')[0:-1]))))


def read_options(argv):
    def parse_bool_opt(value, name):
        v = value.strip().lower()
        if v in ('true', 't', '1', 'yes', 'y'):
            return True
        if v in ('false', 'f', '0', 'no', 'n'):
            return False
        sys.exit('ERROR: {} must be true/false'.format(name))

    def parse_nonnegative_int(value, name):
        try:
            parsed = int(value)
        except ValueError:
            sys.exit('ERROR: {} must be an integer'.format(name))
        if parsed < 0:
            sys.exit('ERROR: {} must be >= 0'.format(name))
        return parsed

    def parse_nonnegative_float(value, name):
        try:
            parsed = float(value)
        except ValueError:
            sys.exit('ERROR: {} must be a number'.format(name))
        if parsed < 0:
            sys.exit('ERROR: {} must be >= 0'.format(name))
        return parsed

    try:
        optlist, args = getopt.getopt(argv,
                                      'v:z:S:a:l:o:d:L:e:c:p:E:m:A:F:s:nftMwgh',
                                      ['input-file=', 'fusion-file=', 'splicing=', 'alleles=', 'length=', 'output-file=', 'out-dir=',
                                       'log-file=',
                                       'expression-file=', 'config-file=', 'prefix=', 'expression-type=',
                                       'mismatch-number=', 'assembly=', 'fork=', 'species=', 'netmhc-full-anal',
                                       'make-fasta', 'keep-temp', 'mismatch-print', 'webserver', 'liftover', 'help',
                                       'vcf-type=', 'vcf_type=', 'germlines=', 'rna-edit=', 'rna_edit=',
                                       'tumor-sample=', 'normal-sample=', 'rnaedit-known-only',
                                       'rnaedit-allow-novel', 'rnaedit-known-key=', 'phasing-mode=',
                                       'superpeptides=', 'parallel-k=', 'parallel_k=',
                                       'context-rna-min-depth=', 'context-rna-min-alt-count=',
                                       'context-rna-min-vaf=', 'context-somatic-min-depth=',
                                       'context-somatic-min-alt-count=', 'context-somatic-min-vaf=',
                                       'fusion-confidence=', 'fusion-min-split-reads=',
                                       'fusion-min-discordant-mates=', 'arriba-version='])
        if not optlist:
            print('No options supplied')
            usage()
    except getopt.GetoptError as e:
        usage()
        sys.exit(e)

    # Create dictionary of long and short formats
    format_dict = {
        '-h': '--help',
        '-v': '--vcf-file',
        '-z': '--fusion-file',
        '-l': '--length',
        '-e': '--expression-file',
        '-w': '--webface',
        '-p': '--prefix',
        '-o': '--output-file',
        '-d': '--out-dir',
        '-L': '--log-file',
        '-c': '--config-file',
        '-f': '--make-fasta',
        '-t': '--keep-temp',
        '-a': '--alleles',
        '-m': '--mismatch-number',
        '-M': '--mismatch-only',
        '-g': '--liftover',
        '-E': '--expression-type',
        '-A': '--assembly',
        '-F': '--fork',
        '-s': '--species',
        '-S': '--splicing',
        '-n': '--netmhc-full-anal'
    }

    # Create a dictionary of options and input from the options list
    opts = dict(optlist)

    # Use the long format dictionary to change the option to the short annotation, if long is given by the user.
    for short, long_ in six.iteritems(format_dict):
        if long_ in opts:
            opts[short] = opts.pop(long_)

    # Print usage help
    if '-h' in list(opts.keys()):
        usage()
        sys.exit()

    # Define values
    vcf_file = opts['-v'] if '-v' in list(opts.keys()) else None
    fusion_file = opts['-z'] if '-z' in list(opts.keys()) else None
    splicing_file = opts['-S'] if '-S' in list(opts.keys()) else None

    if vcf_file is None and fusion_file is None and splicing_file is None:
        sys.exit('At least vcf file, fusion file, or splicing file must be provided, terminating...')
        usage()
    elif fusion_file is None and splicing_file is None:
        print('Fusion file is missing, chimeric junction antigens will not be calculated')
    elif vcf_file is None:
        print('VCF file is missing, SNV antigens will not be calculated')
    else:
        print('Calculating neoantigens for SNV and junction inputs')

    peptide_length = opts['-l'] if '-l' in list(opts.keys()) else 9
    expression_file = opts['-e'] if '-e' in list(opts.keys()) else None
    expression_type = opts['-E'] if '-E' in list(opts.keys()) else 'transcript'
    webserver = opts['-w'] if '-w' in list(opts.keys()) else None
    first_input_file = next(path for path in [vcf_file, fusion_file, splicing_file] if path is not None)
    prefix = opts['-p'] if '-p' in list(opts.keys()) else first_input_file.split('/')[-1].split('.')[0]
    output = opts['-o'] if '-o' in list(opts.keys()) else prefix + '.mupexi'
    outdir = opts['-d'] if '-d' in list(opts.keys()) else os.getcwd()
    logfile = opts['-L'] if '-L' in list(opts.keys()) else prefix + '.log'
    script_dir = os.path.dirname(os.path.abspath(__file__))
    config = opts['-c'] if '-c' in list(opts.keys()) else os.path.join(script_dir, 'config.ini')
    fasta_file_name = prefix + '.fasta' if '-f' in list(opts.keys()) else None
    keep_temp = 'yes' if '-t' in list(opts.keys()) else None
    HLA_alleles = opts['-a'] if '-a' in list(opts.keys()) else 'HLA-A02:01'
    print_mismatch = 'Yes' if '-M' in list(opts.keys()) else None
    liftover = 'Yes' if '-g' in list(opts.keys()) else None
    num_mismatches = opts['-m'] if '-m' in list(opts.keys()) else 4
    assembly = opts['-A'] if '-A' in list(opts.keys()) else None
    fork = opts['-F'] if '-F' in list(opts.keys()) else 2
    if int(fork) <= 1:
        usage()
        sys.exit('VEP fork number must be greater than 1')
    species = opts['-s'] if '-s' in list(opts.keys()) else 'human'
    netmhc_anal = 'yes' if '-n' in list(opts.keys()) else None

    vcf_type = opts.get('--vcf-type', opts.get('--vcf_type', 'mutect2')).strip().lower()
    if vcf_type not in ('mutect2', 'merged'):
        sys.exit('ERROR: --vcf-type must be one of: mutect2, merged')
    germlines = parse_bool_opt(opts.get('--germlines', 'false'), '--germlines')
    rna_edit = parse_bool_opt(opts.get('--rna-edit', opts.get('--rna_edit', 'false')), '--rna-edit')
    tumor_sample = opts.get('--tumor-sample', None)
    normal_sample = opts.get('--normal-sample', None)
    rnaedit_known_only = True
    if '--rnaedit-known-only' in opts:
        rnaedit_known_only = True
    if '--rnaedit-allow-novel' in opts:
        rnaedit_known_only = False
    rnaedit_known_key = opts.get('--rnaedit-known-key', 'KNOWN_RNAEDIT_DB').strip()
    if not rnaedit_known_key:
        sys.exit('ERROR: --rnaedit-known-key must be non-empty')
    phasing_mode = opts.get('--phasing-mode', 'auto').strip().lower()
    if phasing_mode not in ('auto', 'strict'):
        sys.exit('ERROR: --phasing-mode must be one of: auto, strict')
    superpeptides = parse_bool_opt(opts.get('--superpeptides', 'false'), '--superpeptides')
    parallel_k = parse_bool_opt(opts.get('--parallel-k', opts.get('--parallel_k', 'false')), '--parallel-k')
    context_rna_min_depth = parse_nonnegative_int(opts.get('--context-rna-min-depth', '0'), '--context-rna-min-depth')
    context_rna_min_alt_count = parse_nonnegative_int(opts.get('--context-rna-min-alt-count', '0'),
                                                      '--context-rna-min-alt-count')
    context_rna_min_vaf = parse_nonnegative_float(opts.get('--context-rna-min-vaf', '0'), '--context-rna-min-vaf')
    context_somatic_min_depth = parse_nonnegative_int(opts.get('--context-somatic-min-depth', '0'),
                                                      '--context-somatic-min-depth')
    context_somatic_min_alt_count = parse_nonnegative_int(opts.get('--context-somatic-min-alt-count', '0'),
                                                          '--context-somatic-min-alt-count')
    context_somatic_min_vaf = parse_nonnegative_float(opts.get('--context-somatic-min-vaf', '0'),
                                                      '--context-somatic-min-vaf')

    fusion_confidence = opts.get('--fusion-confidence', 'high').strip().lower()
    if fusion_confidence not in FUSION_CONFIDENCE_TIERS:
        sys.exit('ERROR: --fusion-confidence must be one of: {}'.format(', '.join(FUSION_CONFIDENCE_TIERS)))
    fusion_min_split_reads = parse_nonnegative_int(opts.get('--fusion-min-split-reads', '0'),
                                                   '--fusion-min-split-reads')
    fusion_min_discordant_mates = parse_nonnegative_int(opts.get('--fusion-min-discordant-mates', '0'),
                                                        '--fusion-min-discordant-mates')
    arriba_version = opts.get('--arriba-version', '').strip() or 'not specified'

    inputinfo = RunConfig(
        vcf_file=vcf_file,
        fusion_file=fusion_file,
        splicing_file=splicing_file,
        peptide_length=peptide_length,
        output=output,
        logfile=logfile,
        HLA_alleles=HLA_alleles,
        config=config,
        expression_file=expression_file,
        fasta_file_name=fasta_file_name,
        webserver=webserver,
        outdir=outdir,
        keep_temp=keep_temp,
        prefix=prefix,
        print_mismatch=print_mismatch,
        liftover=liftover,
        expression_type=expression_type,
        num_mismatches=num_mismatches,
        assembly=assembly,
        fork=fork,
        species=species,
        netmhc_anal=netmhc_anal,
        vcf_type=vcf_type,
        germlines=germlines,
        rna_edit=rna_edit,
        tumor_sample=tumor_sample,
        normal_sample=normal_sample,
        rnaedit_known_only=rnaedit_known_only,
        rnaedit_known_key=rnaedit_known_key,
        phasing_mode=phasing_mode,
        superpeptides=superpeptides,
        parallel_k=parallel_k,
        context_rna_min_depth=context_rna_min_depth,
        context_rna_min_alt_count=context_rna_min_alt_count,
        context_rna_min_vaf=context_rna_min_vaf,
        context_somatic_min_depth=context_somatic_min_depth,
        context_somatic_min_alt_count=context_somatic_min_alt_count,
        context_somatic_min_vaf=context_somatic_min_vaf,
        fusion_confidence=fusion_confidence,
        fusion_min_split_reads=fusion_min_split_reads,
        fusion_min_discordant_mates=fusion_min_discordant_mates,
        arriba_version=arriba_version
    )

    return inputinfo


################
# Run analysis #
################

if __name__ == '__main__':
    main(sys.argv[1:])
