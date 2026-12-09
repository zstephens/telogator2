#!/usr/bin/env python
import argparse
import copy
import gzip
import importlib.resources as ir
import numpy as np
import os
import random
import subprocess
import sys
import time

TEL_WINDOW_SIZE = 100
P_VS_Q_AMP_THRESH = 0.5
MIN_TEL_SCORE = 100
#
DUMMY_TEL_MAPQ = 60
MAX_QUAL_SCORE = 60
ANCHORING_ASSIGNMENT_FRAC = 0.150
#
SUBTEL_SPLIT_MIN_READS = 3
SUBTEL_SPLIT_MIN_FRAC = 0.200
#
COLLAPSE_SMALL_REL = 0.500 # threshold for defining 'small' clusters with fewer reads than expected (fraction of median readcount)
#
LOW_READCOUNT_REL = 0.200  # alleles with fewer reads than this are excluded from final plotting (fraction of median readcount)
#
HUMAN_GENOME_BP = 3100000000


def main(raw_args=None):
    #
    # moving some imports into main() such that they're not unnecessarily imported for subprocesses spawned during parallel alignment operations
    # - this might be mac-specific?
    #
    import pysam
    from source.tg_align  import find_subtel_divergence, quick_compare_tvrs
    from source.tg_kmer   import get_canonical_letter, read_kmer_tsv
    from source.tg_plot   import convert_colorvec_to_kmerhits, make_tvr_plots, plot_fusion, plot_kmer_hits, plot_some_tvrs, readlen_plot, tel_len_violin_plot
    from source.tg_reader import extract_telomere_reads, quick_grab_all_reads_nodup
    from source.tg_tel    import choose_tl_from_observations, get_allele_tsv_dat, get_tel_repeat_comp_parallel, merge_allele_tsv_dat, parse_tsv, write_blank_stats_tsv
    from source.tg_tvr    import cluster_consensus_tvrs, cluster_tvrs, quick_get_tvrtel_lens
    from source.tg_util   import annotate_interstitial_tel, check_aligner_exe, compute_n50, dir_exists, exists_and_is_nonzero, get_allele_flags, get_downsample_inds, get_file_type, LEXICO_2_IND, makedir, mv, parse_read, RC, read_weighted_median, rm, strip_allele_flags, strip_paths_from_string, BLANK_CHR, INTERSTITIAL_FLAG, LOW_READCOUNT_FLAG, UNCLUST_CHR, UNCLUST_POS
    #
    parser = argparse.ArgumentParser(description='Telogator', formatter_class=argparse.ArgumentDefaultsHelpFormatter,)
    #
    parser.add_argument('--version', action='version', version='%(prog)s 2.3.1')
    #
    parser.add_argument('-i', type=str, required=True,  metavar='',             nargs='*',      help="* Input reads (fa / fa.gz / fq / fq.gz / bam)")
    parser.add_argument('-o', type=str, required=True,  metavar='output/',                      help="* Path to output directory")
    parser.add_argument('-k', type=str, required=False, metavar='kmers.tsv',    default='',     help="Telomere kmers file")
    parser.add_argument('-t', type=str, required=False, metavar='telogator.fa', default='',     help="Telogator reference fasta")
    parser.add_argument('-r', type=str, required=False, metavar='ont',          default='ont',  help="Read type: hifi / ont")
    parser.add_argument('-l', type=int, required=False, metavar='4000',         default=4000,   help="Minimum read length")
    parser.add_argument('-c', type=int, required=False, metavar='8',            default=8,      help="Minimum hits to tandem canonical kmer")
    parser.add_argument('-n', type=int, required=False, metavar='3',            default=3,      help="Minimum number of reads per cluster")
    parser.add_argument('-m', type=str, required=False, metavar='p75',          default='p75',  help="Method for choosing ATL: mean / median / p75 / max")
    parser.add_argument('-d', type=int, required=False, metavar='-1',           default=-1,     help="Downsample to this many telomere reads")
    parser.add_argument('-p', type=int, required=False, metavar='4',            default=4,      help="Number of processes to use")
    #
    parser.add_argument('--filt-tel',    type=int, required=False, metavar='400',        default=400,  help="[FILTERING] Remove reads that end in < this much tel")
    parser.add_argument('--filt-nontel', type=int, required=False, metavar='100',        default=100,  help="[FILTERING] Remove reads that end in > this much non-tel")
    parser.add_argument('--filt-sub',    type=int, required=False, metavar='1000',       default=1000, help="[FILTERING] Remove reads that end in < this much subtel")
    parser.add_argument('--read-groups', type=str, required=False, metavar='groups.tsv', default='',   help="TSV of apriori clusters to start with")
    #
    parser.add_argument('-t0', type=float, required=False, metavar='0.200', default=0.200, help="[TREECUT] TVR clustering (iteration 0)")
    parser.add_argument('-t1', type=float, required=False, metavar='0.150', default=0.150, help="[TREECUT] TVR clustering (iteration 1)")
    parser.add_argument('-t2', type=float, required=False, metavar='0.100', default=0.100, help="[TREECUT] TVR clustering (iteration 2)")
    parser.add_argument('-ts', type=float, required=False, metavar='0.200', default=0.200, help="[TREECUT] Subtel cluster refinement")
    #
    parser.add_argument('--collapse-dist',  type=float, required=False, metavar='0.050',  default=0.050,    help="[COLLAPSE] Merging clusters with similar TVRs")
    parser.add_argument('--collapse-small', type=float, required=False, metavar='0.120',  default=0.120,    help="[COLLAPSE] Merging small alleles into best match on same arm")
    parser.add_argument('--collapse-cross', type=float, required=False, metavar='0.080',  default=0.080,    help="[COLLAPSE] Merging small alleles into best match on different arm")
    parser.add_argument('--collapse-large', type=float, required=False, metavar='0.025',  default=0.025,    help="[COLLAPSE] Merging large alleles")
    parser.add_argument('--collapse-pref',  type=float, required=False, metavar='0.010',  default=0.010,    help="[COLLAPSE] Merging alleles on same arm and with same TVR prefix")
    parser.add_argument('--subtel-split',   type=str,   required=False, metavar='split',  default='split',  help="Split clusters with different subtels: off / report / split", choices=['off', 'report', 'split'])
    #
    parser.add_argument('-afa-x', type=int, required=False, metavar='15000', default=15000, help="[ALL_FINAL_ALLELES.PNG] X axis max")
    parser.add_argument('-afa-t', type=int, required=False, metavar='1000',  default=1000,  help="[ALL_FINAL_ALLELES.PNG] X axis tick steps")
    parser.add_argument('-afa-a', type=int, required=False, metavar='100',   default=100,   help="[ALL_FINAL_ALLELES.PNG] Min ATL to include allele")
    #
    parser.add_argument('-va-y', type=int, required=False, metavar='20000', default=20000, help="[VIOLIN_ATL.PNG] Y axis max")
    parser.add_argument('-va-t', type=int, required=False, metavar='5000',  default=5000,  help="[VIOLIN_ATL.PNG] Y axis tick steps")
    parser.add_argument('-va-p', type=int, required=False, metavar='2',     default=2,     help="[VIOLIN_ATL.PNG] ploidy. i.e. number of alleles per arm")
    #
    parser.add_argument('--plot-filt-tvr',  required=False, action='store_true', default=False, help="[DEBUG] Plot denoised TVR instead of raw signal")
    parser.add_argument('--plot-t1clust',   required=False, action='store_true', default=False, help="[DEBUG] Plot tel reads during TVR clustering (iteration 1)")
    parser.add_argument('--plot-t2clust',   required=False, action='store_true', default=False, help="[DEBUG] Plot tel reads during TVR clustering (iteration 2)")
    parser.add_argument('--plot-finclust',  required=False, action='store_true', default=False, help="[DEBUG] Plot tel reads during final clustering")
    parser.add_argument('--plot-signals',   required=False, action='store_true', default=False, help="[DEBUG] Plot tel signals for all reads")
    parser.add_argument('--plot-fusions',   required=False, action='store_true', default=False, help="[DEBUG] Plot tel fusions for all reads")
    parser.add_argument('--dont-reprocess', required=False, action='store_true', default=False, help="[DEBUG] Use existing intermediary files (for redoing failed runs)")
    parser.add_argument('--debug-replot',   required=False, action='store_true', default=False, help="[DEBUG] Regenerate plots that already exist")
    parser.add_argument('--debug-subtel',   required=False, action='store_true', default=False, help="[DEBUG] Do subtel cluster refinement (old method)")
    parser.add_argument('--debug-noanchor', required=False, action='store_true', default=False, help="[DEBUG] Do not align reads or do any anchoring")
    parser.add_argument('--debug-telreads', required=False, action='store_true', default=False, help="[DEBUG] Stop immediately after extracting tel reads")
    parser.add_argument('--debug-progress', required=False, action='store_true', default=False, help="[DEBUG] Print progress to screen during init matrix computation")
    parser.add_argument('--debug-dendro',   required=False, action='store_true', default=False, help="[DEBUG] Plot dendrogram during init clustering")
    parser.add_argument('--debug-collapse', required=False, action='store_true', default=False, help="[DEBUG] Plot TVR distances during final collapse")
    parser.add_argument('--skip-collapse',  required=False, action='store_true', default=False, help="[DEBUG] Skip final collapse")
    parser.add_argument('--accurate',       required=False, action='store_true', default=False, help="[PERFORMANCE] Use slower but more accurate TVR scoring")
    parser.add_argument('--somatic',        required=False, action='store_true', default=False, help="[EXPERIMENTAL] Use settings for uneven copy number between arms")
    #
    parser.add_argument('--minimap2',      type=str, required=False, metavar='exe',     default='minimap2', help="/path/to/minimap2")
    parser.add_argument('--ref',           type=str, required=False, metavar='ref.fa',  default='',   help="Reference filename (only needed if input is cram)")
    parser.add_argument('--rng',           type=int, required=False, metavar='-1',      default=-1,   help="RNG seed value")
    #
    args = parser.parse_args()
    #

    INPUT_ALN     = args.i
    OUT_DIR       = args.o
    KMER_FILE     = args.k
    TELOGATOR_REF = args.t
    #
    READ_TYPE           = args.r
    MINIMUM_READ_LEN    = args.l
    MINIMUM_CANON_HITS  = args.c
    MIN_READS_PER_PHASE = args.n
    ALLELE_TL_METHOD    = args.m
    DOWNSAMPLE_READS    = args.d

    NUM_PROCESSES       = args.p
    CRAM_REF_FILE       = args.ref
    RNG_SEED            = args.rng
    #
    TREECUT_TVR_ITER_0    = args.t0
    TREECUT_TVR_ITER_1    = args.t1
    TREECUT_TVR_ITER_2    = args.t2
    TREECUT_REFINE_SUBTEL = args.ts
    COLLAPSE_DIST         = args.collapse_dist
    COLLAPSE_SMALL_DIST   = args.collapse_small
    COLLAPSE_CROSS_DIST   = args.collapse_cross
    COLLAPSE_LARGE_DIST   = args.collapse_large
    COLLAPSE_PREF_DIST    = args.collapse_pref
    #
    VIOLIN_YMAX   = args.va_y
    VIOLIN_TICK   = args.va_t
    VIOLIN_PLOIDY = args.va_p
    #
    FINAL_PLOTTING_XMAX  = args.afa_x
    FINAL_PLOTTING_XTICK = args.afa_t
    MIN_ATL_FOR_FINAL_PLOTTING = args.afa_a

    # executables
    #
    MINIMAP2_EXE  = args.minimap2

    # debug params
    #
    DONT_OVERWRITE_PLOTS  = not(args.debug_replot)     # (True = don't replot figures if they already exist)
    ALWAYS_REPROCESS      = not(args.dont_reprocess)   # (True = don't write out .npz matrices, always recompute)
    DO_SUBTEL_REFINE      = args.debug_subtel
    SKIP_ANCHORING        = args.debug_noanchor
    STOP_AFTER_TELREADS   = args.debug_telreads
    PRINT_PROGRESS        = args.debug_progress
    PLOT_INIT_DENDRO      = args.debug_dendro
    DEBUG_COLLAPSE        = args.debug_collapse
    PLOT_TVR_CLUST_ITER_1 = args.plot_t1clust
    PLOT_TVR_CLUST_ITER_2 = args.plot_t2clust
    PLOT_FINAL_CLUST      = args.plot_finclust
    PLOT_FILT_CVECS       = args.plot_filt_tvr
    PLOT_TEL_SIGNALS      = args.plot_signals
    PLOT_TEL_FUSIONS      = args.plot_fusions
    FILT_TERM_TEL         = args.filt_tel         # reads must terminate in at least this much tel sequence
    FILT_TERM_NONTEL      = args.filt_nontel      # remove reads that have more than this much terminating nontel sequence
    FILT_TERM_SUBTEL      = args.filt_sub         # reads must terminate in at least this much subtel sequence
    READ_GROUPS_FILE      = args.read_groups
    ACCURATE_TVR          = args.accurate
    SKIP_COLLAPSE         = args.skip_collapse
    SUBTEL_SPLIT_MODE     = args.subtel_split

    # somatic params
    #
    SOMATIC = args.somatic
    COLLAPSE_BY_READCOUNT = True
    LOWCOUNT_REL = LOW_READCOUNT_REL
    SPLIT_MIN_FRAC = SUBTEL_SPLIT_MIN_FRAC
    if SOMATIC:
        print('--somatic was specified, overriding --filt-tel')
        FILT_TERM_TEL = 100
        COLLAPSE_BY_READCOUNT = False
        LOWCOUNT_REL = 0.050
        SPLIT_MIN_FRAC = 0.100

    # some hardcoded params for experimental fusion detection
    #
    MIN_INTERSTITIAL_TL = 100
    MIN_FUSION_ANCHOR = 1000

    # check input
    #
    any_cram = False
    for ifn in INPUT_ALN:
        if exists_and_is_nonzero(ifn) is False:
            print('Error: input not found:')
            print(ifn)
            exit(1)
        input_type = get_file_type(ifn)[0]
        if input_type not in ['fasta', 'fastq', 'bam', 'cram']:
            print('Error: input must be fasta, fastq, bam, or cram')
            exit(1)
        if input_type == 'cram':
            any_cram = True
    if len(set(INPUT_ALN)) < len(INPUT_ALN):
        print('Error: an input file was provided multiple times')
        exit(1)
    if any_cram and CRAM_REF_FILE == '':
        print('Error: cram input requires reference fasta via --ref')
        exit(1)

    # check parameters (TODO: make this more comprehensive)
    #
    if READ_TYPE not in ['hifi', 'ont']:
        print('Error: -r must be hifi or ont')
        exit(1)
    if MIN_READS_PER_PHASE < 1:
        print('Error: -n must be >= 1')
        exit(1)

    # prep output directory
    #
    if OUT_DIR[-1] != '/':
        OUT_DIR += '/'
    OUT_CLUST_DIR    = OUT_DIR + 'temp/'
    OUT_DIR_INIT     = OUT_CLUST_DIR + '01_initial/'
    OUT_DIR_UNCLUST  = OUT_CLUST_DIR + '02_unclust/'
    OUT_DIR_COLLAPSE = OUT_CLUST_DIR + '03_collapse/'
    OUT_DIR_SUBTEL   = OUT_CLUST_DIR + '04_subtel/'
    OUT_DIR_FINAL    = OUT_CLUST_DIR + '05_final/'
    OUT_DIR_ANCHOR   = OUT_CLUST_DIR + '06_anchoring/'
    OUT_DIR_COL2     = OUT_CLUST_DIR + '07_collapse/'
    OUT_QC_DIR       = OUT_DIR + 'qc/'
    makedir(OUT_DIR)
    if dir_exists(OUT_DIR) is False:
        print('Error: could not create output directory')
        exit(1)
    makedir(OUT_CLUST_DIR)
    makedir(OUT_QC_DIR)
    for d in [OUT_DIR_INIT, OUT_DIR_UNCLUST, OUT_DIR_SUBTEL, OUT_DIR_FINAL]:
        makedir(d)
        makedir(d + 'dendro/')
        makedir(d + 'fa/')
        makedir(d + 'npz/')
        makedir(d + 'results/')
    makedir(OUT_DIR_COLLAPSE)
    makedir(OUT_DIR_ANCHOR)
    makedir(OUT_DIR_COL2)

    # optional dirs
    TEL_SIGNAL_DIR = OUT_DIR + 'tel_signal/'
    if PLOT_TEL_SIGNALS:
        makedir(TEL_SIGNAL_DIR)
    TEL_FUSION_DIR = OUT_DIR + 'tel_fusion/'
    if PLOT_TEL_FUSIONS:
        makedir(TEL_FUSION_DIR)

    TELOMERE_READS = OUT_CLUST_DIR + 'tel_reads.fa.gz'
    VIOLIN_ATL = OUT_DIR + 'violin_atl.png'
    FINAL_TVRS = OUT_DIR + 'all_final_alleles.png'
    FINAL_TSV  = OUT_DIR + 'tlens_by_allele.tsv'
    READLEN_NPZ = OUT_QC_DIR + 'readlens.npz'
    METHYL_NPZ  = OUT_QC_DIR + 'methylation.npz'
    QC_READLEN  = OUT_QC_DIR + 'qc_readlens.png'
    QC_CMD      = OUT_QC_DIR + 'cmd.txt'
    QC_STATS    = OUT_QC_DIR + 'stats.tsv'
    QC_RNG      = OUT_QC_DIR + 'rng.txt'
    UNANCHORED_SUBTELS = OUT_DIR_ANCHOR + 'unanchored_subtels.fa.gz'
    ALIGNED_SUBTELS    = OUT_DIR_ANCHOR + 'subtel_aln'
    ARM_VOTE_SCORES    = OUT_DIR_ANCHOR + 'arm_scores.tsv'

    # rng
    if RNG_SEED <= -1:
        RNG_SEED = random.randint(1, 99999999)
    random.seed(RNG_SEED)
    np.random.seed(RNG_SEED)
    np.random.default_rng(RNG_SEED)
    with open(QC_RNG, 'w') as f:
        f.write(str(RNG_SEED) + '\n')

    # only compare up to this much tvr / subtel sequence for clustering
    TVR_TRUNCATE_ITER_0 = 1000
    TVR_TRUNCATE_ITER_1 = 2000
    TVR_TRUNCATE_ITER_2 = 3000
    SUBTEL_TRUNCATE = 3000
    RAND_SHUFFLE_ITER_0 = 1
    RAND_SHUFFLE_ITER_1 = 1
    RAND_SHUFFLE_ITER_2 = 1
    TVR_REFINE_ITERATIONS = [1,2]
    TVR_ITERATIONS_TO_PLOT = [1]*PLOT_TVR_CLUST_ITER_1 + [2]*PLOT_TVR_CLUST_ITER_2
    if ACCURATE_TVR:
        RAND_SHUFFLE_ITER_0 = 2
        RAND_SHUFFLE_ITER_1 = 3
        RAND_SHUFFLE_ITER_2 = 3

    # TVR clustering parameters by iteration
    tvr_clust_params = [None, None, None]
    tvr_clust_params[0] = {'aln_mode':'ds',
                           'tvr_truncate':TVR_TRUNCATE_ITER_0,
                           'rand_shuffle_count':RAND_SHUFFLE_ITER_0,
                           'tree_cut':TREECUT_TVR_ITER_0,
                           'clustering_only':True,
                           'num_processes':NUM_PROCESSES,
                           'rng_seed':RNG_SEED,
                           'print_matrix_progress':PRINT_PROGRESS}
    #
    tvr_clust_params[1] = {'aln_mode':'ds',
                           'tvr_truncate':TVR_TRUNCATE_ITER_1,
                           'rand_shuffle_count':RAND_SHUFFLE_ITER_1,
                           'tree_cut':TREECUT_TVR_ITER_1,
                           'clustering_only':not(PLOT_TVR_CLUST_ITER_1),
                           'num_processes':NUM_PROCESSES,
                           'rng_seed':RNG_SEED,
                           'print_matrix_progress':False}
    #
    tvr_clust_params[2] = {'aln_mode':'ds',
                           'tvr_truncate':TVR_TRUNCATE_ITER_2,
                           'rand_shuffle_count':RAND_SHUFFLE_ITER_2,
                           'tree_cut':TREECUT_TVR_ITER_2,
                           'clustering_only':False,
                           'num_processes':NUM_PROCESSES,
                           'rng_seed':RNG_SEED,
                           'print_matrix_progress':False}
    #
    collapse_clust_params = {'aln_mode':'ms',
                             'gap_bool':(True,False),      # allow grouping prefixes
                             'adjust_lens':False,
                             'rand_shuffle_count':3,
                             'tree_cut':COLLAPSE_DIST,
                             'linkage_method':'complete',
                             'normalize_dist_matrix':True,
                             'num_processes':NUM_PROCESSES,
                             'rng_seed':RNG_SEED,
                             'overwrite_figures':not(DONT_OVERWRITE_PLOTS),
                             'dendrogram_xlim':[1.1,0]}
    #
    subtel_clust_params = {'aln_mode':'ms',
                           'tvr_truncate':SUBTEL_TRUNCATE,
                           'gap_bool':(True,False),
                           'adjust_lens':False,
                           'rand_shuffle_count':3,
                           'tree_cut':TREECUT_REFINE_SUBTEL,
                           'linkage_method':'ward',
                           'normalize_dist_matrix':True,
                           'num_processes':NUM_PROCESSES,
                           'rng_seed':RNG_SEED,
                           'dendrogram_height':8,
                           'overwrite_figures':not(DONT_OVERWRITE_PLOTS)}
    #
    final_clust_params = {'aln_mode':'ds',
                          'tvr_truncate':TVR_TRUNCATE_ITER_2,
                          'rand_shuffle_count':RAND_SHUFFLE_ITER_2,
                          'tree_cut':100.,                 # arbitrarily high
                          'clustering_only':False,
                          'msa_reads_only':not(PLOT_FINAL_CLUST), # only need the full distance matrix if we're plotting dendrograms
                          'num_processes':NUM_PROCESSES,
                          'rng_seed':RNG_SEED}

    #
    # check exes
    #
    if check_aligner_exe(MINIMAP2_EXE) is False:
        print(f'Error: minimap2 executable not found: {MINIMAP2_EXE}')
        exit(1)

    #
    # find subtel reference seq
    #
    if TELOGATOR_REF != '':
        fn_suffix = TELOGATOR_REF.split('/')[-1]
        if not os.path.exists(TELOGATOR_REF):
            # try to find it using importlib.resources
            resource_path = str(ir.files("source").joinpath(TELOGATOR_REF))
            if os.path.exists(resource_path):
                TELOGATOR_REF = resource_path
            else:
                raise FileNotFoundError(f'Provided subtel reference (-t) could not be found: {TELOGATOR_REF} or at {resource_path}')
        print(f'using user-specified subtel reference: {fn_suffix}')
        print(f' - found at {TELOGATOR_REF}')
    else:
        print('using default subtel reference')
        TELOGATOR_REF = str(ir.files("source").joinpath('resources/telogator-ref.fa.gz'))

    #
    # parse telomere kmer data
    #
    if KMER_FILE != '':
        fn_suffix = KMER_FILE.split('/')[-1]
        if not os.path.exists(KMER_FILE):
            # try to find it using importlib.resources
            kmer_path = str(ir.files("source").joinpath(KMER_FILE))
            if os.path.exists(kmer_path):
                KMER_FILE = kmer_path
            else:
                raise FileNotFoundError(f'Provided telomere kmers (-k) could not be found: {KMER_FILE} or at {kmer_path}')
        print(f'using user-specified telomere kmers: {fn_suffix}')
        print(f' - found at {KMER_FILE}')
    else:
        print('using default telomere kmers')
        KMER_FILE = str(ir.files("source").joinpath('resources/kmers.tsv'))
    (KMER_METADATA, KMER_ISSUBSTRING, CANONICAL_STRINGS) = read_kmer_tsv(KMER_FILE, READ_TYPE)
    [KMER_LIST, KMER_COLORS, KMER_LETTER, KMER_FLAGS] = KMER_METADATA
    KMER_LIST_REV         = [RC(n) for n in KMER_LIST]
    CANONICAL_STRINGS_REV = [RC(n) for n in CANONICAL_STRINGS]
    KMER_INITIAL = CANONICAL_STRINGS[0] + CANONICAL_STRINGS[0]
    KMER_INITIAL_RC = CANONICAL_STRINGS_REV[0] + CANONICAL_STRINGS_REV[0]
    canonical_letter = get_canonical_letter(KMER_FILE, READ_TYPE)
    if canonical_letter is None:
        print('Error: kmer list does not contain any kmer marked as canonical')
        exit(1)

    #
    # apriori read groups, initial clustering is done separately within each group
    #
    READ_GROUPS = {}
    if READ_GROUPS_FILE != '':
        if exists_and_is_nonzero(READ_GROUPS_FILE) is False:
            print(f'Error: --read-groups file not found: {READ_GROUPS_FILE}')
            exit(1)
        with open(READ_GROUPS_FILE, 'r') as f:
            for line in f:
                splt = line.strip().split('\t')
                if line[0] != '#' and len(splt) >= 2:
                    READ_GROUPS[splt[0]] = splt[1]
        print(f'read groups: {len(READ_GROUPS)} reads --> {len(set(READ_GROUPS.values()))} groups')

    #
    # param lists that are needed in both anchored and unanchored mode
    #
    gatd_params = [ALLELE_TL_METHOD, MIN_READS_PER_PHASE]
    mtp_params  = [KMER_METADATA, KMER_COLORS, MIN_READS_PER_PHASE, PLOT_FILT_CVECS, DUMMY_TEL_MAPQ, DONT_OVERWRITE_PLOTS]
    gtrc_params = [READ_TYPE, DUMMY_TEL_MAPQ,
                   KMER_LIST, KMER_LIST_REV, KMER_ISSUBSTRING, CANONICAL_STRINGS, CANONICAL_STRINGS_REV,
                   TEL_WINDOW_SIZE, P_VS_Q_AMP_THRESH,
                   MIN_TEL_SCORE, FILT_TERM_TEL, FILT_TERM_NONTEL, FILT_TERM_SUBTEL,
                   PLOT_TEL_SIGNALS, TEL_SIGNAL_DIR,
                   MIN_INTERSTITIAL_TL, MIN_FUSION_ANCHOR]

    #
    # write cmd out, for debugging purposes
    #
    with open(QC_CMD, 'w') as f:
        stripped_strings = [strip_paths_from_string(n) for n in sys.argv]
        f.write(' '.join(stripped_strings) + '\n')

    #=====================================================#
    #
    # [0a] GET TELOMERE READS
    #
    #=====================================================#

    ALLELE_TEL_DAT = []

    if ALWAYS_REPROCESS or exists_and_is_nonzero(TELOMERE_READS) is False or exists_and_is_nonzero(READLEN_NPZ) is False:
        sys.stdout.write(f'getting reads with at least {MINIMUM_CANON_HITS} matches to {KMER_INITIAL}...')
        sys.stdout.flush()
        tt = time.perf_counter()
        etr_out = extract_telomere_reads(INPUT_ALN,
                                         TELOMERE_READS+'.temp',
                                         KMER_INITIAL,
                                         KMER_INITIAL_RC,
                                         MINIMUM_CANON_HITS,
                                         NUM_PROCESSES,
                                         CRAM_REF_FILE)
        (all_readcount, tel_readcount, sup_readcount, total_bp_all, total_bp_tel, readlens_all, readlens_tel, methyl_rnames, methyl_dat) = etr_out
        del etr_out
        mv(TELOMERE_READS+'.temp', TELOMERE_READS) # temp file as to not immediately overwrite tel_reads.fa.gz if it's the input
        np.savez_compressed(READLEN_NPZ, readlen_all=np.array(readlens_all,dtype='<i8'), readlen_tel=np.array(readlens_tel,dtype='<i8'))
        del readlens_all
        del readlens_tel
        if methyl_dat:
            np.savez_compressed(METHYL_NPZ, rnames=np.array(methyl_rnames, dtype=object), **{k: np.array(v, dtype='<f4') for k, v in methyl_dat.items()})
        del methyl_rnames
        del methyl_dat
        #
        sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
        sys.stdout.flush()
        if sup_readcount:
            print(f' - skipped {sup_readcount} secondary/supplementary alignments')
        print(f' - {all_readcount} --> {tel_readcount} reads')
        print(f' - ({total_bp_all} bp) [{int(total_bp_all/HUMAN_GENOME_BP + 0.5)}x] --> ({total_bp_tel} bp)')
        if tel_readcount <= 0:
            print('Warning: No telomere reads found, stopping here...')
            write_blank_stats_tsv(QC_STATS)
            exit(0)
    else:
        print('found telomere reads from a previous run, using them instead of reprocessing input file')
    #
    if STOP_AFTER_TELREADS:
        print('--debug-telreads was specified, stopping now.')
        write_blank_stats_tsv(QC_STATS)
        exit(0)
    #
    sys.stdout.write(f'filtering by read length (>{MINIMUM_READ_LEN}bp)...')
    sys.stdout.flush()
    tt = time.perf_counter()
    (all_read_dat, readcount_len_filtered) = quick_grab_all_reads_nodup(TELOMERE_READS, min_len=MINIMUM_READ_LEN)
    sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
    sys.stdout.flush()
    print(f' - {len(all_read_dat)+readcount_len_filtered} --> {len(all_read_dat)} reads')
    if len(all_read_dat) <= 0:
        print('Warning: No telomere reads remaining, stopping here...')
        write_blank_stats_tsv(QC_STATS)
        exit(0)

    #
    # load methylation data (if present, just readcounts)
    #  - in_methyl[f'{i}_5mc'], if needed later
    #
    methyl_rnames_set = set()
    if exists_and_is_nonzero(METHYL_NPZ):
        with np.load(METHYL_NPZ, allow_pickle=True) as in_methyl:
            methyl_rnames_set = set(in_methyl['rnames'])
    reads_with_methyl_count = sum([1 for read_dat in all_read_dat if read_dat[0] in methyl_rnames_set])
    print(f' - {reads_with_methyl_count} reads with methylation data')

    #=====================================================#
    #
    # [0b] GET TELOMERE REPEAT COMPOSITION
    #
    #=====================================================#

    sys.stdout.write('getting telomere repeat composition...')
    sys.stdout.flush()
    tt = time.perf_counter()
    num_starting_reads = len(all_read_dat)
    #
    gtrc_results = get_tel_repeat_comp_parallel(all_read_dat, gtrc_params, max_workers=NUM_PROCESSES)
    [kmer_hit_dat,
     all_terminating_tl,
     all_nontel_end,
     reads_removed_term_tel,
     reads_removed_term_unk,
     reads_removed_term_sub,
     interstitial_subtels,
     interstitial_khd_by_readname,
     interstitial_khd_rev_by_readname] = gtrc_results
    #
    num_ending_reads = len(kmer_hit_dat)
    sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
    sys.stdout.flush()
    print(f' - {num_starting_reads} --> {num_ending_reads} reads')
    if FILT_TERM_TEL > 0:
        print(f' - ({reads_removed_term_tel} reads removed for ending in < {FILT_TERM_TEL}bp tel sequence)')
    if FILT_TERM_NONTEL > 0:
        print(f' - ({reads_removed_term_unk} reads removed for ending in > {FILT_TERM_NONTEL}bp non-tel sequence)')
    if FILT_TERM_SUBTEL > 0:
        print(f' - ({reads_removed_term_sub} reads removed for ending in < {FILT_TERM_SUBTEL}bp subtel sequence)')
    #
    if num_ending_reads <= 0:
        print('Warning: No telomere reads remaining, stopping here...')
        write_blank_stats_tsv(QC_STATS)
        exit(0)
    #
    if DOWNSAMPLE_READS > 0 and len(kmer_hit_dat) > DOWNSAMPLE_READS:
        sys.stdout.write('downsampling reads...')
        sys.stdout.flush()
        tt = time.perf_counter()
        num_starting_reads = len(kmer_hit_dat)
        del_keys = get_downsample_inds(len(kmer_hit_dat), len(kmer_hit_dat) - DOWNSAMPLE_READS)
        for di in del_keys:
            del kmer_hit_dat[di]
            del all_terminating_tl[di]
            del all_nontel_end[di]
        num_ending_reads = len(kmer_hit_dat)
        sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
        sys.stdout.write(' - ' + str(num_starting_reads) + ' --> ' + str(num_ending_reads) + ' reads\n')
        sys.stdout.flush()
    #
    my_rlens = [len(n[6]) for n in kmer_hit_dat]
    my_rnames = [n[4] for n in kmer_hit_dat]

    #=====================================================#
    #
    # [1a] INITIAL CLUSTERING
    #
    #=====================================================#

    sys.stdout.write('initial clustering of all reads [iteration 0]...')
    sys.stdout.flush()
    if PRINT_PROGRESS:
        print()
    tt = time.perf_counter()
    #
    read_partitions = {}
    for khd_i in range(len(kmer_hit_dat)):
        my_rnm = kmer_hit_dat[khd_i][4]
        my_group = ''
        if my_rnm in READ_GROUPS:
            my_group = READ_GROUPS[my_rnm]
        if my_group not in read_partitions:
            read_partitions[my_group] = []
        read_partitions[my_group].append(khd_i)
    #
    init_clusters = []
    unclustered_inds = []
    for (part_i, part_name) in enumerate(sorted(read_partitions.keys())):
        part_inds = read_partitions[part_name]
        if len(part_inds) < MIN_READS_PER_PHASE:
            unclustered_inds.extend(part_inds)
            continue
        zfcn = ''
        if len(read_partitions) > 1:
            zfcn = '_' + str(part_i).zfill(3)
        tvr_clust_params[0]['fig_name'] = None
        tvr_clust_params[0]['dist_in'] = f'{OUT_DIR_INIT}npz/i0_dist-matrix{zfcn}.npz'
        if PLOT_INIT_DENDRO:
            tvr_clust_params[0]['fig_name'] = f'{OUT_DIR_INIT}dendro/i0_dendrogram{zfcn}.png'
        if ALWAYS_REPROCESS:
            rm(tvr_clust_params[0]['dist_in'])
        #
        khd_subset = kmer_hit_dat if len(read_partitions) == 1 else [kmer_hit_dat[n] for n in part_inds]
        init_clust_dat = cluster_tvrs(khd_subset, KMER_METADATA, **tvr_clust_params[0])
        #
        for clust_inds in init_clust_dat[0]:
            if len(clust_inds) >= MIN_READS_PER_PHASE:
                init_clusters.append([part_inds[n] for n in clust_inds])
            else:
                unclustered_inds.extend([part_inds[n] for n in clust_inds])
    sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
    sys.stdout.flush()
    print(f' - {len(init_clusters)} clusters ({sum([len(n) for n in init_clusters])} reads)')
    print(f' - {len(unclustered_inds)} unclustered reads')

    #=====================================================#
    #
    # [1b] TVR CLUSTER REFINEMENT
    #
    #=====================================================#

    def tvr_refinement(init_clusters, temp_dir, which_chr, message, print_stats=False):
        #
        out_unclustered_inds = []
        out_blank_inds = []
        out_clusters_with_tvrs = []
        out_all_consensus_tvrs = []
        #
        current_iteration_clusters = init_clusters
        for tvr_clust_iter in TVR_REFINE_ITERATIONS:
            sys.stdout.write(f'{message} [iteration {tvr_clust_iter}]...')
            sys.stdout.flush()
            if PRINT_PROGRESS:
                print()
            tt = time.perf_counter()
            next_iteration_clusters = []
            for clust_i, current_clust_inds in enumerate(current_iteration_clusters):
                khd_subset = [copy.deepcopy(kmer_hit_dat[n]) for n in current_clust_inds]
                zfcn = str(clust_i).zfill(3)
                tvr_clust_params[tvr_clust_iter]['fig_name'] = f'{temp_dir}dendro/i{tvr_clust_iter}_dendrogram_{zfcn}.png'
                tvr_clust_params[tvr_clust_iter]['dist_in']  = f'{temp_dir}npz/i{tvr_clust_iter}_dist-matrix_{zfcn}.npz'
                tvr_clust_params[tvr_clust_iter]['save_msa'] = f'{temp_dir}fa/i{tvr_clust_iter}_consensus_{zfcn}.fa'
                if tvr_clust_iter == TVR_REFINE_ITERATIONS[-1]:
                    tvr_clust_params[tvr_clust_iter]['clustering_only'] = False
                if ALWAYS_REPROCESS:
                    rm(tvr_clust_params[tvr_clust_iter]['dist_in'])
                    rm(tvr_clust_params[tvr_clust_iter]['save_msa'])
                #
                init_refine_clust_dat = cluster_tvrs(khd_subset, KMER_METADATA, **tvr_clust_params[tvr_clust_iter])
                #
                telcompplot_fn = f'{temp_dir}results/i{tvr_clust_iter}_reads_{zfcn}.png'
                telcompcons_fn = f'{temp_dir}results/i{tvr_clust_iter}_consensus_{zfcn}.png'
                if tvr_clust_iter in TVR_ITERATIONS_TO_PLOT:
                    if DONT_OVERWRITE_PLOTS is False or (exists_and_is_nonzero(telcompplot_fn) is False and exists_and_is_nonzero(telcompcons_fn) is False):
                        make_tvr_plots(khd_subset, init_refine_clust_dat, which_chr, UNCLUST_POS, telcompplot_fn, telcompcons_fn, mtp_params)
                #
                num_pass_subclust_reads = []
                for sci,sub_clust in enumerate(init_refine_clust_dat[0]):
                    next_clust = [current_clust_inds[n] for n in sub_clust]
                    # on the last iteration blank tvr clusters go to out_blank_inds, so don't also mark them as unclustered
                    if tvr_clust_iter == TVR_REFINE_ITERATIONS[-1] and init_refine_clust_dat[7][sci] <= 0:
                        continue
                    if len(next_clust) >= MIN_READS_PER_PHASE:
                        next_iteration_clusters.append([n for n in next_clust])
                        num_pass_subclust_reads.append(len(next_clust))
                    else:
                        out_unclustered_inds.extend(next_clust)
                #
                if PRINT_PROGRESS:
                    print(f' - processed cluster {zfcn} ({len(current_clust_inds)} reads) --> {len(num_pass_subclust_reads)} clusters ({sum(num_pass_subclust_reads)} reads)')
                #
                # if we're on the last iteration output the clusters for subsequent analyses
                #
                if tvr_clust_iter == TVR_REFINE_ITERATIONS[-1]:
                    for sci,sub_clust in enumerate(init_refine_clust_dat[0]):
                        next_clust = [current_clust_inds[n] for n in sub_clust]
                        my_tvr_len = init_refine_clust_dat[7][sci]
                        if my_tvr_len <= 0:
                            out_blank_inds.extend(next_clust)
                            continue
                        if len(next_clust) < MIN_READS_PER_PHASE:
                            continue
                        tvrtel_lens = [init_refine_clust_dat[1][n] for n in sub_clust]
                        my_subtels = []
                        for tti,sri in enumerate(next_clust):
                            my_subtel_len = len(kmer_hit_dat[sri][6])-tvrtel_lens[tti]
                            my_subtel_seq_rev = kmer_hit_dat[sri][6][:my_subtel_len][::-1]
                            my_subtels.append(my_subtel_seq_rev)
                        out_clusters_with_tvrs.append((which_chr, [n for n in next_clust], my_subtels))
                        out_all_consensus_tvrs.append(init_refine_clust_dat[4][sci][:my_tvr_len])
            #
            current_iteration_clusters = next_iteration_clusters
            sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
            sys.stdout.flush()
            if print_stats:
                print(f' - {len(current_iteration_clusters)} clusters ({sum([len(n) for n in current_iteration_clusters])} reads)')
                print(f' - {len(out_blank_inds)} reads with blank TVR')
                print(f' - {len(out_unclustered_inds)} unclustered reads')
        #
        return [out_unclustered_inds,
                out_blank_inds,
                out_clusters_with_tvrs,
                out_all_consensus_tvrs]

    [new_unclustered_inds,
     blank_inds,
     clusters_with_tvrs,
     all_consensus_tvrs] = tvr_refinement(init_clusters, OUT_DIR_INIT, UNCLUST_CHR, 'initial clustering of all reads', print_stats=True)

    # combine unclustered reads from initial clustering with refinement iterations
    unclustered_inds += new_unclustered_inds

    #=====================================================#
    #
    # [2] SALVAGE UNCLUSTERED READS
    #
    #=====================================================#

    [salvaged_unclustered_inds,
     salvaged_blank_inds,
     salvaged_clusters_with_tvrs,
     salvaged_all_consensus_tvrs] = tvr_refinement([unclustered_inds], OUT_DIR_UNCLUST, UNCLUST_CHR, 'reanalyzing unclustered reads')
    print(f' - {len(salvaged_clusters_with_tvrs)} new candidate clusters found')

    # combine salvaged inds
    blank_inds += salvaged_blank_inds
    clusters_with_tvrs += salvaged_clusters_with_tvrs
    all_consensus_tvrs += salvaged_all_consensus_tvrs

    #=====================================================#
    #
    # [3] COLLAPSE CLUSTERS WITH SIMILAR TVRS
    #
    #=====================================================#

    sys.stdout.write(f'collapsing duplicates...')
    sys.stdout.flush()
    tt = time.perf_counter()
    collapse_clust_params['dendro_name'] = OUT_DIR_COLLAPSE + 'tvrs_dendrogram.png'
    collapse_clust_params['dist_in']     = OUT_DIR_COLLAPSE + 'tvrs_dist-matrix.npz'
    collapse_clust_params['fig_name']    = OUT_DIR_COLLAPSE + 'tvrs_plot.png'
    if ALWAYS_REPROCESS:
        rm(collapse_clust_params['dist_in'])
    #
    clustered_consensus_tvrs = cluster_consensus_tvrs(all_consensus_tvrs, KMER_METADATA, **collapse_clust_params)
    #
    # two clusters that each have readcounts of at least COLLAPSE_SMALL_REL * median_readcount are probably two alleles and shouldn't be merged
    #
    # redo single-linkage clustering but with stricter cutoffs for large clusters
    #
    n_blocked_merges = 0
    if COLLAPSE_LARGE_DIST < COLLAPSE_DIST and len(all_consensus_tvrs) > 1:
        collapse_dist_matrix = np.load(collapse_clust_params['dist_in'])['dist']
        clust_readcounts = [len(n[1]) for n in clusters_with_tvrs]
        median_group_readcount = read_weighted_median([sum([clust_readcounts[n] for n in m]) for m in clustered_consensus_tvrs])
        is_large = [n >= COLLAPSE_SMALL_REL * median_group_readcount for n in clust_readcounts]
        # disabled for somatic
        if COLLAPSE_BY_READCOUNT is False:
            is_large = [True for n in clust_readcounts]
        #
        constrained_groups = []
        for tvr_clust in clustered_consensus_tvrs:
            if sum([is_large[n] for n in tvr_clust]) < 2:
                constrained_groups.append(tvr_clust)
                continue
            group_root = {n:n for n in tvr_clust}
            group_members = {n:[n] for n in tvr_clust}
            group_edges = []
            for (ci, i) in enumerate(tvr_clust):
                for j in tvr_clust[ci+1:]:
                    if collapse_dist_matrix[i,j] <= COLLAPSE_DIST:
                        group_edges.append((collapse_dist_matrix[i,j], i, j))
            for (my_dist, i, j) in sorted(group_edges):
                (root_i, root_j) = (group_root[i], group_root[j])
                if root_i == root_j:
                    continue
                blocked = False
                for a in group_members[root_i]:
                    for b in group_members[root_j]:
                        if is_large[a] and is_large[b] and collapse_dist_matrix[a,b] > COLLAPSE_LARGE_DIST:
                            blocked = True
                if blocked:
                    n_blocked_merges += 1
                    continue
                for n in group_members[root_j]:
                    group_root[n] = root_i
                group_members[root_i].extend(group_members[root_j])
                del group_members[root_j]
            for k in group_members.keys():
                constrained_groups.append(sorted(group_members[k]))
        clustered_consensus_tvrs = [n[1] for n in sorted([(len(m), m) for m in constrained_groups], reverse=True)]
    #
    temp_clusters_with_tvrs = copy.deepcopy(clusters_with_tvrs)
    clusters_with_tvrs = []
    for tvr_clust in clustered_consensus_tvrs:
        clusters_with_tvrs.append((UNCLUST_CHR, sum([temp_clusters_with_tvrs[n][1] for n in tvr_clust], []), sum([temp_clusters_with_tvrs[n][2] for n in tvr_clust], [])))
    sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
    sys.stdout.flush()
    if len(temp_clusters_with_tvrs) == len(clusters_with_tvrs):
        print(' - no duplicates found')
    else:
        print(f' - {len(temp_clusters_with_tvrs)} clusters --> {len(clusters_with_tvrs)} clusters')
    if n_blocked_merges > 0:
        print(f' - {n_blocked_merges} skipped merges between clusters with large readcounts')
    del temp_clusters_with_tvrs

    # get subtels for reads with blank tvrs
    if len(blank_inds) >= MIN_READS_PER_PHASE:
        khd_subset = [copy.deepcopy(kmer_hit_dat[n]) for n in blank_inds]
        tvrtel_lens = quick_get_tvrtel_lens(khd_subset, KMER_METADATA)
        my_subtels = []
        for tti,sri in enumerate(blank_inds):
            my_subtel_len = len(kmer_hit_dat[sri][6])-tvrtel_lens[tti]
            my_subtel_seq_rev = kmer_hit_dat[sri][6][:my_subtel_len][::-1]
            my_subtels.append(my_subtel_seq_rev)
        clusters_with_tvrs.append((BLANK_CHR, [n for n in blank_inds], my_subtels))
        print('appending cluster of reads with blank TVR...')
        print(f' - {len(clusters_with_tvrs)} clusters')

    #=====================================================#
    #
    # [4] SUBTEL CLUSTER REFINEMENT
    #
    #=====================================================#

    if DO_SUBTEL_REFINE:
        sys.stdout.write('refining clusters [SUBTEL]...')
        sys.stdout.flush()
        if PRINT_PROGRESS:
            print()
        tt = time.perf_counter()
        final_clustered_read_inds = []
        n_reads = 0
        for sci, (my_chr, subclust_read_inds, my_subtels) in enumerate(clusters_with_tvrs):
            zfcn = str(sci).zfill(3)
            subtel_clust_params['dendro_name'] = OUT_DIR_SUBTEL + 'dendro/' + 'dendrogram_'  + zfcn + '.png'
            subtel_clust_params['dist_in']     = OUT_DIR_SUBTEL + 'npz/'    + 'dist-matrix_' + zfcn + '.npz'
            subtel_clust_params['samp_labels'] = None
            subtel_clust_params['dendrogram_title'] = zfcn
            if ALWAYS_REPROCESS:
                rm(subtel_clust_params['dist_in'])
            #
            subtel_clustdat = cluster_consensus_tvrs(my_subtels, KMER_METADATA, **subtel_clust_params)
            #
            num_pass_subclust_reads = []
            for subclust_inds in subtel_clustdat:
                subsubclust_read_inds = [subclust_read_inds[n] for n in subclust_inds]
                if len(subsubclust_read_inds) >= MIN_READS_PER_PHASE:
                    final_clustered_read_inds.append((my_chr, [n for n in subsubclust_read_inds], [my_subtels[n] for n in subclust_inds]))
                    num_pass_subclust_reads.append(len(subsubclust_read_inds))
                    n_reads += len(subsubclust_read_inds)
            #
            if PRINT_PROGRESS:
                print(f' - processed cluster {zfcn} ({len(subclust_read_inds)} reads) --> {len(num_pass_subclust_reads)} clusters ({sum(num_pass_subclust_reads)} reads)')
        sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
        sys.stdout.flush()
        print(f' - {len(final_clustered_read_inds)} clusters ({n_reads} reads)')
    #
    else:
        #print('skipping subtel cluster refinement...')
        final_clustered_read_inds = []
        for sci, (my_chr, subclust_read_inds, my_subtels) in enumerate(clusters_with_tvrs):
            if len(subclust_read_inds) >= MIN_READS_PER_PHASE:
                final_clustered_read_inds.append((my_chr, subclust_read_inds, my_subtels))

    #=====================================================#
    #
    # [5] FINAL RECLUSTERING
    #
    #=====================================================#

    sys.stdout.write('final reclustering to get TVRs and TLs for each allele...')
    sys.stdout.flush()
    if PRINT_PROGRESS:
        print()
    tt = time.perf_counter()

    subtels_out = []
    allele_outdat = []
    allele_consensus = []
    for plot_num, (my_chr, current_clust_inds, rev_subtels) in enumerate(final_clustered_read_inds):
        current_clust_inds = sorted(current_clust_inds)
        khd_subset = [copy.deepcopy(kmer_hit_dat[n]) for n in current_clust_inds]
        rlens_subset = [my_rlens[n] for n in current_clust_inds]
        #
        zfcn = str(plot_num).zfill(3)
        final_clust_params['fig_name'] = f'{OUT_DIR_FINAL}dendro/dendrogram_{zfcn}.png'
        final_clust_params['dist_in']  = f'{OUT_DIR_FINAL}npz/dist-matrix_{zfcn}.npz'
        final_clust_params['save_msa'] = f'{OUT_DIR_FINAL}fa/consensus_{zfcn}.fa'
        final_clust_params['my_chr']   = my_chr
        if ALWAYS_REPROCESS:
            rm(final_clust_params['dist_in'])
            rm(final_clust_params['save_msa'])
        #
        solo_clustdat = cluster_tvrs(khd_subset, KMER_METADATA, **final_clust_params)
        #
        my_tsvdat = get_allele_tsv_dat(khd_subset, solo_clustdat, UNCLUST_CHR, UNCLUST_POS, rlens_subset, gatd_params)
        for sci,subclust_inds in enumerate(solo_clustdat[0]):
            subclust_read_inds = [current_clust_inds[n] for n in subclust_inds]
            for i,sri in enumerate(subclust_read_inds):
                subtels_out.append((f'cluster-{len(allele_outdat)}_read-{i}_{my_rnames[sri]}', rev_subtels[subclust_inds[i]][::-1]))
            allele_outdat.append(my_tsvdat[sci])
            allele_consensus.append(solo_clustdat[4][sci])
        #
        telcompplot_fn = f'{OUT_DIR_FINAL}results/reads_{zfcn}.png'
        telcompcons_fn = f'{OUT_DIR_FINAL}results/consensus_{zfcn}.png'
        if PLOT_FINAL_CLUST:
            if DONT_OVERWRITE_PLOTS is False or (exists_and_is_nonzero(telcompplot_fn) is False and exists_and_is_nonzero(telcompcons_fn) is False):
                make_tvr_plots(khd_subset, solo_clustdat, my_chr, UNCLUST_POS, telcompplot_fn, telcompcons_fn, mtp_params)
        #
        if PRINT_PROGRESS:
            print(f' - processed cluster {zfcn} ({len(current_clust_inds)} reads)')
        #
    sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
    sys.stdout.flush()

    # fill out allele id fields (there are no multimapped alleles at this point)
    for i,atdat in enumerate(allele_outdat):
        ALLELE_TEL_DAT.append([n for n in atdat])
        ALLELE_TEL_DAT[-1][3] = str(i)

    #=====================================================#
    #
    # [6] SUBTEL ANCHORING
    #
    #=====================================================#

    DO_NOT_MERGE = []
    if SKIP_ANCHORING is False:
        aln_log = ALIGNED_SUBTELS + '.log'
        aln_sam = ALIGNED_SUBTELS + '.sam'
        aln_bam = ALIGNED_SUBTELS + '.bam'
        if ALWAYS_REPROCESS or exists_and_is_nonzero(aln_bam) is False:
            sys.stdout.write('aligning subtels to reference...')
            sys.stdout.flush()
            tt = time.perf_counter()
            #
            with gzip.open(UNANCHORED_SUBTELS, 'wt') as f:
                for n in subtels_out:
                    if len(n[1]) > 0:
                        f.write(f'>{n[0]}\n{n[1]}\n')
                for n in interstitial_subtels:
                    if len(n[1]) > 0:
                        f.write(f'>{n[0]}\n{n[1]}\n')
            aln_preset = {'ont':'map-ont', 'hifi':'map-hifi'}[READ_TYPE]
            cmd = f'{MINIMAP2_EXE} -ax {aln_preset} -Y -t {NUM_PROCESSES} -o {aln_sam} {TELOGATOR_REF} {UNANCHORED_SUBTELS}'
            if len(cmd):
                with open(aln_log, 'w') as f:
                    try:
                        subprocess.check_output(cmd.split(' '), stderr=f, text=True)
                    except subprocess.CalledProcessError as exc:
                        print('Error: alignment command returned an error:', exc.returncode)
                        print()
                        print(exc.output)
                        print()
                        print('Here is the command we tried to run:')
                        print()
                        print(cmd)
                        print()
                        exit(1)
            if exists_and_is_nonzero(aln_sam) is False:
                print()
                print('Error: subtel alignment failed. Check the log:')
                print(f'{aln_log}')
                exit(1)
            #
            pysam.sort("-o", aln_bam, aln_sam)
            pysam.index(aln_bam)
            rm(aln_sam)
            sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
            sys.stdout.flush()
            if exists_and_is_nonzero(aln_bam) is False:
                print('Error: failed to create subtel bam')
                exit(1)

        #
        # get anchors from subtel alignment
        #
        print('getting anchors from alignment...')
        ALIGNMENTS_BY_RNAME = {}
        samfile = pysam.AlignmentFile(aln_bam, "rb")
        for aln in samfile.fetch(until_eof=True):
            my_ref = aln.reference_name if aln.reference_name is not None else '*'
            sam_line = [aln.query_name or '*', str(aln.flag), my_ref, str(aln.reference_start + 1), str(aln.mapping_quality), aln.cigarstring or '', '*', '0', '0', aln.query_sequence or '']
            [rnm, pos, read_pos_1, read_pos_2, ref, pos1, pos2, orientation, mapq, rdat] = parse_read(sam_line)
            my_as = aln.get_tag('AS') if aln.has_tag('AS') else None
            my_de = aln.get_tag('de') if aln.has_tag('de') else None
            if rnm not in ALIGNMENTS_BY_RNAME:
                ALIGNMENTS_BY_RNAME[rnm] = []
            ALIGNMENTS_BY_RNAME[rnm].append([read_pos_1, read_pos_2, ref, pos1, pos2, orientation, mapq, rdat, my_as, my_de])
        samfile.close()
        #
        top_alns_by_cluster = {}
        arm_votes_by_cluster = {}
        best_mapq_by_readname = {}
        interstitial_anchors = {}
        for readname in ALIGNMENTS_BY_RNAME:
            #
            # parse interstitial telomere region anchors (possible fusions)
            #
            if readname[:12] == 'interstitial':
                original_readname = '_'.join(readname.split('_')[2:])
                original_readlen = int(readname.split('_')[1])
                if original_readname not in interstitial_anchors:
                    interstitial_anchors[original_readname] = [None, None]
                sorted_choices = []
                #print(readname)
                for i,aln in enumerate(ALIGNMENTS_BY_RNAME[readname]):
                    my_refbuild = aln[2]
                    if my_refbuild == '*':
                        continue
                    # check for known interstitial regions
                    my_refpos = None
                    l_vs_r = None
                    if readname[:17] == 'interstitial-left':
                        l_vs_r = 0
                        my_refpos = aln[4]
                    elif readname[:18] == 'interstitial-right':
                        l_vs_r = 1
                        my_refpos = aln[3]
                    #print(aln[:7], annotate_interstitial_tel(my_refbuild, my_refpos))
                    if annotate_interstitial_tel(my_refbuild, my_refpos) is False:
                        read_span = abs(aln[1] - aln[0])
                        my_mapq = aln[6]
                        sorted_choices.append((my_mapq, read_span, (len(aln[7]), original_readlen), l_vs_r,
                                               my_refbuild, my_refpos, copy.deepcopy(aln[:7]))) # sorting first by mapq, then by span
                if sorted_choices:
                    sorted_choices = sorted(sorted_choices, reverse=True)
                    top_choice = sorted_choices[0]
                    interstitial_anchors[original_readname][top_choice[3]] = top_choice
            #
            # parse subtel anchors
            #
            elif readname[:7] == 'cluster':
                original_readname = '_'.join(readname.split('_')[2:])
                sorted_choices = []
                for i,aln in enumerate(ALIGNMENTS_BY_RNAME[readname]):
                    my_mapq = aln[6]
                    my_as = aln[8] if aln[8] is not None else -1
                    my_de = aln[9] if aln[9] is not None else 1.
                    sorted_choices.append((my_as, -my_de, my_mapq, -i)) # sorting first by alignment score, then by divergence
                    if original_readname not in best_mapq_by_readname:
                        best_mapq_by_readname[original_readname] = my_mapq
                    elif my_mapq > best_mapq_by_readname[original_readname]:
                        best_mapq_by_readname[original_readname] = my_mapq
                sorted_choices = sorted(sorted_choices, reverse=True)
                top_i = -sorted_choices[0][3]
                my_cluster = int(readname.split('_')[0][8:])
                if my_cluster not in top_alns_by_cluster:
                    top_alns_by_cluster[my_cluster] = []
                top_alns_by_cluster[my_cluster].append((readname, copy.deepcopy(ALIGNMENTS_BY_RNAME[readname][top_i])))
                #
                # each read votes for its highest-scoring alignment, weighted by that AS, split evenly between tied arms
                #
                best_by_arm = {}
                for aln in ALIGNMENTS_BY_RNAME[readname]:
                    if aln[2] == '*' or aln[8] is None:
                        continue
                    my_arm = aln[2].split('_')[1]
                    if my_arm not in best_by_arm or aln[8] > best_by_arm[my_arm][8]:
                        best_by_arm[my_arm] = aln
                if best_by_arm:
                    read_best_as = max([n[8] for n in best_by_arm.values()])
                    top_arms = [k for k in best_by_arm if best_by_arm[k][8] == read_best_as]
                    if my_cluster not in arm_votes_by_cluster:
                        arm_votes_by_cluster[my_cluster] = []
                    arm_votes_by_cluster[my_cluster].append((readname, {k:(read_best_as/len(top_arms), copy.deepcopy(best_by_arm[k])) for k in top_arms}))
        #
        # annotate possible tel fusions
        #
        tel_fusion_plot_num = 0
        for readname,anchor_dat in interstitial_anchors.items():
            if anchor_dat[0] is not None and anchor_dat[1] is not None:
                # require both anchors have mapq > 0
                if anchor_dat[0][0] > 0 and anchor_dat[1][0] > 0:
                    #print(readname, readname in interstitial_khd_by_readname)
                    #print(anchor_dat[0])
                    #print(anchor_dat[1])
                    if PLOT_TEL_FUSIONS:
                        plot_fn = TEL_FUSION_DIR + 'fusion_' + str(tel_fusion_plot_num).zfill(5) + '.png'
                        khd_tuple = (interstitial_khd_by_readname[readname], interstitial_khd_rev_by_readname[readname])
                        plot_fusion(readname, anchor_dat[0], anchor_dat[1], khd_tuple, KMER_METADATA, plot_fn)
                    tel_fusion_plot_num += 1
        #
        # check for alleles whose reads anchor to different arms and whose subtels diverge
        #
        if SUBTEL_SPLIT_MODE != 'off':
            sys.stdout.write('checking for alleles with divergent subtels...')
            sys.stdout.flush()
            tt = time.perf_counter()
            subtel_seq_by_readname = {n[0]:n[1] for n in subtels_out}
            subtel_split_report = []
            for clustnum in sorted(top_alns_by_cluster.keys()):
                split_pieces = [clustnum]
                kept_arms = []
                reported_arms = []
                while True:
                    readnames_by_arm = {}
                    for (readname,aln) in top_alns_by_cluster[clustnum]:
                        if aln[2] != '*' and readname in subtel_seq_by_readname:
                            my_arm = aln[2].split('_')[1]
                            if my_arm in reported_arms:
                                continue
                            if my_arm not in readnames_by_arm:
                                readnames_by_arm[my_arm] = []
                            readnames_by_arm[my_arm].append(readname)
                    sorted_arms = [n[1] for n in sorted([(-len(readnames_by_arm[k]), k) for k in readnames_by_arm.keys()])]
                    candidate_arms = [n for n in sorted_arms[1:] if n not in kept_arms]
                    if len(candidate_arms) == 0:
                        break
                    (arm_1, arm_2) = (sorted_arms[0], candidate_arms[0])
                    n_anchored = sum([len(n) for n in readnames_by_arm.values()])
                    # candidates are sorted by read count, so if this one is too small the rest are too
                    if len(readnames_by_arm[arm_2]) < max(SUBTEL_SPLIT_MIN_READS, SPLIT_MIN_FRAC * n_anchored):
                        break
                    (div_pos, div_dat) = find_subtel_divergence([subtel_seq_by_readname[n] for n in readnames_by_arm[arm_1]], [subtel_seq_by_readname[n] for n in readnames_by_arm[arm_2]])
                    if div_pos is None:
                        kept_arms.append(arm_2)
                        continue
                    my_action = 'reported'
                    if SUBTEL_SPLIT_MODE != 'split':
                        reported_arms.append(arm_2)
                    elif len(readnames_by_arm[arm_1]) < MIN_READS_PER_PHASE or len(readnames_by_arm[arm_2]) < MIN_READS_PER_PHASE:
                        my_action = 'not split (too few reads)'
                        kept_arms.append(arm_2)
                    else:
                        # move the reads anchored to the second arm into a new allele (same tvr, so read TLs are unchanged)
                        new_clustnum = len(ALLELE_TEL_DAT)
                        move_rnames = set(['_'.join(n.split('_')[2:]) for n in readnames_by_arm[arm_2]])
                        old_dat = ALLELE_TEL_DAT[clustnum]
                        read_cols = [old_dat[5].split(','), old_dat[6].split(','), old_dat[7].split(','), old_dat[10].split(',')]
                        keep_inds = []
                        move_inds = []
                        for i in range(len(read_cols[3])):
                            if read_cols[3][i] in move_rnames:
                                move_inds.append(i)
                            else:
                                keep_inds.append(i)
                        new_dats = []
                        for my_inds in [keep_inds, move_inds]:
                            my_dat = [n for n in old_dat]
                            my_tls = [int(read_cols[0][i]) for i in my_inds]
                            my_dat[4]  = str(int(choose_tl_from_observations(my_tls, ALLELE_TL_METHOD)))
                            my_dat[5]  = ','.join([read_cols[0][i] for i in my_inds])
                            my_dat[6]  = ','.join([read_cols[1][i] for i in my_inds])
                            my_dat[7]  = ','.join([read_cols[2][i] for i in my_inds])
                            my_dat[10] = ','.join([read_cols[3][i] for i in my_inds])
                            new_dats.append(my_dat)
                        new_dats[1][3] = str(new_clustnum)
                        ALLELE_TEL_DAT[clustnum] = new_dats[0]
                        ALLELE_TEL_DAT.append(new_dats[1])
                        allele_consensus.append(allele_consensus[clustnum])
                        move_qnames = set(readnames_by_arm[arm_2])
                        old_votes = []
                        if clustnum in arm_votes_by_cluster:
                            old_votes = arm_votes_by_cluster[clustnum]
                        top_alns_by_cluster[new_clustnum] = [n for n in top_alns_by_cluster[clustnum] if n[0] in move_qnames]
                        top_alns_by_cluster[clustnum] = [n for n in top_alns_by_cluster[clustnum] if n[0] not in move_qnames]
                        arm_votes_by_cluster[new_clustnum] = [n for n in old_votes if n[0] in move_qnames]
                        arm_votes_by_cluster[clustnum] = [n for n in old_votes if n[0] not in move_qnames]
                        split_pieces.append(new_clustnum)
                        my_action = f'split (new allele {new_clustnum})'
                    subtel_split_report.append((clustnum, arm_1, len(readnames_by_arm[arm_1]), arm_2, len(readnames_by_arm[arm_2]), div_pos, my_action))
                # none of the pieces of a split allele should be merged back together
                for i in range(len(split_pieces)):
                    for j in range(i+1, len(split_pieces)):
                        DO_NOT_MERGE.append((str(split_pieces[i]), str(split_pieces[j])))
            with open(OUT_DIR_ANCHOR + 'subtel_divergence.tsv', 'w') as f:
                f.write('#allele_id\tarm_1\treads_1\tarm_2\treads_2\tdivergence_dist_from_tvr\taction\n')
                for n in subtel_split_report:
                    f.write('\t'.join([str(m) for m in n]) + '\n')
            sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
            sys.stdout.flush()
            print(f' - {len(subtel_split_report)} divergent subtels found in {len(set([n[0] for n in subtel_split_report]))} alleles with reads anchored to multiple arms')
            for n in subtel_split_report:
                print(f'   allele {n[0]}: {n[1]} ({n[2]} reads) / {n[3]} ({n[4]} reads), diverging {n[5]} bp from tvr -> {n[6]}')
        #
        # subtel assignment
        #
        arm_score_report = []
        for clustnum in sorted(top_alns_by_cluster.keys()):
            chr_arm_scores = {}
            contig_scores = {}
            anchors_by_ref = {}
            readnames_by_ref = {}
            my_votes = arm_votes_by_cluster.get(clustnum, [])
            for (readname,arm_dat) in my_votes:
                for (my_chr,(my_weight,aln)) in arm_dat.items():
                    my_ref = aln[2]
                    my_anchor = aln[4] # second refpos is always anchor coord?
                    if my_chr not in chr_arm_scores:
                        chr_arm_scores[my_chr] = 0.
                    if my_ref not in contig_scores:
                        contig_scores[my_ref] = 0.
                        anchors_by_ref[my_ref] = []
                        readnames_by_ref[my_ref] = []
                    chr_arm_scores[my_chr] += my_weight
                    contig_scores[my_ref] += my_weight
                    anchors_by_ref[my_ref].append(my_anchor)
                    readnames_by_ref[my_ref].append(readname)
            total_score = sum(chr_arm_scores.values())
            if total_score > 0:
                arm_score_report.append((clustnum, len(my_votes), sorted([(chr_arm_scores[k]/total_score, k) for k in chr_arm_scores], reverse=True)))
            #
            my_anchors = []
            if total_score > 0:
                sorted_chr_scores = sorted([(chr_arm_scores[k]/total_score, k) for k in chr_arm_scores], reverse=True)
                my_anchors = [n[1] for n in sorted_chr_scores if n[0] >= ANCHORING_ASSIGNMENT_FRAC]
            else:
                pass # all unmapped
            #
            if len(my_anchors):
                anchor_pos = []
                ref_builds = []
                my_chrs    = []
                for my_chr in my_anchors:
                    best_ref = sorted([(contig_scores[k], k) for k in contig_scores if k.split('_')[1] == my_chr], reverse=True)[0][1]
                    anchor_pos.append(str(int(np.median(anchors_by_ref[best_ref]))))
                    ref_builds.append(best_ref.split('_')[0])
                    my_chrs.append(my_chr)
                ALLELE_TEL_DAT[clustnum][0] = ','.join(my_chrs)    # assign chr
                ALLELE_TEL_DAT[clustnum][1] = ','.join(anchor_pos) # assign pos
                ALLELE_TEL_DAT[clustnum][2] = ','.join(ref_builds) # assign ref builds
                # annotate alignments to known interstitial telomere regions
                any_interstitial = any([annotate_interstitial_tel(ref_builds[n]+'_'+my_chrs[n], int(anchor_pos[n])) for n in range(len(my_chrs))])
                if any_interstitial:
                    ALLELE_TEL_DAT[clustnum][3] += INTERSTITIAL_FLAG
                # assign mapq values
                clust_readnames = ALLELE_TEL_DAT[clustnum][10].split(',')
                clust_mapq = []
                for og_readname in clust_readnames:
                    if og_readname in best_mapq_by_readname:
                        clust_mapq.append(best_mapq_by_readname[og_readname])
                    else:
                        clust_mapq.append(0)
                ALLELE_TEL_DAT[clustnum][7] = ','.join([str(n) for n in clust_mapq])

        # write out per-allele arm scores (for debugging)
        with open(ARM_VOTE_SCORES, 'w') as f:
            f.write('#allele_id\tanchored_reads\tarm_scores\n')
            for (clustnum, n_votes, sorted_scores) in arm_score_report:
                f.write(f'{ALLELE_TEL_DAT[clustnum][3]}\t{n_votes}\t' + ','.join([f'{k}:{v:.3f}' for (v,k) in sorted_scores]) + '\n')

        # resort out allele dat by chr & atl & pos
        sorted_ad_inds = sorted([(LEXICO_2_IND[n[0].split(',')[0][:-1]], n[0].split(',')[0][-1], -1 * int(n[4]), int(n[1].split(',')[0]), i) for i,n in enumerate(ALLELE_TEL_DAT)])
        ALLELE_TEL_DAT = [ALLELE_TEL_DAT[n[4]] for n in sorted_ad_inds]

    #=====================================================#
    #
    # [7] COLLAPSE SIMILAR ALLELES MAPPED NEAR EACH OTHER
    #
    #=====================================================#

    if not(SKIP_COLLAPSE):
        sys.stdout.write('merging similar alleles...')
        sys.stdout.flush()
        tt = time.perf_counter()
        n_alleles_before_collapsing = len(ALLELE_TEL_DAT)
        random.seed(RNG_SEED)
        #
        # [t1] any two alleles on the same arm merge if dist <= COLLAPSE_DIST (or <= COLLAPSE_LARGE_DIST if neither allele is small)
        # [t2] a small allele merges into its closest larger allele on the same arm, if dist <= COLLAPSE_SMALL_DIST
        #  - if the arm has < 2 well-covered alleles besides it, only merge into an allele anchored to the same ref contig
        # [t3] small alleles with no partner on their own arm: check alleles on other arms with dist <= COLLAPSE_CROSS_DIST (optional)
        # [t4] any two alleles anchored to the same ref contig merge if the shorter tvr is a prefix of the longer one
        #
        my_arms = [n[0].split(',')[0] for n in ALLELE_TEL_DAT]
        my_readcounts = [len(n[5].split(',')) for n in ALLELE_TEL_DAT]
        median_readcount = read_weighted_median(my_readcounts)
        is_small = [bool(n / median_readcount <= COLLAPSE_SMALL_REL) for n in my_readcounts]
        # disabled for somatic
        if COLLAPSE_BY_READCOUNT is False:
            is_small = [False for n in my_readcounts]
        # precompute pairwise TVR distances, dist for blank TVRs is None
        collapse_dist = {}
        for i in range(len(ALLELE_TEL_DAT)):
            for j in range(i+1, len(ALLELE_TEL_DAT)):
                if my_arms[i] == my_arms[j] or (COLLAPSE_CROSS_DIST > 0 and (is_small[i] or is_small[j])):
                    tvr_i, tvr_j = ALLELE_TEL_DAT[i][9], ALLELE_TEL_DAT[j][9]
                    collapse_dist[(i,j)] = collapse_dist[(j,i)] = quick_compare_tvrs(tvr_i, tvr_j) if len(tvr_i) and len(tvr_j) else None
        # pairs split apart by the subtel check that won't be merged back together
        ind_by_id = {strip_allele_flags(n[3]):i for i,n in enumerate(ALLELE_TEL_DAT)}
        blocked_pairs = set()
        for (id_1, id_2) in DO_NOT_MERGE:
            if id_1 in ind_by_id and id_2 in ind_by_id:
                blocked_pairs.add((ind_by_id[id_1], ind_by_id[id_2]))
                blocked_pairs.add((ind_by_id[id_2], ind_by_id[id_1]))
        merge_pairs = []
        # [t1]
        for i in range(len(ALLELE_TEL_DAT)):
            for j in range(i+1, len(ALLELE_TEL_DAT)):
                if my_arms[i] == my_arms[j]:
                    if (INTERSTITIAL_FLAG in get_allele_flags(ALLELE_TEL_DAT[i][3])) != (INTERSTITIAL_FLAG in get_allele_flags(ALLELE_TEL_DAT[j][3])):
                        continue
                    my_dist = collapse_dist[(i,j)]
                    if my_dist is not None and my_dist <= COLLAPSE_DIST and (i,j) not in blocked_pairs:
                        if is_small[i] or is_small[j] or my_dist <= COLLAPSE_LARGE_DIST:
                            merge_pairs.append((i, j, my_dist, 1))
        # [t2]
        for i in range(len(ALLELE_TEL_DAT)):
            if is_small[i] is False or my_arms[i] in [UNCLUST_CHR, BLANK_CHR]:
                continue
            # interstitial alleles can only merge into other interstitial alleles (and non-interstitial into non-interstitial)
            i_interstitial = INTERSTITIAL_FLAG in get_allele_flags(ALLELE_TEL_DAT[i][3])
            same_arm = [j for j in range(len(ALLELE_TEL_DAT)) if j != i and my_arms[j] == my_arms[i] and my_readcounts[j] > my_readcounts[i]]
            same_arm = [j for j in same_arm if (INTERSTITIAL_FLAG in get_allele_flags(ALLELE_TEL_DAT[j][3])) == i_interstitial]
            n_big = len([j for j in same_arm if is_small[j] is False])
            # just compare prefixes, small alleles are often reads that ended partway through another allele's longer tvr
            candidates = []
            for j in same_arm:
                if collapse_dist[(i,j)] is not None and (i,j) not in blocked_pairs:
                    prefix_dist = quick_compare_tvrs(ALLELE_TEL_DAT[i][9], ALLELE_TEL_DAT[j][9][:len(ALLELE_TEL_DAT[i][9])])
                    candidates.append((min(collapse_dist[(i,j)], prefix_dist), j))
            candidates = sorted(candidates)
            if candidates:
                same_contig = ALLELE_TEL_DAT[i][2].split(',')[0] == ALLELE_TEL_DAT[candidates[0][1]][2].split(',')[0]
                if candidates[0][0] <= COLLAPSE_SMALL_DIST and (n_big >= 2 or same_contig):
                    merge_pairs.append((i, candidates[0][1], candidates[0][0], 2))
                    continue
            # [t3]
            if COLLAPSE_CROSS_DIST > 0 and i_interstitial is False:
                other_arms = [j for j in range(len(ALLELE_TEL_DAT)) if j != i and my_arms[j] != my_arms[i] and my_readcounts[j] > my_readcounts[i] and INTERSTITIAL_FLAG not in get_allele_flags(ALLELE_TEL_DAT[j][3])]
                candidates = sorted([(collapse_dist[(i,j)], j) for j in other_arms if collapse_dist[(i,j)] is not None and (i,j) not in blocked_pairs])
                if candidates and candidates[0][0] <= COLLAPSE_CROSS_DIST:
                    merge_pairs.append((i, candidates[0][1], candidates[0][0], 3))
        # [t4]
        pref_merged = set()
        if COLLAPSE_PREF_DIST > 0:
            for i in range(len(ALLELE_TEL_DAT)):
                for j in range(i+1, len(ALLELE_TEL_DAT)):
                    if my_arms[i] != my_arms[j] or my_arms[i] in [UNCLUST_CHR, BLANK_CHR] or (i,j) in blocked_pairs:
                        continue
                    if ALLELE_TEL_DAT[i][2].split(',')[0] != ALLELE_TEL_DAT[j][2].split(',')[0]:
                        continue
                    if (INTERSTITIAL_FLAG in get_allele_flags(ALLELE_TEL_DAT[i][3])) != (INTERSTITIAL_FLAG in get_allele_flags(ALLELE_TEL_DAT[j][3])):
                        continue
                    (tvr_short, tvr_long) = sorted([ALLELE_TEL_DAT[i][9], ALLELE_TEL_DAT[j][9]], key=len)
                    if len(tvr_short) == 0:
                        continue
                    pref_dist = quick_compare_tvrs(tvr_short, tvr_long[:len(tvr_short)])
                    if pref_dist <= COLLAPSE_PREF_DIST:
                        merge_pairs.append((i, j, pref_dist, 4))
                        pref_merged.add(i)
                        pref_merged.add(j)
        #
        # group the merges (merge each group into its allele with the most reads)
        #
        group_of = list(range(len(ALLELE_TEL_DAT)))
        for (i, j, my_dist, my_tier) in merge_pairs:
            (old_group, new_group) = (group_of[i], group_of[j])
            if old_group != new_group:
                group_of = [new_group if n == old_group else n for n in group_of]
        groups = {}
        for i in range(len(ALLELE_TEL_DAT)):
            groups.setdefault(group_of[i], []).append(i)
        #
        if DEBUG_COLLAPSE:
            for (i, j, my_dist, my_tier) in merge_pairs:
                print(ALLELE_TEL_DAT[i][9])
                print(ALLELE_TEL_DAT[j][9])
                print()
                print(f'DEBUG: [tier {my_tier}] ({ALLELE_TEL_DAT[i][3]}) vs. ({ALLELE_TEL_DAT[j][3]}): {my_dist}')
                print()
        #
        merge_links = {}
        for (i, j, my_dist, my_tier) in merge_pairs:
            if (i,j) not in merge_links or my_tier < merge_links[(i,j)][1]:
                merge_links[(i,j)] = (my_dist, my_tier)
        #
        collapsed_dat = []
        plot_num = 0
        for group_inds in sorted(groups.values()):
            # keep the allele with the most reads, absorb the rest in order of decreasing readcount
            group_order = [n[1] for n in sorted([(-my_readcounts[n], n) for n in group_inds])]
            if len(group_order) > 1:
                plot_fn_col2 = OUT_DIR_COL2 + f'merge_{str(plot_num).zfill(3)}.png'
                plot_num += 1
                if exists_and_is_nonzero(plot_fn_col2) is False or DONT_OVERWRITE_PLOTS is False:
                    my_links = [f'{ALLELE_TEL_DAT[i][3]}->{ALLELE_TEL_DAT[j][3]} (tier {my_tier}, {my_dist:.3f})' for ((i, j), (my_dist, my_tier)) in sorted(merge_links.items()) if i in group_inds]
                    plot_some_tvrs([ALLELE_TEL_DAT[n][9] for n in group_order],
                                   [' '.join(ALLELE_TEL_DAT[n][:3]) + f' ({ALLELE_TEL_DAT[n][3]}, {my_readcounts[n]} reads)' for n in group_order],
                                   KMER_METADATA,
                                   plot_fn_col2,
                                   custom_plot_params={'custom_title':', '.join(my_links)})
            merged_dat = [n for n in ALLELE_TEL_DAT[group_order[0]]]
            for n in group_order[1:]:
                absorbed_dat = [m for m in ALLELE_TEL_DAT[n]]
                tvr_adj = int(absorbed_dat[8]) - int(merged_dat[8])
                absorbed_dat[5] = ','.join([str(int(m) + tvr_adj) for m in absorbed_dat[5].split(',')])
                which_ind, merged_dat = merge_allele_tsv_dat(merged_dat, absorbed_dat, ALLELE_TL_METHOD)
            # [t4] merges keep the longest tvr of the alleles they joined (read TLs are shifted accordingly)
            pref_inds = [n for n in group_inds if n in pref_merged]
            if pref_inds:
                longest = sorted(pref_inds, key=lambda n: (-int(ALLELE_TEL_DAT[n][8]), -my_readcounts[n]))[0]
                tvr_adj = int(ALLELE_TEL_DAT[longest][8]) - int(merged_dat[8])
                if tvr_adj > 0:
                    merged_dat[8] = ALLELE_TEL_DAT[longest][8]
                    merged_dat[9] = ALLELE_TEL_DAT[longest][9]
                    merged_dat[5] = ','.join([str(int(m) - tvr_adj) for m in merged_dat[5].split(',')])
                    merged_dat[4] = str(int(choose_tl_from_observations([int(m) for m in merged_dat[5].split(',')], ALLELE_TL_METHOD)))
                    # list the allele whose tvr we kept first, the final tvr plot takes the consensus from the first id
                    merged_ids = merged_dat[3].split(',')
                    merged_ids.remove(ALLELE_TEL_DAT[longest][3])
                    merged_dat[3] = ','.join([ALLELE_TEL_DAT[longest][3]] + merged_ids)
            collapsed_dat.append(merged_dat)
        ALLELE_TEL_DAT = collapsed_dat
        sys.stdout.write(' (' + str(int(time.perf_counter() - tt)) + ' sec)\n')
        sys.stdout.flush()
        print(f' - {n_alleles_before_collapsing} --> {len(ALLELE_TEL_DAT)} alleles')

    #
    # flag alleles with far fewer reads than expected, as they usually represent artifacts
    #
    my_readcounts = [len(n[5].split(',')) for n in ALLELE_TEL_DAT]
    ref_readcounts = [my_readcounts[i] for i,n in enumerate(ALLELE_TEL_DAT) if n[0].split(',')[0] not in [UNCLUST_CHR, BLANK_CHR] and INTERSTITIAL_FLAG not in get_allele_flags(n[3])]
    if len(ref_readcounts) == 0:
        ref_readcounts = my_readcounts
    if len(ref_readcounts):
        min_readcount = LOWCOUNT_REL * read_weighted_median(ref_readcounts)
        num_flagged = 0
        for i in range(len(ALLELE_TEL_DAT)):
            if my_readcounts[i] < min_readcount:
                ALLELE_TEL_DAT[i][3] += LOW_READCOUNT_FLAG
                num_flagged += 1
        print(f'flagged {num_flagged} alleles with < {min_readcount:.1f} reads ({LOWCOUNT_REL} x median readcount)')

    #=====================================================#
    #
    # [8] WRITE OUT THE FINAL RESULTS
    #
    #=====================================================#

    # change chrB to chrU if any blank clusters are unanchored, to simplify output
    for i in range(len(ALLELE_TEL_DAT)):
        ALLELE_TEL_DAT[i][0] = ALLELE_TEL_DAT[i][0].replace(BLANK_CHR, UNCLUST_CHR)

    print('writing allele TL results to "' + FINAL_TSV.split('/')[-1] + '"...')
    with open(FINAL_TSV, 'w') as f:
        f.write('#chr' + '\t' +
                'position' + '\t' +
                'ref_samp' + '\t' +
                'allele_id' + '\t' +
                'TL_' + ALLELE_TL_METHOD + '\t' +
                'read_TLs' + '\t' +
                'read_lengths' + '\t' +
                'read_mapq' + '\t' +
                'tvr_len' + '\t' +
                'tvr_consensus' + '\t' +
                'supporting_reads' + '\n')
        for n in ALLELE_TEL_DAT:
            f.write('\t'.join(n) + '\n')

    #
    # violin plot
    #
    if SKIP_ANCHORING is False:
        atl_by_arm = [{} for n in range(max(1,VIOLIN_PLOIDY))]
        for atd in ALLELE_TEL_DAT:
            my_chr = atd[0].split(',')[0]
            my_tvr_len = int(atd[8])
            if my_chr in [UNCLUST_CHR, BLANK_CHR]:
                my_chr = 'unanchored'
            my_flags = get_allele_flags(atd[3])
            if INTERSTITIAL_FLAG in my_flags or LOW_READCOUNT_FLAG in my_flags:
                continue # don't include interstitial or low readcount alleles in violin
            for i in range(len(atl_by_arm)):
                if my_chr not in atl_by_arm[i]:
                    atl_by_arm[i][my_chr] = [my_tvr_len + int(n) for n in atd[5].split(',')]
                    break
        vparams = {'norm_by_readcount':False,
                   'include_unanchored':False,
                   'p_ymax':VIOLIN_YMAX,
                   'q_ymax':VIOLIN_YMAX,
                   'y_step':VIOLIN_TICK,
                   'y_label':'<-- q      ATL      p -->'}
        tel_len_violin_plot(atl_by_arm, VIOLIN_ATL, custom_plot_params=vparams)

    #
    # plot all final tvrs
    #
    tvrs_to_plot = []
    tvr_labels_to_plot = []
    readcounts_to_plot = []
    clustdat_to_plot = [[[]], [[]], [[]], []]
    current_i = 0
    num_alleles_too_short = 0
    num_alleles_interstitial = 0
    num_alleles_lowcount = 0
    num_alleles_unmapped = 0
    num_pass_alleles = 0
    readlens_final = []
    readcount_fail_final_filters = [0, 0, 0, 0]
    for atd in ALLELE_TEL_DAT:
        my_id = int(strip_allele_flags(atd[3].split(',')[0]))
        my_flags = get_allele_flags(atd[3])
        my_rep_atl = int(atd[4])
        #my_max_atl = max([int(n) for n in atd[5].split(',')])
        my_tvr_len = int(atd[8])
        n_reads = len(atd[6].split(','))
        if atd[0] in [UNCLUST_CHR, BLANK_CHR]:
            num_alleles_unmapped += 1
            readcount_fail_final_filters[0] += n_reads
            continue
        if my_tvr_len + my_rep_atl < MIN_ATL_FOR_FINAL_PLOTTING:
            num_alleles_too_short += 1
            readcount_fail_final_filters[1] += n_reads
            continue
        if INTERSTITIAL_FLAG in my_flags:
            num_alleles_interstitial += 1
            readcount_fail_final_filters[2] += n_reads
            continue
        if LOW_READCOUNT_FLAG in my_flags:
            num_alleles_lowcount += 1
            readcount_fail_final_filters[3] += n_reads
            continue
        num_pass_alleles += 1
        if int(atd[8]) <= 0:
            my_annot = str(atd[3]) + 'b'
        else:
            my_annot = str(atd[3])
        readlens_final.extend([int(n) for n in atd[6].split(',')])
        tvrs_to_plot.append(allele_consensus[my_id][:my_tvr_len+my_rep_atl])
        tvr_labels_to_plot.append(f'({my_annot}) {atd[0]}')
        readcounts_to_plot.append(n_reads)
        clustdat_to_plot[0][0].append(current_i)
        clustdat_to_plot[1][0].append(60)
        clustdat_to_plot[2][0].append(0)
        clustdat_to_plot[3].append(0)
        current_i += 1
    #
    in_npz = np.load(READLEN_NPZ)
    readlens_all = in_npz['readlen_all']
    readlens_tel = in_npz['readlen_tel']
    np.savez_compressed(READLEN_NPZ, readlen_all=np.array(readlens_all,dtype='<i8'), readlen_tel=np.array(readlens_tel,dtype='<i8'), readlen_tel_final=np.array(readlens_final,dtype='<i8'))
    readlen_plot(readlens_all, readlens_tel, readlens_final, QC_READLEN)
    del readlens_all
    del readlens_tel
    #
    if len(tvrs_to_plot):
        redrawn_tvrs = convert_colorvec_to_kmerhits(tvrs_to_plot, KMER_METADATA)
        clust_khd = []
        for i in range(len(redrawn_tvrs)):
            clust_khd.append([redrawn_tvrs[i], len(tvrs_to_plot[i]), 0, 'FWD', tvr_labels_to_plot[i], MAX_QUAL_SCORE, None])
        custom_plot_params = {'xlim':[0,FINAL_PLOTTING_XMAX],
                              'xstep':FINAL_PLOTTING_XTICK,
                              'custom_title':'',
                              'number_label_rows':False,
                              'font.size':16,
                              'font.weight':'normal'}
        plot_kmer_hits(clust_khd, KMER_COLORS, '', 0, FINAL_TVRS, clust_dat=clustdat_to_plot, plot_readcounts=readcounts_to_plot, plot_params=custom_plot_params)
    else:
        print('no alleles to plot.')

    #
    # stats
    #
    print(f' - {num_pass_alleles} final telomere alleles ({len(readlens_final)} reads)')
    print(f' - {num_alleles_unmapped} alleles unmapped ({readcount_fail_final_filters[0]} reads)')
    print(f' - {num_alleles_too_short} alleles with atl < {MIN_ATL_FOR_FINAL_PLOTTING} bp ({readcount_fail_final_filters[1]} reads)')
    print(f' - {num_alleles_interstitial} interstitial alelles ({readcount_fail_final_filters[2]} reads)')
    print(f' - {num_alleles_lowcount} alleles with low readcount ({readcount_fail_final_filters[3]} reads)')
    #
    out_metrics = []
    metric_allele_tls = []
    metric_readlens = []
    tvr_list, fail_dict = parse_tsv(FINAL_TSV, min_tvr=-1, min_reads=MIN_READS_PER_PHASE, min_maxatl=MIN_ATL_FOR_FINAL_PLOTTING)
    for (my_chr, my_refbuild, my_aid, allele_tls, consensus_tl, my_tvr, readlens) in tvr_list:
        metric_allele_tls.append(consensus_tl)
        metric_readlens.extend(readlens)
    #
    out_metrics.append(('num_alleles', len(tvr_list)))
    out_metrics.append(('num_alleles_fail', sum(fail_dict.values())))
    out_metrics.append(('tl_mean', int(np.mean(metric_allele_tls)) if metric_allele_tls else 0))
    out_metrics.append(('tl_median', int(np.median(metric_allele_tls)) if metric_allele_tls else 0))
    out_metrics.append(('tl_short', len([n for n in metric_allele_tls if n < 1000])))
    out_metrics.append(('num_telreads', len(metric_readlens)))
    out_metrics.append(('telread_mean_length', int(np.mean(metric_readlens)) if metric_readlens else 0))
    out_metrics.append(('telread_n50_length', int(compute_n50(metric_readlens)) if metric_readlens else 0))
    out_metrics.append(('fail_reads_unmapped', readcount_fail_final_filters[0]))
    out_metrics.append(('fail_reads_maxatl', readcount_fail_final_filters[1]))
    out_metrics.append(('fail_reads_interstitial', readcount_fail_final_filters[2]))
    out_metrics.append(('fail_reads_lowcount', readcount_fail_final_filters[3]))
    #
    with open(QC_STATS, 'w') as f:
        f.write('\t'.join([str(n[0]) for n in out_metrics]) + '\n')
        f.write('\t'.join([str(n[1]) for n in out_metrics]) + '\n')


if __name__ == '__main__':
    main()
