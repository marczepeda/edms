''' src/edms/bio/cli.py         Command Line Interface for EDMS Biology module
├── __init__.py                 Initializer
├── models/                     Models module
├── cli.py                      Command Line Interface
├── clone.py                    Clone module
├── fastq.py                    FASTQ module
├── fcs.py                      Flow Cytometry Standard module
├── genbank.py                  GenBank module
├── nanopore.py                 Nanopore plasmid QC module
├── ngs.py                      Next-generation Sequencing module
├── pe.py                       Prime Editing module
├── dms.py                      Deep Mutational Scan module
├── pegLIT.py                   pegRNA Linker module
├── plate.py                    Plate  module
├── primedesign.py              PrimeDesign module
├── qPCR.py                     qPCR module
├── sanger.py                   Sanger Sequencing module
├── signature.py                Signature module
└── transfect.py                Transfection module
'''
import argparse
import datetime
import sys
from rich import print as rprint
import json

from . import ngs, pe, sanger, clone as cl, fastq as fq, qPCR, transfect as tf, plate as pt, pwes, dms, fcs, nanopore
from ..utils import parse_tuple_int, parse_tuple_float
from ..gen.cli import add_common_plot_cat_args, add_common_plot_heat_args, add_common_plot_scat_args, add_common_plot_stack_args, add_common_plot_vol_args

def _stage(fn):
    """
    _stage(): adapt a nanopore pipeline stage to the CLI, which passes a config path

    Parameters:
    fn (callable): a stage taking a loaded nanopore.Config
    """
    def call(config: str):
        return fn(nanopore.load_config(config))
    return call

def add_subparser(subparsers, formatter_class=None):
    """
    add_subparser(): Attach all bio-related subparsers to the top-level CLI.

    Parameters:
    subparsers (argparse._SubParsersAction): The subparsers object to attach the bio subparsers to.
    formatter_class (type, optional): The formatter class to use for the subparsers.
    """
    if formatter_class is None:
        # fall back to basic formatter to avoid circular imports
        formatter_class = argparse.HelpFormatter

    '''
    edms.bio.ngs:
    - pcrs(): generates NGS PCR plan automatically
    - umis(): determine the ug of gDNA and reads required for genotyping with UMIs.
    - compute_distance_matrix(): compute pairwise Hamming distance matrix for a list of sequences stored in a dataframe
    '''
    parser_ngs = subparsers.add_parser("ngs", help="Next generation sequencing", description="Next generation sequencing", formatter_class=formatter_class)
    subparsers_ngs = parser_ngs.add_subparsers()

    # pcrs(): generates NGS PCR plan automatically
    parser_ngs_pcrs = subparsers_ngs.add_parser("pcrs", help="Plan NGS PCRs", description="Plan NGS PCRs", formatter_class=formatter_class)

    # pcrs(): Core parameters
    parser_ngs_pcrs.add_argument("-i","--df", help="Input file (.csv, .tsv, or .xlsx)", type=str, required=True)
    parser_ngs_pcrs.add_argument("-s","--sheet_name", help="Tab with the NGS samples for .xlsx input files", type=str, default='Samples')
    
    parser_ngs_pcrs.add_argument("-f","--file", help="Output file path (.xlsx)", type=str, default=f'./{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_NGS_plan.xlsx')
    parser_ngs_pcrs.add_argument("-u","--ultra", help="Using NEB Ultra II reagents", action="store_true")
    parser_ngs_pcrs.add_argument("-sb","--syber", help="Include 10x SYBR Green DNA Stain in every PCR master mix (PCR1, PCR1.5, & PCR2)", action="store_true")
    parser_ngs_pcrs.add_argument("-i1","--inner1", help="Exclude outer wells of 96-well plate for PCR1", action="store_true")
    parser_ngs_pcrs.add_argument("-i2","--inner2", help="Exclude outer wells of 96-well plate for PCR2", action="store_true")
    parser_ngs_pcrs.add_argument("-mw","--max_well_uL", type=float, default=50, help="Max uL per well; larger reactions are split across consecutive wells")
    parser_ngs_pcrs.add_argument("-pc","--palette_or_cmap", type=str, nargs="+", default="Set3", help="Excel color coding for gDNA IDs, PCR IDs, & primers: seaborn palette, matplotlib colormap, or list of colors (e.g., -pc '#8DD3C7' '#FFFFB3')")
    parser_ngs_pcrs.add_argument("-1c","--pcr1_cycles", help="Number of cycles for PCR1", type=str, default='30')
    parser_ngs_pcrs.add_argument("-2c","--pcr2_cycles", help="Number of cycles for PCR2", type=str, default='8')
    parser_ngs_pcrs.add_argument("-uc","--umi_cycles", help="Number of cycles for PCR1", type=str, default='3')
    parser_ngs_pcrs.add_argument("-1.5T","--pcr1.5_Tm",dest='pcr1_5_Tm', help="Annealing temperature for PCR1.5", type=str, default='65')
    parser_ngs_pcrs.add_argument("-ds", "--dont_split_pcr1_primers", dest="split_pcr1_primers", help="Don't split PCR1 plate by primer", action="store_false", default=True)
    parser_ngs_pcrs.add_argument("-n2", "--no_pcr2", dest="pcr2", help="Don't plan PCR2 (PCR2 columns are not required)", action="store_false", default=True)
    parser_ngs_pcrs.add_argument('-1v', '--pcr1_total_uL', type=int, default=20, help='PCR1 Total reaction volume (uL)')
    parser_ngs_pcrs.add_argument('-2v', '--pcr2_total_uL', type=int, default=20, help='PCR2 Total reaction volume (uL)')
    parser_ngs_pcrs.add_argument('-m', '--mm_x', type=float, default=1.1, help='Master mix multiplier')
    
    # pcrs(): Column names
    parser_ngs_pcrs.add_argument('-g', '--gDNA_id_col', default='ID', help='gDNA ID column name')
    parser_ngs_pcrs.add_argument('-1i', '--pcr1_id_col', default='PCR1 ID', help='PCR1 ID column name')
    parser_ngs_pcrs.add_argument('-1f', '--pcr1_fwd_col', default='PCR1 FWD', help='PCR1 FWD column name')
    parser_ngs_pcrs.add_argument('-1r', '--pcr1_rev_col', default='PCR1 REV', help='PCR1 REV column name')
    parser_ngs_pcrs.add_argument('-2i', '--pcr2_id_col', default='PCR2 ID', help='PCR2 ID column name')
    parser_ngs_pcrs.add_argument('-2f', '--pcr2_fwd_col', default='PCR2 FWD', help='PCR2 FWD column name')
    parser_ngs_pcrs.add_argument('-2r', '--pcr2_rev_col', default='PCR2 REV', help='PCR2 REV column name')
    parser_ngs_pcrs.add_argument('-um', '--umi_col', default='UMI', help='UMI column name')

    # pcrs(): Stock concentrations
    parser_ngs_pcrs.add_argument('-Qs', '--Q5_mm_x_stock', type=float, default=5, help='Q5 reaction master mix stock (X)')
    parser_ngs_pcrs.add_argument('-Ds', '--dNTP_mM_stock', type=float, default=10, help='dNTP stock concentration (mM)')
    parser_ngs_pcrs.add_argument('-Fs', '--fwd_uM_stock', type=float, default=10, help='Forward primer stock concentration (uM)')
    parser_ngs_pcrs.add_argument('-Rs', '--rev_uM_stock', type=float, default=10, help='Reverse primer stock concentration (uM)')
    parser_ngs_pcrs.add_argument('-Us', '--Q5_U_uL_stock', type=float, default=2, help='Q5 Polymerase stock (U/uL)')

    # pcrs(): Desired concentrations
    parser_ngs_pcrs.add_argument('-Qd', '--Q5_mm_x_desired', type=float, default=1, help='Q5 reaction master mix desired (X)')
    parser_ngs_pcrs.add_argument('-Dd', '--dNTP_mM_desired', type=float, default=0.2, help='dNTP desired concentration (mM)')
    parser_ngs_pcrs.add_argument('-Fd', '--fwd_uM_desired', type=float, default=0.5, help='Forward primer desired concentration (uM)')
    parser_ngs_pcrs.add_argument('-Rd', '--rev_uM_desired', type=float, default=0.5, help='Reverse primer desired concentration (uM)')
    parser_ngs_pcrs.add_argument('-Ud', '--Q5_U_uL_desired', type=float, default=0.02, help='Q5 Polymerase desired amount (U/uL)')
    parser_ngs_pcrs.set_defaults(func=ngs.pcrs)
    
    # umis(): determine the ug of gDNA and reads required for genotyping with UMIs.
    parser_ngs_umis = subparsers_ngs.add_parser("umis", help="Determine ug of gDNA and reads required for genotyping with UMIs", description="Determine ug of gDNA and reads required for genotyping with UMIs", formatter_class=formatter_class)

    parser_ngs_umis.add_argument("-g","--genotypes", help="# of intended genotypes per sample", type=int, required=True)

    parser_ngs_umis.add_argument("-s","--samples", help="# of samples to be processed (Default: 1", type=int, default=1)
    parser_ngs_umis.add_argument("-c","--cell_coverage", help="Desired coverage per genotype (Default: 1000)", type=int, default=1000)
    parser_ngs_umis.add_argument("-u","--ug_gDNA_per_cell", help="Amount of genomic DNA per cell in micrograms (Default: 6x10^(-6) ug/cell)", type=float, default=6*10**-6)
    parser_ngs_umis.add_argument("-p","--ploidy_per_cell", help="Ploidy level of the cells (Default: 2 for diploid)", type=int, default=2)
    parser_ngs_umis.add_argument("-U","--umi_coverage", help="Average # of reads per UMI (Default: 5)", type=int, default=5)

    parser_ngs_umis.set_defaults(func=ngs.umis)
    
    # hamming_distance_matrix(): compute pairwise Hamming distance matrix for a list of sequences stored in a dataframe
    parser_ngs_hamming = subparsers_ngs.add_parser("hamming", help="Compute pairwise Hamming distance matrix", description="Compute pairwise Hamming distance matrix", formatter_class=formatter_class)
    
    parser_ngs_hamming.add_argument("-i","--df", help="Input file", type=str, required=True)
    parser_ngs_hamming.add_argument("-I","--id", help="ID column name", type=str, required=True)
    parser_ngs_hamming.add_argument("-s","--seqs", help="Sequences column name", type=str, required=True)
    
    parser_ngs_hamming.add_argument("-f","--file", help="Output file path", type=str, default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_hamming.csv')
    
    parser_ngs_hamming.set_defaults(func=ngs.hamming_distance_matrix)

    '''
    edms.bio.sanger:
    - pcrs(): generates Sanger PCR plan automatically
    '''
    parser_sanger = subparsers.add_parser("sanger", help="Sanger sequencing", description="Sanger sequencing", formatter_class=formatter_class)
    subparsers_sanger = parser_sanger.add_subparsers()

    # pcrs(): generates Sanger PCR plan automatically
    parser_sanger_pcrs = subparsers_sanger.add_parser("pcrs", help="Plan Sanger PCRs", description="Plan Sanger PCRs", formatter_class=formatter_class)

    # pcrs(): Core parameters
    parser_sanger_pcrs.add_argument("-i", "--df", help="Input file (.csv, .tsv, or .xlsx)", type=str, required=True)
    parser_sanger_pcrs.add_argument("-s", "--sheet_name", help="Tab with the Sanger samples for .xlsx input files", type=str, default='Samples')
    parser_sanger_pcrs.add_argument("--file", help="Output file path (.xlsx)", type=str, default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_Sanger_plan.xlsx')
    parser_sanger_pcrs.add_argument("--cycles", help="Number of cycles for PCR1", type=str, default='30')
    parser_sanger_pcrs.add_argument("--ultra", help="Using NEB Ultra II reagents", action="store_true")
    parser_sanger_pcrs.add_argument('--total_uL', type=int, default=20, help='Total reaction volume (uL)')
    parser_sanger_pcrs.add_argument('--mm_x', type=float, default=1.1, help='Master mix multiplier')
    
    # pcrs(): Column names
    parser_sanger_pcrs.add_argument('--gDNA_id_col', default='ID', help='gDNA ID column name')
    parser_sanger_pcrs.add_argument('--pcr1_id_col', default='PCR1 ID', help='PCR1 ID column name')
    parser_sanger_pcrs.add_argument('--pcr1_fwd_col', default='PCR1 FWD', help='PCR1 FWD column name')
    parser_sanger_pcrs.add_argument('--pcr1_rev_col', default='PCR1 REV', help='PCR1 REV column name')
   
    # pcrs(): Stock concentrations
    parser_sanger_pcrs.add_argument('--Q5_mm_x_stock', type=float, default=5, help='Q5 reaction master mix stock (X)')
    parser_sanger_pcrs.add_argument('--dNTP_mM_stock', type=float, default=10, help='dNTP stock concentration (mM)')
    parser_sanger_pcrs.add_argument('--fwd_uM_stock', type=float, default=10, help='Forward primer stock concentration (uM)')
    parser_sanger_pcrs.add_argument('--rev_uM_stock', type=float, default=10, help='Reverse primer stock concentration (uM)')
    parser_sanger_pcrs.add_argument('--Q5_U_uL_stock', type=float, default=2, help='Q5 Polymerase stock (U/uL)')

    # pcrs(): Desired concentrations
    parser_sanger_pcrs.add_argument('--Q5_mm_x_desired', type=float, default=1, help='Q5 reaction master mix desired (X)')
    parser_sanger_pcrs.add_argument('--dNTP_mM_desired', type=float, default=0.2, help='dNTP desired concentration (mM)')
    parser_sanger_pcrs.add_argument('--fwd_uM_desired', type=float, default=0.5, help='Forward primer desired concentration (uM)')
    parser_sanger_pcrs.add_argument('--rev_uM_desired', type=float, default=0.5, help='Reverse primer desired concentration (uM)')
    parser_sanger_pcrs.add_argument('--Q5_U_uL_desired', type=float, default=0.02, help='Q5 Polymerase desired amount (U/uL)')

    parser_sanger_pcrs.set_defaults(func=sanger.pcrs)
    
    '''
    edms.bio.clone
    - sgRNAs(): design GG cloning oligonucleotides for cutting and base editing sgRNAs
    - epegRNAs(): design GG cloning oligonucleotides for prime editing epegRNAs
    - ngRNAs(): design GG cloning oligonucleotides for prime editing ngRNAs
    - epegRNA_pool(): makes twist oligonucleotides for prime editing
    - dms_pool(): makes twist oligonucleotides for DMS
    - pcr_sim(): returns dataframe with simulated pcr product
    - off_targets(): Find off-target sequences for a list of sequences using pairwise alignment.
    '''
    parser_clone = subparsers.add_parser("clone", help="Molecular cloning", description="Molecular cloning", formatter_class=formatter_class)
    subparsers_clone = parser_clone.add_subparsers()

    # sgRNAs(): design GG cloning oligonucleotides for cutting and base editing sgRNAs
    parser_clone_sgRNAs = subparsers_clone.add_parser("sgRNAs", help="Design GG oligos for sgRNAs (cutting or BE)", description="Design GG oligos for sgRNAs (cutting or BE)", formatter_class=formatter_class)

    parser_clone_sgRNAs.add_argument("-i", "--df", type=str, help="Input file path",required=True)
    parser_clone_sgRNAs.add_argument("-I", "--id", type=str, help="Column name for unique sgRNA identifier",required=True)

    parser_clone_sgRNAs.add_argument("-f", "--file", type=str, help="Output file path", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_sgRNAs.csv')

    parser_clone_sgRNAs.add_argument("-dg","--dont_tG", dest="tG", default=True, action="store_false", help="Don't add 5' G to spacer if needed")
    parser_clone_sgRNAs.add_argument("-do","--dont_order", dest="order", default=True, action="store_false", help="Don't format output for ordering oligos")
    parser_clone_sgRNAs.add_argument("-p", "--promoter", type=str, default="hU6", help="Promoter upstream of the spacer; hU6: CACC t5, 7SK: TCTC t5 (Default: hU6)")
    parser_clone_sgRNAs.add_argument("-sc", "--scaffold", type=str, default="SpCas9 Flip and Extend", help="Scaffold downstream of the spacer; SpCas9 Flip and Extend and SpCas9 mod_7: AAAC b5 (Default: SpCas9 Flip and Extend)")
    parser_clone_sgRNAs.add_argument("-s", "--spacer", type=str, default="Spacer_sequence", help="Column name for spacer sequence")
    parser_clone_sgRNAs.add_argument("-t5", "--t5", type=str, default=None, help="Top oligo 5' overhang; overrides --promoter")
    parser_clone_sgRNAs.add_argument("-t3", "--t3", type=str, default=None, help="Top oligo 3' overhang; overrides --scaffold")
    parser_clone_sgRNAs.add_argument("-b5", "--b5", type=str, default=None, help="Bottom oligo 5' overhang (revcom); overrides --scaffold")
    parser_clone_sgRNAs.add_argument("-b3", "--b3", type=str, default=None, help="Bottom oligo 3' overhang (revcom); overrides --promoter")

    parser_clone_sgRNAs.set_defaults(func=cl.sgRNAs)

    # epegRNAs(): design GG cloning oligonucleotides for prime editing epegRNAs
    parser_clone_epegRNAs = subparsers_clone.add_parser("epegRNAs", help="Design GG oligos for epegRNAs", description="Design GG oligos for epegRNAs", formatter_class=formatter_class)

    parser_clone_epegRNAs.add_argument("-i", "--df", type=str, help="Input file path", required=True)
    parser_clone_epegRNAs.add_argument("-I", "--id", type=str, help="Column name for unique sequence identifier",required=True)

    parser_clone_epegRNAs.add_argument("-f", "--file", help="Output file path", type=str, default=f'./{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_epegRNAs.csv')

    parser_clone_epegRNAs.add_argument("-dg", "--dont_tG", dest="tG", default=True, action="store_false", help="Don't add 5' G to spacer if needed")
    parser_clone_epegRNAs.add_argument("-do", "--dont_order", dest="order", default=True, action="store_false", help="Don't format output for ordering oligos")
    parser_clone_epegRNAs.add_argument("-os", "--order_scaffold", action="store_true", help="Include scaffold sequence in the oligo order")
    parser_clone_epegRNAs.add_argument("-de", "--dont_make_extension", dest="make_extension", default=True, action="store_false", help="Don't build extension from RTT, PBS, and linker")
    parser_clone_epegRNAs.add_argument("-p", "--promoter", type=str, default="7SK", help="Promoter upstream of the spacer; hU6: CACC spacer_t5, 7SK: TCTC spacer_t5 (Default: 7SK)")
    parser_clone_epegRNAs.add_argument("-sc", "--scaffold", type=str, default="SpCas9 Flip and Extend", help="Scaffold between the spacer & extension; SpCas9 Flip and Extend: GTTTAAGAGC spacer_t3, SpCas9 mod_7: GTTTCAGAGC spacer_t3, both GCACCGACTC extension_b3 (Default: SpCas9 Flip and Extend)")
    parser_clone_epegRNAs.add_argument("-em", "--epegRNA_motif", type=str, default="tevo2", help="3' hairpin motif downstream of the extension; tevopreQ1: CGCG extension_b5, tevo2: GACG extension_b5 (Default: tevo2)")
    parser_clone_epegRNAs.add_argument("-s", "--spacer", type=str, default="Spacer_sequence", help="Column name for spacer sequence")
    parser_clone_epegRNAs.add_argument("-st5", "--spacer_t5", type=str, default=None, help="Top 5' overhang for spacer; overrides --promoter")
    parser_clone_epegRNAs.add_argument("-st3", "--spacer_t3", type=str, default=None, help="Top 3' overhang for spacer; overrides --scaffold")
    parser_clone_epegRNAs.add_argument("-sb5", "--spacer_b5", type=str, default=None, help="Bottom 5' overhang for spacer; overrides --scaffold")
    parser_clone_epegRNAs.add_argument("-sb3", "--spacer_b3", type=str, default=None, help="Bottom 3' overhang for spacer; overrides --promoter")
    parser_clone_epegRNAs.add_argument("-e", "--extension", type=str, default="Extension_sequence", help="Column name for extension sequence")
    parser_clone_epegRNAs.add_argument("-et5", "--extension_t5", type=str, default=None, help="Top 5' overhang for extension; overrides --scaffold")
    parser_clone_epegRNAs.add_argument("-et3", "--extension_t3", type=str, default=None, help="Top 3' overhang for extension; overrides --epegRNA_motif")
    parser_clone_epegRNAs.add_argument("-eb5", "--extension_b5", type=str, default=None, help="Bottom 5' overhang for extension; overrides --epegRNA_motif")
    parser_clone_epegRNAs.add_argument("-eb3", "--extension_b3", type=str, default=None, help="Bottom 3' overhang for extension; overrides --scaffold")
    parser_clone_epegRNAs.add_argument("-RTT", "--RTT", type=str, default="RTT_sequence", help="Column name for RTT (reverse transcriptase template)")
    parser_clone_epegRNAs.add_argument("-PBS", "--PBS", type=str, default="PBS_sequence", help="Column name for PBS (primer binding site)")
    parser_clone_epegRNAs.add_argument("-l", "--linker", type=str, default="Linker_sequence", help="Column name for linker")

    parser_clone_epegRNAs.set_defaults(func=cl.epegRNAs)
    
    # ngRNAs(): design GG cloning oligonucleotides for prime editing ngRNAs
    parser_clone_ngRNAs = subparsers_clone.add_parser("ngRNAs", help="Design GG oligos for ngRNAs", description="Design GG oligos for ngRNAs", formatter_class=formatter_class)

    parser_clone_ngRNAs.add_argument("-i", "--df", type=str, help="Input file path", required=True)
    parser_clone_ngRNAs.add_argument("-I", "--id", type=str, help="Column name for unique sequence identifier",required=True)

    parser_clone_ngRNAs.add_argument("-f", "--file", help="Output file path", type=str, default=f'./{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_epegRNAs.csv')
    
    parser_clone_ngRNAs.add_argument("-dg", "--dont_tG", dest="tG", default=True, action="store_false", help="Don't add 5' G to spacer if needed")
    parser_clone_ngRNAs.add_argument("-do", "--dont_order", dest="order", default=True, action="store_false", help="Don't format output for ordering oligos")
    parser_clone_ngRNAs.add_argument("-os", "--order_scaffold", action="store_true", help="Include scaffold sequence in the oligo order; ignored unless --no_vector_scaffold is given")
    parser_clone_ngRNAs.add_argument("-nvs", "--no_vector_scaffold", dest="vector_scaffold", default=True, action="store_false", help="Clone the scaffold as a separate GG fragment instead of from a vector that already carries it")
    parser_clone_ngRNAs.add_argument("-p", "--promoter", type=str, default="7SK", help="Promoter upstream of the spacer; hU6: CACC spacer_t5, 7SK: TCTC spacer_t5 (Default: 7SK)")
    parser_clone_ngRNAs.add_argument("-sc", "--scaffold", type=str, default="SpCas9 mod_7", help="Scaffold downstream of the spacer; AAAC spacer_b5 for both options, or with --no_vector_scaffold, SpCas9 Flip and Extend: GTTTAAGAGC spacer_t3, SpCas9 mod_7: GTTTCAGAGC spacer_t3 (Default: SpCas9 mod_7)")
    parser_clone_ngRNAs.add_argument("-s", "--spacer", type=str, default="Spacer_sequence", help="Column name for spacer sequence")
    parser_clone_ngRNAs.add_argument("-st5", "--spacer_t5", type=str, default=None, help="Top strand 5' overhang; overrides --promoter")
    parser_clone_ngRNAs.add_argument("-st3", "--spacer_t3", type=str, default=None, help="Top strand 3' overhang; overrides --scaffold")
    parser_clone_ngRNAs.add_argument("-sb5", "--spacer_b5", type=str, default=None, help="Bottom strand 5' overhang; overrides --scaffold")
    parser_clone_ngRNAs.add_argument("-sb3", "--spacer_b3", type=str, default=None, help="Bottom strand 3' overhang; overrides --promoter")

    parser_clone_ngRNAs.set_defaults(func=cl.ngRNAs)

    # epegRNA_pool(): makes twist oligonucleotides for prime editing
    parser_clone_epegRNA_pool = subparsers_clone.add_parser("epegRNA_pool", help="Design GG oligos for pooled epegRNAs", description="Design GG oligos for pooled epegRNAs", formatter_class=formatter_class)
    
    parser_clone_epegRNA_pool.add_argument("-i", "--df", type=str, help="Input file path", required=True)
    parser_clone_epegRNA_pool.add_argument("-b", "--barcode", type=str, help="subpool barcode column name (disregarded when barcode_i = 0)", default=None)
    
    parser_clone_epegRNA_pool.add_argument("-f", "--file", type=str, help="Output file path", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_epegRNA_pool.csv')

    parser_clone_epegRNA_pool.add_argument("-tG", "--tG", action="store_true", help="Add 5' G(s) to spacers if needed; leading G yields optimal expression and G(s) may be added to avoid creating an Esp3I site at promoter-spacer junction")
    parser_clone_epegRNA_pool.add_argument("-me", "--make_extension", action="store_true", help="Build extension from RTT, PBS, and linker")
    parser_clone_epegRNA_pool.add_argument("-U", "--UMI_df", type=str, help="UMI sequences file path", default=argparse.SUPPRESS)
    parser_clone_epegRNA_pool.add_argument("-P", "--PCR_df", type=str, help="PCR primer and subpool barcode file path", default=argparse.SUPPRESS)
    parser_clone_epegRNA_pool.add_argument("-R", "--RE_type_IIS_df", type=str, help="RE Type IIS file path", default=argparse.SUPPRESS)
    parser_clone_epegRNA_pool.add_argument("-Ui", "--UMI_i", type=int, help="UMI start index (Default: 0)", default=0)
    parser_clone_epegRNA_pool.add_argument("-e", "--enzymes", type=str, nargs="+", help="List of Type IIS restriction enzymes to check for (Default: Esp3I)", default='Esp3I')
    parser_clone_epegRNA_pool.add_argument("-bi", "--barcode_i", type=int, help="subpool barcode start index (Default: 1); 0 omits subpool barcodes and uses 20 nt UMIs instead", default=1)
    parser_clone_epegRNA_pool.add_argument("-fbt5", "--fwd_barcode_t5", type=str, default="Forward Barcode", help="Forward barcode column name")
    parser_clone_epegRNA_pool.add_argument("-rbt3", "--rev_barcode_t3", type=str, default="Reverse Barcode", help="Reverse barcode column name")
    parser_clone_epegRNA_pool.add_argument("-frt5", "--fwd_RE_t5", type=str, default="Forward RE Name", help="Forward restriction enzyme column name")
    parser_clone_epegRNA_pool.add_argument("-rrt3", "--rev_RE_t3", type=str, default="Reverse RE Name", help="Reverse restriction enzyme column name")
    parser_clone_epegRNA_pool.add_argument("-fht5", "--fwd_homology_t5", type=str, default="Forward Homology Name", help="Forward homology column name")
    parser_clone_epegRNA_pool.add_argument("-rht3", "--rev_homology_t3", type=str, default="Reverse Homology Name", help="Reverse homology column name")
    parser_clone_epegRNA_pool.add_argument("-frt5v", "--fwd_RE_t5_val", type=str, default="Esp3I", help="Forward restriction enzyme value to check for")
    parser_clone_epegRNA_pool.add_argument("-rrt3v", "--rev_RE_t3_val", type=str, default="Esp3I", help="Reverse restriction enzyme value to check for")
    parser_clone_epegRNA_pool.add_argument("-fht5v", "--fwd_homology_t5_val", type=str, default="7SK", help="Forward homology value to check for (e.g., 7SK, hU6)")
    parser_clone_epegRNA_pool.add_argument("-rht3v", "--rev_homology_t3_val", type=str, default="tevo2", help="Reverse homology value to check for (e.g., tevo2, tevopreQ1)")
    parser_clone_epegRNA_pool.add_argument("-es", "--epegRNA_spacer", type=str, default="Spacer_sequence", help="epegRNA spacer column")
    parser_clone_epegRNA_pool.add_argument("-esc", "--epegRNA_scaffold", type=str, default="Scaffold_sequence", help="epegRNA scaffold column")
    parser_clone_epegRNA_pool.add_argument("-ee", "--epegRNA_extension", type=str, default="Extension_sequence", help="epegRNA extension column")
    parser_clone_epegRNA_pool.add_argument("-er", "--epegRNA_RTT", type=str, default="RTT_sequence", help="epegRNA RTT column name")
    parser_clone_epegRNA_pool.add_argument("-ep", "--epegRNA_PBS", type=str, default="PBS_sequence", help="epegRNA PBS column name")
    parser_clone_epegRNA_pool.add_argument("-el", "--epegRNA_linker", type=str, default="Linker_sequence", help="epegRNA Linker column name")
    parser_clone_epegRNA_pool.set_defaults(func=cl.epegRNA_pool) 

    # dms_pool(): design GG cloning oligonucleotides for deep mutational scanning (DMS) libraries
    parser_clone_dms_pool = subparsers_clone.add_parser("dms_pool", help="Design GG oligos for pooled DMS libraries", description="Design GG oligos for pooled DMS libraries", formatter_class=formatter_class)
    
    parser_clone_dms_pool.add_argument("-i", "--df", type=str, help="Input file path", required=True)
    parser_clone_dms_pool.add_argument("-b", "--barcode", type=str, help="subpool barcode column name", required=True)
    parser_clone_dms_pool.add_argument("-fht5v", "--fwd_homology_t5_val", type=str, nargs="+", help="Forward homology value to check for in PCR_df (Examples: 'FOXA1-S165', 'FOXA1-W199', 'FOXA1-R233')", required=True)
    parser_clone_dms_pool.add_argument("-rht3v", "--rev_homology_t3_val", type=str, nargs="+", help="Reverse homology value to check for in PCR_df (Examples: 'FOXA1-P205', 'FOXA1-G239', 'FOXA1-P272')", required=True)
    
    parser_clone_dms_pool.add_argument("-bv", "--barcode_val", type=str, nargs="+", default=argparse.SUPPRESS, help="subpool barcode column values in df[barcode] (Examples: ['1', '2', '3'] or None)")
    parser_clone_dms_pool.add_argument("-f", "--file", type=str, help="Output file path", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_dms_pool.csv')

    parser_clone_dms_pool.add_argument("-U", "--UMI_df", type=str, help="UMI sequences file path", default=argparse.SUPPRESS)
    parser_clone_dms_pool.add_argument("-P", "--PCR_df", type=str, help="PCR primer and subpool barcode file path", default=argparse.SUPPRESS)
    parser_clone_dms_pool.add_argument("-R", "--RE_type_IIS_df", type=str, help="RE Type IIS file path", default=argparse.SUPPRESS)
    parser_clone_dms_pool.add_argument("-Ui", "--UMI_i", type=int, help="UMI start index (Default: 0)", default=0)
    parser_clone_dms_pool.add_argument("-e", "--enzymes", type=str, nargs="+", help="List of Type IIS restriction enzymes to check for (Default: Esp3I)", default='Esp3I')
    parser_clone_dms_pool.add_argument("-bi", "--barcode_i", type=int, help="subpool barcode start index (Default: 0)", default=0)
    parser_clone_dms_pool.add_argument("-fbt5", "--fwd_barcode_t5", type=str, default="Forward Barcode", help="Forward barcode column name")
    parser_clone_dms_pool.add_argument("-rbt3", "--rev_barcode_t3", type=str, default="Reverse Barcode", help="Reverse barcode column name")
    parser_clone_dms_pool.add_argument("-frt5", "--fwd_RE_t5", type=str, default="Forward RE Name", help="Forward restriction enzyme column name")
    parser_clone_dms_pool.add_argument("-rrt3", "--rev_RE_t3", type=str, default="Reverse RE Name", help="Reverse restriction enzyme column name")
    parser_clone_dms_pool.add_argument("-fht5", "--fwd_homology_t5", type=str, default="Forward Homology Name", help="Forward homology column name")
    parser_clone_dms_pool.add_argument("-rht3", "--rev_homology_t3", type=str, default="Reverse Homology Name", help="Reverse homology column name")
    parser_clone_dms_pool.add_argument("-frt5v", "--fwd_RE_t5_val", type=str, default="Esp3I", help="Forward restriction enzyme value to check for")
    parser_clone_dms_pool.add_argument("-rrt3v", "--rev_RE_t3_val", type=str, default="Esp3I", help="Reverse restriction enzyme value to check for")
    parser_clone_dms_pool.add_argument("-t", "--template", type=str, default='Edit_sequence_with_silent_mutations', help="Oligonucleotide template column name")
    parser_clone_dms_pool.set_defaults(func=cl.dms_pool) 
    
    # umi(): generates unique molecular identifiers (UMIs) of specified length, GC content, and Hamming distance
    parser_clone_umi = subparsers_clone.add_parser("umi", help="Generate unique molecular identifiers (UMIs) of specified length, GC content, and Hamming distance", description="Generate unique molecular identifiers (UMIs) of specified length, GC content, and Hamming distance", formatter_class=formatter_class)

    parser_clone_umi.add_argument("-l", "--length", type=int, help="Length of UMI (Default: 10)", default=10)
    parser_clone_umi.add_argument("-g", "--GC_fract", type=parse_tuple_float, default=(0.4,0.6), help="Pair of GC content boundaries written as fractions (Default: 0.4,0.6)")
    parser_clone_umi.add_argument("-ha", "--hamming", type=int, help="Minimum Hamming distance between UMIs (Default: 4)", default=4)
    parser_clone_umi.add_argument("-nr", "--nrows", type=int, help="# of UMIs to compare iteratively for hamming filtering (Default: 1000)", default=1000)
    parser_clone_umi.add_argument("-m", "--mode", type=str, choices=['filter','keep'], default='filter', help="filter: write only the UMIs that pass the GC, exclusion and Hamming filters. keep: write every candidate UMI annotated with GC_fract, GC_pass, min_hamming, max_homopolymer, keep and, with --exclude, min_hamming_exclude, so the thresholds can be revisited without regenerating (Default: filter)")
    parser_clone_umi.add_argument("-i", "--pt", type=str, help="Shuffled UMI candidate file path if already made (Default: None)", default=argparse.SUPPRESS)
    parser_clone_umi.add_argument("-e", "--exclude", type=str, help="File path of reserved UMI sequences the output must stay away from, so a new UMI set is not confused with one already in use (Default: None)", default=argparse.SUPPRESS)
    parser_clone_umi.add_argument("-ec", "--exclude_col", type=str, help="Column holding the sequences in the --exclude file (Default: UMI_sequence)", default='UMI_sequence')
    parser_clone_umi.add_argument("-eh", "--exclude_hamming", type=int, help="Hamming distance that retained UMIs must exceed from every excluded sequence; 0 removes exact matches only (Default: --hamming)", default=argparse.SUPPRESS)
    parser_clone_umi.add_argument("-o", "--dir", type=str, help="Output directory", default='../out')
    parser_clone_umi.add_argument("-f", "--file", type=str, help="Output file name (Default: built from the parameters)", default=argparse.SUPPRESS)
    parser_clone_umi.add_argument("-v", "--verbose", action="store_true", default=False, help="Print stage counts and timing, Hamming distance distribution, GC and per-position composition, and homopolymer runs (Default: False)")
    parser_clone_umi.set_defaults(func=cl.umi)

    # pcr_sim(): returns dataframe with simulated pcr product 
    parser_clone_pcrsim = subparsers_clone.add_parser("pcr", help="Simulate PCR product from template and primer sequences", description="Simulate PCR product from template and primer sequences", formatter_class=formatter_class)

    parser_clone_pcrsim.add_argument("-i", "--df", type=str, help="Input dataframe or file path containing template and primers", required=True)
    parser_clone_pcrsim.add_argument("-t", "--template_col", type=str, help="Column name for template sequence", required=True)
    parser_clone_pcrsim.add_argument("-fb", "--fwd_bind_col", type=str, help="Column name for forward primer binding region", required=True)
    parser_clone_pcrsim.add_argument("-rb", "--rev_bind_col", type=str, help="Column name for reverse primer binding region", required=True)

    parser_clone_pcrsim.add_argument("-f", "--file", type=str, help="Output file path", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_pcr_sim.csv')

    parser_clone_pcrsim.add_argument("-e", "--fwd_ext_col", type=str, help="Column name for forward primer extension region")
    parser_clone_pcrsim.add_argument("-v", "--rev_ext_col", type=str, help="Column name for reverse primer extension region")
    parser_clone_pcrsim.add_argument("-p", "--product_col", type=str, default="PCR Product", help="Column name for output PCR product")
    parser_clone_pcrsim.add_argument("-n", "--no_primer_in_product", dest="primer_in_product", action="store_false",  default=True, help="don't include primer binding and extension regions in PCR product (Default: True = include primers)")
 
    parser_clone_pcrsim.set_defaults(func=cl.pcr_sim)

    # off_targets(): Find off-target sequences for a list of sequences using pairwise alignment.
    parser_clone_off_targets = subparsers_clone.add_parser("off_targets", help="Find off-target sequences for a list of sequences of the same length using pairwise alignment", description="Find off-target sequences for a list of sequences of the same length using pairwise alignment", formatter_class=formatter_class)

    parser_clone_off_targets.add_argument("-i", "--df", type=str, help="Input file path containing sequences", required=True)
    parser_clone_off_targets.add_argument("-c", "--col", type=str, help="Column name containing sequences to align", required=True)

    parser_clone_off_targets.add_argument("-o", "--dir", type=str, help="Output directory", default='../out')
    parser_clone_off_targets.add_argument("-k", "--ckpt", type=int, help="Checkpoint interval for saving progress (Default: 100)", default=100)
    parser_clone_off_targets.add_argument("-m", "--match_score", type=float, help="Match score for pairwise alignment", default=argparse.SUPPRESS)
    parser_clone_off_targets.add_argument("-s", "--mismatch_score", type=float, help="Mismatch score for pairwise alignment", default=argparse.SUPPRESS)
    parser_clone_off_targets.add_argument("-g", "--open_gap_score", type=float, help="Open gap score for pairwise alignment", default=argparse.SUPPRESS)
    parser_clone_off_targets.add_argument("-x", "--extend_gap_score", type=float, help="Extend gap score for pairwise alignment", default=argparse.SUPPRESS)

    parser_clone_off_targets.set_defaults(func=cl.off_targets)

    '''
    edms.bio.transfect
    - PE3(): generates PE3 transfection plan for HEK293T cells (Default: 96-well plate in triplicate using L2000)
    - virus(): generates transfection plan for virus production from HEK293T cells (Default: 6-well plate using L3000)
    '''
    parser_transfect = subparsers.add_parser("transfect", help="Transfection", description="Transfection", formatter_class=formatter_class)
    subparsers_transfect = parser_transfect.add_subparsers()

    # PE3(): generates PE3 transfection plan for HEK293T cells (Default: 96-well plate in triplicate using L2000)
    parser_transfect_PE3 = subparsers_transfect.add_parser("PE3", help="Plan PE3 transfection", description="Plan PE3 transfection", formatter_class=formatter_class)
    
    parser_transfect_PE3.add_argument("-p", "--plasmids", type=str, help="Path to plasmids file", required=True)
    parser_transfect_PE3.add_argument("-e", "--epegRNAs", type=str, help="Path to epegRNAs file", required=True)
    parser_transfect_PE3.add_argument("-n", "--ngRNAs", type=str, help="Path to ngRNAs file", required=True)

    parser_transfect_PE3.add_argument("-f", "--file", type=str, help="Output file path", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_transfect_PE3.csv')

    parser_transfect_PE3.add_argument("-r", "--pegRNA_number_col", type=str, default="pegRNA_number", help="Column name for pegRNA number")
    parser_transfect_PE3.add_argument("-a", "--epegRNAs_name_col", type=str, default="Name", help="Column name for epegRNA name")
    parser_transfect_PE3.add_argument("-g", "--ngRNAs_name_col", type=str, default="Name", help="Column name for ngRNA name")
    parser_transfect_PE3.add_argument("-l", "--plasmid_col", type=str, default="Plasmid", help="Column name for plasmid name")
    parser_transfect_PE3.add_argument("-d", "--description_col", type=str, default="Description", help="Column name for plasmid description")
    parser_transfect_PE3.add_argument("-c", "--colony_col", type=str, default="Colony", help="Column name for colony name")
    parser_transfect_PE3.add_argument("-N", "--ng_uL_col", type=str, default="ng/uL", help="Column name for ng/uL concentration")
    parser_transfect_PE3.add_argument("-P", "--PE_plasmid", type=str, default="pMUZ86.7", help="Name of PE plasmid to search for")
    parser_transfect_PE3.add_argument("-R", "--reps", type=int, default=3, help="Number of replicates")
    parser_transfect_PE3.add_argument("-m", "--mm_x", type=float, default=1.1, help="Master mix multiplier")
    parser_transfect_PE3.add_argument("-en","--epegRNA_ng", type=int, default=66, help="ng of epegRNA per well")
    parser_transfect_PE3.add_argument("-nm","--ngRNA_ng", type=int, default=22, help="ng of ngRNA per well")
    parser_transfect_PE3.add_argument("-pn","--PE_ng", type=int, default=200, help="ng of PE plasmid per well")
    parser_transfect_PE3.add_argument("-w", "--well_uL", type=int, default=10, help="Total uL per well")

    parser_transfect_PE3.set_defaults(func=tf.PE3)

    # virus(): generates transfection plan for virus production from HEK293T cells (Default: 6-well plate using L3000)
    parser_transfect_virus = subparsers_transfect.add_parser("virus", help="Plan virus transfection", description="Plan virus transfection", formatter_class=formatter_class)

    parser_transfect_virus.add_argument("-p", "--plasmids", type=str, help="Path to plasmids file", required=True)

    parser_transfect_virus.add_argument("-f", "--file", type=str, help="Output file path", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_transfect_virus.csv')

    parser_transfect_virus.add_argument("-P", "--plasmid_col", type=str, default="Plasmid", help="Column name for plasmid name")
    parser_transfect_virus.add_argument("-d", "--description_col", type=str, default="Description", help="Column name for plasmid description")
    parser_transfect_virus.add_argument("-c", "--colony_col", type=str, default="Colony", help="Column name for colony")
    parser_transfect_virus.add_argument("-n", "--ng_uL_col", type=str, default="ng/uL", help="Column name for ng/uL concentration")
    parser_transfect_virus.add_argument("-v", "--VSVG_plasmid", type=str, default="pMUZ26.6", help="Name of VSVG plasmid")
    parser_transfect_virus.add_argument("-g", "--GagPol_plasmid", type=str, default="pMUZ26.7", help="Name of GagPol plasmid")
    parser_transfect_virus.add_argument("-r", "--reps", type=int, default=1, help="Number of replicates")
    parser_transfect_virus.add_argument("-m", "--mm_x", type=float, default=1.1, help="Master mix multiplier")
    parser_transfect_virus.add_argument("-V", "--VSVG_ng", type=int, default=750, help="VSVG ng per well")
    parser_transfect_virus.add_argument("-G", "--GagPol_ng", type=int, default=1500, help="GagPol ng per well")
    parser_transfect_virus.add_argument("-t", "--transfer_ng", type=int, default=750, help="Transfer plasmid ng per well")
    parser_transfect_virus.add_argument("-w", "--well_uL", type=int, default=500, help="Total uL per well")

    parser_transfect_virus.set_defaults(func=tf.virus)

    '''
    edms.bio.qPCR:
    - ddCq(): computes ΔΔCq mean and error for all samples holding target pairs constant
    - amp(): plot qPCR amplification (sigmoidal) curves (RFU vs. Cycle) with one line per well
    '''
    parser_qPCR = subparsers.add_parser("qPCR", help="Quantitative polymerase chain reaction", description="Quantitative polymerase chain reaction", formatter_class=formatter_class)
    subparsers_qPCR = parser_qPCR.add_subparsers()

    # ddCq(): computes ΔΔCq mean and error for all samples holding target pairs constant
    parser_ddcq = subparsers_qPCR.add_parser("ddCq", help="Compute ΔΔCq values for RT-qPCR data", description="Compute ΔΔCq values for RT-qPCR data", formatter_class=formatter_class)
    
    parser_ddcq.add_argument("-i","--data", type=str, help="Input Cq file from CFX instrument (Default: auto-detect '*Quantification Cq Results*.csv' in the current directory)", default=None)

    parser_ddcq.add_argument("-f", "--file", type=str, help="Output file path",default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_qPCR_ddCq.csv')

    parser_ddcq.add_argument("-s", "--sample_col", type=str, default="Sample", help="Column name for sample ID")
    parser_ddcq.add_argument("-t", "--target_col", type=str, default="Target", help="Column name for target gene ID")
    parser_ddcq.add_argument("-c", "--Cq_col", type=str, default="Cq", help="Column name for Cq values")

    parser_ddcq.set_defaults(func=qPCR.ddCq)

    # amp(): plot qPCR amplification (sigmoidal) curves (RFU vs. Cycle) with one line per well
    parser_qPCR_amp = subparsers_qPCR.add_parser("amp", help="Plot qPCR amplification curves", description="Plot qPCR amplification (sigmoidal) curves (RFU vs. Cycle) with one line per well from a CFX Quantification Amplification Results csv", formatter_class=formatter_class)

    parser_qPCR_amp.add_argument("-an", "--annot", type=str, help="Well annotations file with a Well column (e.g., CFX Quantification Cq Results csv or a plate layout); other columns (Target, Sample, Cq, ...) can be used for -c, -fx, -fy (Default: auto-detect '*Quantification Cq Results*.csv' next to the -i file, if present)", default=argparse.SUPPRESS)
    parser_qPCR_amp.add_argument("-w", "--wells", type=str, nargs="+", help="Wells to keep (e.g., -w A1 A2 B01; Default: all)", default=argparse.SUPPRESS)
    parser_qPCR_amp.add_argument("-we", "--wells_exclude", type=str, nargs="+", help="Wells to exclude", default=argparse.SUPPRESS)
    parser_qPCR_amp.add_argument("-b", "--baseline", type=parse_tuple_int, help="Baseline cycles as start,end; their mean RFU is subtracted from each well (Default: None; CFX exports are already baseline subtracted)", default=argparse.SUPPRESS)
    parser_qPCR_amp.add_argument("-dnc", "--drop_no_Cq", action="store_true", help="Drop wells without a Cq value (requires --annot with a Cq column)", default=False)
    parser_qPCR_amp.add_argument("-th", "--threshold", type=float, help="Draw a horizontal threshold line at this RFU", default=argparse.SUPPRESS)
    parser_qPCR_amp.add_argument("-thc", "--threshold_color", type=str, help="Threshold line color (Default: black)", default="black")

    add_common_plot_scat_args(parser_qPCR_amp, qPCR_amp_parser=True)
    parser_qPCR_amp.set_defaults(func=qPCR.amp, x_axis="Cycle", y_axis="RFU", file=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_qPCR_amp.all')

    '''
    edms.bio.fcs:
    - ncf_to_fcs(): convert every sample holding data in a NovoCyte .ncf file to FCS 3.1 files
    - viewer(): open the gating viewer on a sample, a plate, or a whole run
    - gate_list(): the gates of the library, 1 row each
    - gate_add(): put a gate into the library
    - gate_rm(): take a gate out of the library
    - gate_default(): the gate(s) a run opens on when it names no gate file
    '''
    parser_fcs = subparsers.add_parser("fcs", help="Flow cytometry standard files", description="Flow cytometry standard files", formatter_class=formatter_class)
    subparsers_fcs = parser_fcs.add_subparsers()

    # ncf_to_fcs(): convert every sample holding data in a NovoCyte .ncf file to FCS 3.1 files
    parser_fcs_ncf = subparsers_fcs.add_parser("ncf", help="Convert a NovoCyte .ncf file to FCS 3.1 files", description="Convert every sample holding data in a NovoCyte .ncf file to FCS 3.1 files", formatter_class=formatter_class)

    parser_fcs_ncf.add_argument("-i", "--pt", type=str, required=True, help="Input NovoCyte .ncf file")
    parser_fcs_ncf.add_argument("-d", "--dir", type=str, help="Output directory (Default: an 'fcs' directory beside the .ncf)", default=None)
    parser_fcs_ncf.add_argument("-r", "--rename", type=str, nargs="+", help="Detector renaming (e.g., -r BL1=B530 YL2=Y615; Default: BL1=B530 YL2=Y615)", default=True)
    parser_fcs_ncf.add_argument("-nr", "--no_rename", dest="rename", action="store_false", help="Keep the original NovoCyte detector names (BL1-A, YL2-A, ...)")
    parser_fcs_ncf.add_argument("-q", "--quiet", dest="show", action="store_false", help="Don't print a line per converted sample", default=True)

    parser_fcs_ncf.set_defaults(func=fcs.ncf_to_fcs)

    # viewer(): open the gating viewer on a sample, a plate, or a whole run
    parser_fcs_viewer = subparsers_fcs.add_parser("viewer", help="Open the flow gating viewer in a browser", description="Open the flow gating viewer on a sample, a plate, or a whole run. Every sample is drawn on the same seven plots (all events against time, P1 on FSC-A x SSC-A, P2 on FSC-A x FSC-H, P3 on FSC-A x APC-H, then the P3 population on B530-A x Y615-A with a histogram of each) and the gates can be dragged for 1 sample or for every sample at once.", formatter_class=formatter_class)

    parser_fcs_viewer.add_argument("-i", "--pt", type=str, nargs="+", help="Input .fcs file(s), directory of .fcs files (searched recursively), glob pattern, or a saved .fcsv session (Default: none; choose the files in the browser)", default=None)
    parser_fcs_viewer.add_argument("-g", "--gates", type=str, nargs="+", help="Gate file(s) the samples open with: .json as the viewer saves them, or a NovoExpress .nct template, whose P1/P2/P3 polygons and stain markers are read straight out of it. A .json holding a list contributes every gate in it", default=None)
    parser_fcs_viewer.add_argument("-gm", "--gate_mapping", type=str, choices=list(fcs.GATE_MAPPINGS), default="normal_bubble", help="How a list of gates is spread over the samples: normal_bubble (gate 1 to the clean wells & gate 2 to the wells fcs_glitch() flagged), per_specimen (1 gate per specimen, in order, starting over at the end of the list), or per_sample (the same within each specimen). A single gate goes to every sample whatever this says.")
    parser_fcs_viewer.add_argument("-s", "--session", type=str, help="A saved .fcsv session to open on, or a folder to take the newest one from. The session names its own files, gates and which sample is on which, so -i and -g are not needed with it. -i may also be given a .fcsv on its own", default=None)
    parser_fcs_viewer.add_argument("-f", "--fresh", action="store_true", help="Start on the gate library rather than picking up the newest saved session of the folder given to -i (or of the working directory when -i names nothing)", default=False)
    parser_fcs_viewer.add_argument("-o", "--out", type=str, help="Directory the viewer's Save buttons write into (Default: the directory given to -i, else the working directory)", default=None)
    parser_fcs_viewer.add_argument("-p", "--port", type=int, help="Port to serve on (Default: 0; a free one the operating system picks)", default=0)
    parser_fcs_viewer.add_argument("-nb", "--no_browser", dest="browser", action="store_false", help="Don't open a browser; just print the address", default=True)
    parser_fcs_viewer.add_argument("-q", "--quiet", dest="show", action="store_false", help="Don't print the run & the requests the page makes", default=True)

    parser_fcs_viewer.set_defaults(func=fcs.viewer)

    # gate: the gate library kept on this machine, which a run with no -g opens on
    parser_fcs_gate = subparsers_fcs.add_parser("gate", help="The gate library kept on this machine", description="The gates kept on this machine, in ~/.config/edms/gates, so a run opens on them without naming gate files. The viewer's own Library picker reads & writes the same store.", formatter_class=formatter_class)
    subparsers_fcs_gate = parser_fcs_gate.add_subparsers()

    # gate_list(): the gates of the library, 1 row each
    parser_fcs_gate_list = subparsers_fcs_gate.add_parser("list", help="List the saved gates", description="List the gates of the library. 'Role' says what a gate opens on when a run names no gate file: normal goes to the clean wells & bubble to the wells fcs_glitch() flags.", formatter_class=formatter_class)
    parser_fcs_gate_list.add_argument("-q", "--quiet", dest="show", action="store_false", help="Don't print the library", default=True)
    parser_fcs_gate_list.set_defaults(func=fcs.gate_list)

    # gate_add(): put a gate into the library
    parser_fcs_gate_add = subparsers_fcs_gate.add_parser("add", help="Put a gate into the library", description="Put a gate into the library from a .json the viewer saved or a NovoExpress .nct template. A file holding several gates contributes every one of them, each under its own name.", formatter_class=formatter_class)
    parser_fcs_gate_add.add_argument("-i", "--gate", type=str, required=True, help="Gate .json file, as the viewer saves them, or a NovoExpress .nct template")
    parser_fcs_gate_add.add_argument("-n", "--name", type=str, help="Name to keep it under (Default: the gate's own name, else the file's stem)", default=None)
    parser_fcs_gate_add.add_argument("-r", "--role", type=str, choices=["normal", "bubble"], help="Make this gate one of the pair a run with no -g opens on: normal (the clean wells) or bubble (the wells fcs_glitch() flags)", default=None)
    parser_fcs_gate_add.add_argument("-s", "--sample", type=str, help="Path to 1 .fcs file of the run, which a .nct needs to say which detector each of its channels is", default=None)
    parser_fcs_gate_add.add_argument("-q", "--quiet", dest="show", action="store_false", help="Don't print what was written", default=True)
    parser_fcs_gate_add.set_defaults(func=fcs.gate_add)

    # gate_rm(): take a gate out of the library
    parser_fcs_gate_rm = subparsers_fcs_gate.add_parser("rm", help="Take a gate out of the library", description="Take a gate out of the library. A gate a run opens on is dropped from the default on its way out.", formatter_class=formatter_class)
    parser_fcs_gate_rm.add_argument("-n", "--name", type=str, required=True, help="Gate name, as 'edms fcs gate list' prints it")
    parser_fcs_gate_rm.add_argument("-q", "--quiet", dest="show", action="store_false", help="Don't print what was removed", default=True)
    parser_fcs_gate_rm.set_defaults(func=fcs.gate_rm)

    # gate_default(): the gate(s) a run opens on when it names no gate file
    parser_fcs_gate_default = subparsers_fcs_gate.add_parser("default", help="The gate(s) a run opens on with no -g", description="The gate(s) a run opens on when it names no gate file. One name opens every sample on that gate; two are the pair normal_bubble splits the run between, the 1st to the clean wells & the 2nd to the wells fcs_glitch() flags. With no -n, print the default instead of setting it.", formatter_class=formatter_class)
    parser_fcs_gate_default.add_argument("-n", "--names", type=str, nargs="*", help="Gate name(s), in mapping order (Default: none; print the default. Pass -n with no names to clear it)", default=None)
    parser_fcs_gate_default.add_argument("-gm", "--mapping", type=str, choices=list(fcs.GATE_MAPPINGS), help="How to spread them over the run (Default: leave it as it is)", default=None)
    parser_fcs_gate_default.add_argument("-q", "--quiet", dest="show", action="store_false", help="Don't print the default", default=True)
    parser_fcs_gate_default.set_defaults(func=fcs.gate_default)

    '''
    edms.bio.fastq:
    - savemoney(): create savemoney samples.csv for nanopore mixed WPS
    
    - revcom_fastqs() [revcom]: write reverse complement of fastqs to a new directory
    - unzip_fastqs() [unzip]: Unzip gzipped fastqs and write to a new directory
    - comb_fastqs() [comb]: Combines one or more (un)compressed fastqs files into a single (un)compressed fastq file
    - split_fastqs_by_expected_errors() [split]: Search for FASTQ files in a directory and individually split each one by expected errors.
    
    - genotyping(): quantify edit outcomes workflow
    - abundances(): quantify desired edits count & fraction per sample
    
    - count_motif() [motif]: returns a dataframe with the sequence motif location with mismatches per read for every fastq file in a directory
    - plot_motif(): generate plots highlighting motif mismatches, locations, and sequences
    - plot_alignments(): generate line & distribution plots from fastq alignments dictionary
    - count_region() [region]: align read region from fastq directory to the annotated library with mismatches; plot and return fastq alignments dictionary
    - count_alignments() [alignments]: align reads from fastq directory to annotated library with mismatches; plot and return fastq alignments dictionary
    - plot_paired(): generate stacked bar plots from paired_regions() dataframe
    - paired_regions(): quantify, plot, & return (un)paired regions that aligned to the annotated library
    
    - count_signatures() [signatures]: generate signatures from fastq read region alignments to WT sequence; count signatures, plot and return fastq signatures dataframe
    - count_signatures_dir() [signatures_dir]: count signatures from previously-generated signature dataframes; plot and return fastq signatures dataframe
    - signature_convert_dir() [signatures_convert]: rewrite Signature files in another format (.parquet <-> .csv)
    - editing_per_library(): Determine editing relative library abundance
    
    - extract_umis(): extract UMIs using umi_tools
    - trim_motifs() [trim]: trimming motifs with cutadapt
    - trim_motifs_summary() [trim_summary]: summarize trim_motifs() cutadapt logs as a .csv file & stacked bar plot
    - make_sams(): generates alignments saved as a SAM files using bowtie2
    - make_bams(): converts SAM files to BAM files using samtools
    - bam_umi_tags(): copy UMI in read ID to RX tag in BAM files using fgbio
    - group_umis(): group BAM files by UMI using fgbio
    - consensus_umis(): generate consensus sequences from grouped UMIs using fgbio
    - bam_to_fastq(): convert BAM files to FASTQ files using samtools

    - cat(): create categorical graphs
    - stack(): create stacked bar plot
    - vol(): create volcano plot
    - torn(): create tornado plot
    - corr(): create correlation plot
    - heat(): create heatmap plot
    '''
    parser_fastq = subparsers.add_parser("fastq", help="FASTQ files", description="FASTQ files", formatter_class=formatter_class)
    subparsers_fastq = parser_fastq.add_subparsers()

    parser_fastq_savemoney = subparsers_fastq.add_parser("savemoney", help="Create savemoney samples.csv for nanopore mixed WPS", description="Create savemoney samples.csv for nanopore mixed WPS", formatter_class=formatter_class)
    
    parser_fastq_revcom = subparsers_fastq.add_parser("revcom", help="Reverse complement all FASTQ files in a directory", description="Reverse complement all FASTQ files in a directory", formatter_class=formatter_class)
    parser_fastq_unzip = subparsers_fastq.add_parser("unzip", help="Unzip gzipped FASTQ files to a new directory", description="Unzip gzipped FASTQ files to a new directory", formatter_class=formatter_class)
    parser_fastq_comb = subparsers_fastq.add_parser("comb", help="Combine multiple FASTQ files into a single FASTQ (.fastq or .fastq.gz)", description="Combine multiple FASTQ files into a single FASTQ (.fastq or .fastq.gz)", formatter_class=formatter_class)
    parser_fastq_split = subparsers_fastq.add_parser("split", help="Split FASTQ files by expected errors", description="Split FASTQ files by expected errors", formatter_class=formatter_class)

    parser_fastq_genotyping = subparsers_fastq.add_parser("genotyping", help="Quantify edit outcomes workflow", description="Quantify edit outcomes workflow", formatter_class=formatter_class)
    parser_fastq_abundances = subparsers_fastq.add_parser("abundances", help="Quantify edit outcomes count & fraction per sample", description="Quantify edit outcomes count & fraction per sample", formatter_class=formatter_class)
    
    parser_fastq_count_motif = subparsers_fastq.add_parser("motif", help="Count motif occurrences in FASTQ files", description="Count motif occurrences in FASTQ files", formatter_class=formatter_class)
    parser_fastq_plot_motif = subparsers_fastq.add_parser("plot_motif", help="Plot motif occurrences from FASTQ files", description="Plot motif occurrences from FASTQ files", formatter_class=formatter_class)
    parser_fastq_plot_alignments = subparsers_fastq.add_parser("plot_alignments", help="Plot alignments from FASTQ files", description="Plot alignments from FASTQ files", formatter_class=formatter_class)
    parser_fastq_count_region = subparsers_fastq.add_parser("region", help="Count region occurrences in FASTQ files", description="Count region occurrences in FASTQ files", formatter_class=formatter_class)
    parser_fastq_count_alignments = subparsers_fastq.add_parser("alignments", help="Count alignments in FASTQ files", description="Count alignments in FASTQ files", formatter_class=formatter_class)
    parser_fastq_plot_paired = subparsers_fastq.add_parser("plot_paired", help="Plot paired regions from FASTQ files", description="Plot paired regions from FASTQ files", formatter_class=formatter_class)
    parser_fastq_paired_regions = subparsers_fastq.add_parser("paired_regions", help="Extract paired regions from FASTQ files", description="Extract paired regions from FASTQ files", formatter_class=formatter_class)
    
    parser_fastq_count_signatures = subparsers_fastq.add_parser("signatures", help="Generate signatures from fastq read region alignments to WT sequence", description="Generate signatures from fastq read region alignments to WT sequence", formatter_class=formatter_class)
    parser_fastq_signatures_convert = subparsers_fastq.add_parser("signatures_convert", help="Rewrite Signature files in another format", description="Rewrite the per-read Signature files of a directory in another format: '.parquet' (small & fast) or '.csv' (human-readable). The counts & aggregate outputs are .csv either way.", formatter_class=formatter_class)
    parser_fastq_count_signatures_dir = subparsers_fastq.add_parser("signatures_dir", help="Count signatures from previously-generated signature dataframes", description="Count signatures from previously-generated signature dataframes (skips fastq processing & alignments)", formatter_class=formatter_class)
    parser_fastq_editing_per_library = subparsers_fastq.add_parser("editing_per_library", help="Determine editing relative library abundance", description="Determine editing relative library abundance", formatter_class=formatter_class)
    
    parser_fastq_extract_umis = subparsers_fastq.add_parser("extract_umis", help="Extract UMIs using umi_tools", description="Extract UMIs using umi_tools", formatter_class=formatter_class)
    parser_fastq_trim_motifs = subparsers_fastq.add_parser("trim", help="Trim motifs with cutadapt", description="Trim motifs with cutadapt", formatter_class=formatter_class)
    parser_fastq_trim_motifs_summary = subparsers_fastq.add_parser("trim_summary", help="Summarize trim motifs cutadapt logs", description="Summarize trim motifs cutadapt logs as a .csv file and stacked bar plot", formatter_class=formatter_class)
    parser_fastq_make_sams = subparsers_fastq.add_parser("make_sams", help="Generate alignments saved as SAM files using bowtie2", description="Generate alignments saved as SAM files using bowtie2", formatter_class=formatter_class)
    parser_fastq_make_bams = subparsers_fastq.add_parser("make_bams", help="Convert SAM files to BAM files using samtools", description="Convert SAM files to BAM files using samtools", formatter_class=formatter_class)
    parser_fastq_bam_umi_tags = subparsers_fastq.add_parser("bam_umi_tags", help="Copy UMI in read ID to RX tag in BAM files using fgbio", description="Copy UMI in read ID to RX tag in BAM files using fgbio", formatter_class=formatter_class)
    parser_fastq_group_umis = subparsers_fastq.add_parser("group_umis", help="Group BAM files by UMI using fgbio", description="Group BAM files by UMI using fgbio", formatter_class=formatter_class)
    parser_fastq_consensus_umis = subparsers_fastq.add_parser("consensus_umis", help="Generate consensus sequences from grouped UMIs using fgbio", description="Generate consensus sequences from grouped UMIs using fgbio", formatter_class=formatter_class)
    parser_fastq_bam_to_fastq = subparsers_fastq.add_parser("bam_to_fastq", help="Convert BAM files to FASTQ files using samtools", description="Convert BAM files to FASTQ files using samtools", formatter_class=formatter_class)
    
    parser_fastq_cat = subparsers_fastq.add_parser("cat", help="Create categorical graphs", description="Create categorical graphs", formatter_class=formatter_class)
    parser_fastq_stack = subparsers_fastq.add_parser("stack", help="Create stacked bar plot", description="Create stacked bar plot", formatter_class=formatter_class)
    parser_fastq_vol = subparsers_fastq.add_parser("vol", help="Create volcano plot", description="Create volcano plot", formatter_class=formatter_class)
    parser_fastq_torn = subparsers_fastq.add_parser("torn", help="Create tornado plot", description="Create tornado plot", formatter_class=formatter_class)
    parser_fastq_corr = subparsers_fastq.add_parser("corr", help="Create correlation plot", description="Create correlation plot", formatter_class=formatter_class)
    parser_fastq_heat = subparsers_fastq.add_parser("heat", help="Create heatmap plot", description="Create heatmap plot", formatter_class=formatter_class)

    # savemoney():
    parser_fastq_savemoney.add_argument("-p","--pt", type=str, help="Working directory when running savemoney (full path required)", required=True)
    parser_fastq_savemoney.add_argument("-q","--fastq_dir", type=str, help="Relative path to fastq directory (contains .fastq files or .fastq.gz files; Default: './fastq')", default='./fastq')
    parser_fastq_savemoney.add_argument("-a","--fasta_dir", type=str, help="Relative path to fasta directory (contains .fasta files; Default: './fasta')", default='./fasta')
    parser_fastq_savemoney.add_argument("-o","--out_dir", type=str, help="Path to output directory (Default: '.' = current directory)", default='.')
    parser_fastq_savemoney.add_argument("-f","--out_file", type=str, help="Name of output file (Default: 'samples.csv')", default='samples.csv')
    
    # Add common arguments: revcom_fastqs() [revcom], unzip_fastqs() [unzip], comb_fastqs() [comb], split_fastqs_by_expected_errors() [split], and genotyping()
    for parser_fastq_common in [parser_fastq_revcom,parser_fastq_unzip,parser_fastq_comb,parser_fastq_split,parser_fastq_genotyping]:
        parser_fastq_common.add_argument("-i","--in_dir", type=str, help="Input directory containing FASTQ files",default='.')
        parser_fastq_common.add_argument("-o","--out_dir", type=str, help="Output directory",default = argparse.SUPPRESS)

    # Add specific arguments: comb_fastqs() [comb]
    parser_fastq_comb.add_argument("-f","--out_file", type=str, help="Name of output FASTQ file (.fastq or .fastq.gz). Disregard if --recursive is set.", default=argparse.SUPPRESS)
    parser_fastq_comb.add_argument("-r","--recursive", action="store_true", help="Recursively combine fastqs in immediate subdirectories (Default: False).", default=False)
    parser_fastq_comb.add_argument("-u","--recursive_unzip", dest="recursive_zip", action="store_false", help="Recursively combine unzipped fastqs in immediate subdirectories.", default=True)
    
    # Add specific arguments: split_fastqs_by_expected_errors() [split]
    parser_fastq_split.add_argument("-t","--threshold", type=float, help="Expected errors threshold for splitting reads (Default: 1.0)", default=1.0)
    parser_fastq_split.add_argument("-r","--recursive", action="store_true", help="Recursively split fastqs in immediate subdirectories", default=False)
    parser_fastq_split.add_argument("-dg","--dont_write_gzip", dest = "write_gzip", action="store_false", help="Don't gzip output FASTQ file(s)", default=True)

    # Add specific arguments: genotyping()
    parser_fastq_genotyping.add_argument("-fp","--out_file_prefix", type=str, help="Name of output file prefix", default=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}')
    
    parser_fastq_genotyping.add_argument("-C","--config_key", type=str, help="Config file key (FWD primer-REV primer) for sequence [flank5(genotype region)flank3 or genotype region only] & res (first amino acid in genotype region)", default=argparse.SUPPRESS)
    parser_fastq_genotyping.add_argument("-S","--sequence", type=str, help="Formatted sequence: flank5(genotype region)flank3 or genotype region only", default=argparse.SUPPRESS)
    parser_fastq_genotyping.add_argument("-r","--res", type=int, help="First amino acid number in genotype region", default=argparse.SUPPRESS)
    
    parser_fastq_genotyping.add_argument("-qa","--qall", type=int, help="Minimum Phred quality score for all bases", default=argparse.SUPPRESS)
    parser_fastq_genotyping.add_argument("-qt","--qtrim", type=int, help="Phred quality threshold for end trimming", default=argparse.SUPPRESS)
    parser_fastq_genotyping.add_argument("-qv","--qavg", type=int, help="Minimum average Phred quality score", default=argparse.SUPPRESS)
    parser_fastq_genotyping.add_argument("-qm","--qmask", type=int, help="Phred quality threshold for masking to N", default=argparse.SUPPRESS)

    parser_fastq_genotyping.add_argument("-s","--save", action="store_true", help="Save read statistics and genotypes files", dest="save", default=argparse.SUPPRESS)
    parser_fastq_genotyping.add_argument("-ns","--no_save", action="store_false", help="Don't save read statistics and genotypes files", dest="save", default=argparse.SUPPRESS)
    parser_fastq_genotyping.add_argument("-m","--masks", action="store_true", help="Include masked sequence and translation",default=False)
    parser_fastq_genotyping.add_argument("-k","--keepX", action="store_true", help="Keep unknown translation (X) in output", default=False)

    parser_fastq_genotyping.add_argument("-ms","--match_score", type=float, help="Match score for pairwise alignment", default=argparse.SUPPRESS)
    parser_fastq_genotyping.add_argument("-mms","--mismatch_score", type=float, help="Mismatch score for pairwise alignment", default=argparse.SUPPRESS)
    parser_fastq_genotyping.add_argument("-ogs","--open_gap_score", type=float, help="Open gap score for pairwise alignment", default=argparse.SUPPRESS)
    parser_fastq_genotyping.add_argument("-egs","--extend_gap_score", type=float, help="Extend gap score for pairwise alignment", default=argparse.SUPPRESS)

    parser_fastq_genotyping.add_argument("-rs", "--resume", action=argparse.BooleanOptionalAction, default=True, help="Skip a fastq file an earlier run genotyped all the way through (Default: True)")
    parser_fastq_genotyping.add_argument("-gs", "--genotype_suf", type=str, choices=[".parquet",".csv",".csv.gz"], default=".parquet", help="Format for the per-sample genotype tables (Default: '.parquet'; falls back to .csv.gz without pyarrow)")

    parser_fastq_genotyping.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)
    
    # abundances():
    parser_fastq_abundances.add_argument("-i", "--df", help="Input file with sample, edit, count, & fraction information", required=True)
    parser_fastq_abundances.add_argument("-d","--desired_edits", nargs="+", help="List of desired edits to isolate (space-separated)",required=True)
    
    parser_fastq_abundances.add_argument("-e","--edit_col", default="Edit", help="Column for edit identifier (Default: 'Edit')")
    parser_fastq_abundances.add_argument("-c","--combinations", default=1, help="Maximum # of desired edit combinations to search for (Default: 1 => single edits)")

    # count_motif() [motif]:
    parser_fastq_count_motif.add_argument("-q","--fastq_dir", help="Path to directory containing FASTQ files", required=True)
    parser_fastq_count_motif.add_argument("-p","--pattern", help="Motif sequence pattern to search for", required=True)
    parser_fastq_count_motif.add_argument("-o","--out_dir", help="Output directory to save results", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}')

    parser_fastq_count_motif.add_argument("-m","--motif", default="motif", help="Name of the motif (Default: 'motif')")
    parser_fastq_count_motif.add_argument("-md","--max_distance", type=int, default=0, help="Maximum Levenshtein distance allowed (i.e., # of mismatches, Default: 0)")
    parser_fastq_count_motif.add_argument("-mr","--max_reads", type=int, default=0, help="Maximum # of reads to process per file")
    parser_fastq_count_motif.add_argument("-mt","--meta", type=str, help="Optional path to metadata CSV/TSV file with 'fastq_file' column")
    parser_fastq_count_motif.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # plot_motif():
    parser_fastq_plot_motif.add_argument("-i", "--df", help="Path to count_motif() output file", required=True)

    parser_fastq_plot_motif.add_argument("-o","--out_dir", type=str, help="Directory to save plots", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}')
    parser_fastq_plot_motif.add_argument("-s","--plot_suf", type=str, default='.all', help="Plot file suffix (Default: '.all' => .png, .pdf, & .svg)")
    parser_fastq_plot_motif.add_argument("-n","--numeric", choices=["count", "fraction"], default="count", help="Numeric column to use for plotting (Default: 'count')")
    parser_fastq_plot_motif.add_argument("-I","--id_col", default="fastq_file", help="Column used for sample ID (Default: 'fastq_file')")
    parser_fastq_plot_motif.add_argument("-ia","--id_axis", default="fastq", help="Label to use on the plot axis (Default: 'fastq')")
    parser_fastq_plot_motif.add_argument("-sf","--stack_figsize", type=parse_tuple_int, default=(7, 3), help="Stacked plot figure size formatted as 'width,height'")
    parser_fastq_plot_motif.add_argument("-hf","--heat_figsize", type=parse_tuple_int, help="Heatmap figure size formateed as 'width,height'")
    parser_fastq_plot_motif.add_argument("-cf","--cutoff_frac", type=float, default=0.01, help="Minimum fraction to include in y-axis (Default: 0.01)")

    # plot_alignments():
    parser_fastq_plot_alignments.add_argument("-q","--fastq_alignments", help="Directory with the fastq alignments dictionary", required=True)
    parser_fastq_plot_alignments.add_argument("-a","--align_col", help="Align column name in the annotated library reference file", required=True)
    parser_fastq_plot_alignments.add_argument("-I","--id_col", help="ID column name in the annotated library reference file", required=True)

    parser_fastq_plot_alignments.add_argument("-o","--out_dir", help="Output directory for plots", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}')
    parser_fastq_plot_alignments.add_argument("-p","--plot_suf", default='.all', help="Plot file suffix (Default: '.all' => .png, .pdf, & .svg)")
    parser_fastq_plot_alignments.add_argument("-s","--show", action="store_true", help="Display plots interactively",default=False)

    # count_region() [region]:
    parser_fastq_count_region.add_argument("-i","--df_ref", help="Annotated reference library file path", required=True)
    parser_fastq_count_region.add_argument("-a","--align_col", help="Align column name in the annotated reference library", required=True)
    parser_fastq_count_region.add_argument("-I","--id_col", help="ID column name in the annotated reference library", required=True)
    parser_fastq_count_region.add_argument("-q","--fastq_dir", help="Directory containing FASTQ files", required=True)
    parser_fastq_count_region.add_argument("-m5","--df_motif5", help="5' motif file path", required=True)
    parser_fastq_count_region.add_argument("-m3","--df_motif3", help="3' motif file path", required=True)

    parser_fastq_count_region.add_argument("-o","--out_dir", help="Output directory", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}')
    parser_fastq_count_region.add_argument("-fc","--fastq_col", help="Fastq column name in the annotated reference library (Default: None)", default=None)
    parser_fastq_count_region.add_argument("-ms","--match_score", type=float, default=2, help="Score for matches (Default: 2)")
    parser_fastq_count_region.add_argument("-mms","--mismatch_score", type=float, default=-1, help="Score for mismatches (Default: -1)")
    parser_fastq_count_region.add_argument("-ogs","--open_gap_score", type=float, default=-10, help="Gap opening score (Default: -10)")
    parser_fastq_count_region.add_argument("-egs","--extend_gap_score", type=float, default=-0.1, help="Gap extension score (Default: -0.1)")
    parser_fastq_count_region.add_argument("-ad","--align_dims", type=parse_tuple_int, default=(0, 0), help="Alignment range formatted as 'start,end' (Default: 0,0 = all reads)")
    parser_fastq_count_region.add_argument("-ac","--align_ckpt", type=int, default=10000, help="Checkpoint frequency (Default: 10000)")
    parser_fastq_count_region.add_argument("-p","--plot_suf", type=str, default=None, help="Plot file suffix (Default: None => no plot, '.all' => .png, .pdf, & .svg)")
    parser_fastq_count_region.add_argument("-s","--show", action="store_true", help="Display plots interactively", default=False)
    parser_fastq_count_region.add_argument("-e","--exact", action="store_true", help="Perform exact matching only", default=False)
    parser_fastq_count_region.add_argument("-as", "--align_suf", type=str, default=".parquet", choices=[".parquet",".csv",".csv.gz"], help="Format for the alignment tables: '.parquet' (Default), '.csv' (human-readable) or '.csv.gz'. parquet holds reads_aligned as a real list of read indexes rather than text, which is where its size & speed come from")
    parser_fastq_count_region.add_argument("-rs", "--resume", action=argparse.BooleanOptionalAction, default=True, help="Pick earlier runs up: skip a fastq file that was aligned all the way through, & carry a killed one on from the read its checkpoint reached (Default: True)")
    parser_fastq_count_region.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # count_alignments() [alignments]:
    parser_fastq_count_alignments.add_argument("-i","--df_ref", help="Annotated reference library file path", required=True)
    parser_fastq_count_alignments.add_argument("-a","--align_col", help="Align column name in the annotated reference library", required=True)
    parser_fastq_count_alignments.add_argument("-I","--id_col", help="ID column name in the annotated reference library", required=True)
    parser_fastq_count_alignments.add_argument("-q", "--fastq_dir", help="Directory containing FASTQ files", required=True)

    parser_fastq_count_alignments.add_argument("-o","--out_dir", help="Output directory", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}')
    parser_fastq_count_alignments.add_argument("-qc","--fastq_col", help="Fastq column name in the annotated reference library (Default: None)", default=None)
    parser_fastq_count_alignments.add_argument("-ms","--match_score", type=float, default=2, help="Match score (Default: 2)")
    parser_fastq_count_alignments.add_argument("-mms","--mismatch_score", type=float, default=-1, help="Mismatch penalty (Default: -1)")
    parser_fastq_count_alignments.add_argument("-ogs","--open_gap_score", type=float, default=-10, help="Gap open penalty (Default: -10)")
    parser_fastq_count_alignments.add_argument("-egs","--extend_gap_score", type=float, default=-0.1, help="Gap extension penalty (Default: -0.1)")
    parser_fastq_count_alignments.add_argument("-ad","--align_dims", type=parse_tuple_int, default=(0, 0), help="Alignment range as 'start,end' (Default: 0,0 = all reads)")
    parser_fastq_count_alignments.add_argument("-ac","--align_ckpt", type=int, default=10000, help="Checkpoint frequency for saving alignment progress")
    parser_fastq_count_alignments.add_argument("-p","--plot_suf", type=str, default=None, help="Plot file suffix (Default: None => no plot, '.all' => .png, .pdf, & .svg)")
    parser_fastq_count_alignments.add_argument("-s","--show", action="store_true", help="Show plots interactively")
    parser_fastq_count_alignments.add_argument("-e","--exact", action="store_true", help="Perform exact matching only", default=False)
    parser_fastq_count_alignments.add_argument("-as", "--align_suf", type=str, default=".parquet", choices=[".parquet",".csv",".csv.gz"], help="Format for the alignment tables: '.parquet' (Default), '.csv' (human-readable) or '.csv.gz'. parquet holds reads_aligned as a real list of read indexes rather than text, which is where its size & speed come from")
    parser_fastq_count_alignments.add_argument("-rs", "--resume", action=argparse.BooleanOptionalAction, default=True, help="Pick earlier runs up: skip a fastq file that was aligned all the way through, & carry a killed one on from the read its checkpoint reached (Default: True)")
    parser_fastq_count_alignments.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # plot_paired():
    parser_fastq_plot_paired.add_argument("-i", "--df", help="Paired region file path", required=True)
    parser_fastq_plot_paired.add_argument("-t", "--title", help="Plot title and output filename (without extension)", required=True)
    
    parser_fastq_plot_paired.add_argument("-o", "--out_dir", help="Output directory", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}')
    parser_fastq_plot_paired.add_argument("-I", "--id_col", default="ID", help="Column name for ID (Default: 'ID')")
    parser_fastq_plot_paired.add_argument("-d", "--desired_col", default="desired", help="Column name for desired sequences (Default: 'desired')")
    parser_fastq_plot_paired.add_argument("-y", "--y", default="count", help="y axis for plots (Default: 'count'; Options: 'count' & 'fraction')")
    parser_fastq_plot_paired.add_argument("-p", "--plot_suf", default=".all", help="Plot file suffix (Default: '.all' => .png, .pdf, & .svg)")
    parser_fastq_plot_paired.add_argument("-s", "--show", action="store_true", help="Display plots interactively")

    # paired_regions():
    parser_fastq_paired_regions.add_argument("-m", "--meta_dir", help="Directory containing meta files", required=True)
    parser_fastq_paired_regions.add_argument("-r1", "--region1_dir", help="Directory with region 1 alignment files", required=True)
    parser_fastq_paired_regions.add_argument("-r2", "--region2_dir", help="Directory with region 2 alignment files", required=True)

    parser_fastq_paired_regions.add_argument("-o", "--out_dir", help="Output directory", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}')
    parser_fastq_paired_regions.add_argument("-I", "--id_col", default="ID", help="Column name for unique identifiers (Default: 'ID')")
    parser_fastq_paired_regions.add_argument("-d", "--desired_col", default="desired", help="Column name for desired sequences (Default: 'desired')")
    parser_fastq_paired_regions.add_argument("-r1a", "--region1_alignment_col", default="r1_alignment", help="Column name for region 1 alignment data")
    parser_fastq_paired_regions.add_argument("-r2a", "--region2_alignment_col", default="r2_alignment", help="Column name for region 2 alignment data")
    parser_fastq_paired_regions.add_argument("-a", "--reads_aligned_col", default="reads_aligned", help="Column name for aligned reads (Default: 'reads_aligned')")
    parser_fastq_paired_regions.add_argument("-p", "--reads_processed_col", default="reads_processed", help="Column name for processed reads (Default: 'reads_processed')")
    parser_fastq_paired_regions.add_argument("-P", "--plot_suf", default=".all", help="Plot file suffix (Default: '.all' => .png, .pdf, & .svg)")
    parser_fastq_paired_regions.add_argument("-s", "--show", action="store_true", help="Display plots interactively")
    parser_fastq_paired_regions.add_argument("-rs", "--resume", action=argparse.BooleanOptionalAction, default=True, help="Skip a sample whose paired table is already written (Default: True)")
    parser_fastq_paired_regions.add_argument("-ps", "--paired_suf", type=str, default=".parquet", choices=[".parquet",".csv",".csv.gz"], help="Format for the paired tables (Default: '.parquet')")
    parser_fastq_paired_regions.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # count_signatures() [signatures]:
    parser_fastq_count_signatures.add_argument("-i", "--df_ref", help="Annotated reference library file path", required=True)
    parser_fastq_count_signatures.add_argument("-q", "--fastq_dir", help="Directory containing FASTQ files", required=True)
    
    parser_fastq_count_signatures_group = parser_fastq_count_signatures.add_mutually_exclusive_group(required=True)
    parser_fastq_count_signatures_group.add_argument("-C", "--config_key", type=str, help="[Required (Option 1)] Config file key (FWD primer_REV primer) with 'motif5' and 'motif3'", default=argparse.SUPPRESS)
    parser_fastq_count_signatures_group.add_argument("-in", "--in_file", help="[Required (Option 2)] Input file (.txt or .csv) with sequences for PrimeDesign. Format: target_name,target_sequence,index (column names required)", default=argparse.SUPPRESS)
    parser_fastq_count_signatures_group.add_argument("-S", "--sequence", help="[Required (Option 3)] Target sequence; retrieved from config_key or in_file if not provided")
    
    parser_fastq_count_signatures.add_argument("-n", "--n_extra_nt", type=int, help="Number of extra nucleotide differences allowed for Signature match (Default: 0)", default=0)
    parser_fastq_count_signatures.add_argument("-Q", "--min_phred", type=int, nargs='+', help="Phred+33 thresholds to score every read at; Signature events below a threshold are read as reference. 0 (unfiltered) is always included and keeps the original filenames (Default: 0 10 20 30)", default=[0, 10, 20, 30])
    parser_fastq_count_signatures.add_argument("-pp", "--position_profile", action=argparse.BooleanOptionalAction, help="Save the per-position difference rate of each fastq file, where a bad sequencing cycle shows up (Default: True)", default=True)
    parser_fastq_count_signatures.add_argument("-m5", "--df_motif5", help="5' motif file path", default=argparse.SUPPRESS)
    parser_fastq_count_signatures.add_argument("-m3", "--df_motif3", help="3' motif file path", default=argparse.SUPPRESS)
    parser_fastq_count_signatures.add_argument("-m", "--meta", help="Meta file path", default=argparse.SUPPRESS)
    parser_fastq_count_signatures.add_argument("-o", "--out_dir", help="Output directory", default='./out/')
    parser_fastq_count_signatures.add_argument("-f", "--out_file", help="Output filename", default=f"{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_count_signatures.csv")
    parser_fastq_count_signatures.add_argument("-sc", "--signature_col", help="Signature column name in the annotated reference library (Default: 'Signature')", default='Signature')
    parser_fastq_count_signatures.add_argument("-I", "--id_col", help="ID column name in the annotated reference library (Default: 'ID')", default='ID')
    parser_fastq_count_signatures.add_argument("-e", "--edit_col", help="Edit column name in the annotated reference library (Default: 'Edit')", default='Edit')
    parser_fastq_count_signatures.add_argument("-qc", "--fastq_col", help="Fastq column name in the annotated reference library; restricts each fastq file to the pegRNAs whose column value matches it (Default: None => every pegRNA is used for every fastq file). Reads with indels/substitutions at a pegRNA cut site are labeled '{edit} indels' or '{edit} non-indels' whenever the library has a nick or spacer column, with or without this", default=None)
    parser_fastq_count_signatures.add_argument("-spc", "--spacer_col", help="Spacer column name in the annotated reference library used to find pegRNA cut sites (Default: 'Spacer_sequence')", default='Spacer_sequence')
    parser_fastq_count_signatures.add_argument("-nspc", "--ngRNA_spacer_col", help="ngRNA spacer column name in the annotated reference library (same row as the pegRNA spacer); probably 'ngRNA_Spacer_sequence'. Used to also search ngRNA nick sites if 'Signature_ngRNA_nick_index' (from 'edms pe signature') is missing; labeled '{edit} ngRNA indels' or '{edit} ngRNA non-indels' (Default: None => pegRNA cut sites only)", default=None)
    parser_fastq_count_signatures.add_argument("-cw", "--cut_window", type=int, help="Number of additional nucleotides from the cut site to search for indels/substitutions (Default: 0 => overlap or directly adjacent)", default=0)
    parser_fastq_count_signatures.add_argument("-ms", "--match_score", type=float, default=2, help="Score for matches (Default: 2)")
    parser_fastq_count_signatures.add_argument("-mm", "--mismatch_score", type=float, default=-1, help="Score for mismatches (Default: -1)")
    parser_fastq_count_signatures.add_argument("-og", "--open_gap_score", type=float, default=-10, help="Gap opening score (Default: -10)")
    parser_fastq_count_signatures.add_argument("-eg", "--extend_gap_score", type=float, default=-0.1, help="Gap extension score (Default: -0.1)")
    parser_fastq_count_signatures.add_argument("-ad", "--align_dims", type=parse_tuple_int, default=(0, 0), help="Alignment range formatted as 'start,end' (Default: 0,0 = all reads)")
    parser_fastq_count_signatures.add_argument("-ac", "--align_ckpt", type=int, default=10000, help="Checkpoint frequency (Default: 10000)")
    parser_fastq_count_signatures.add_argument("-sa", "--save_alignments", action="store_true", help="Save alignments (Default: False, save memory)", default=False)
    parser_fastq_count_signatures.add_argument("-l", "--literal_eval", action='store_true', dest='literal_eval', help="Convert string representations", default=False)
    parser_fastq_count_signatures.add_argument("-p", "--plot_suf", type=str, help="Plot file suffix (Default: None => no plot, '.all' => .png, .pdf, & .svg)", default=argparse.SUPPRESS)
    parser_fastq_count_signatures.add_argument("-s", "--show", action="store_true", help="Display plots interactively", default=False)
    parser_fastq_count_signatures.add_argument("-sf", "--signature_suf", type=str, choices=['.parquet', '.csv', '.csv.gz'], default='.parquet', help="Format of the per-read Signature files (Default: .parquet, ~14x smaller & ~10x faster than .csv; falls back to .csv.gz without pyarrow). The counts & aggregate outputs stay .csv whatever this says.")
    parser_fastq_count_signatures.add_argument("-hr", "--human_readable", action="store_const", dest="signature_suf", const=".csv", help="Write the per-read Signature files as .csv, as before; shorthand for '-sf .csv'")
    parser_fastq_count_signatures.add_argument("-rs", "--resume", action=argparse.BooleanOptionalAction, default=True, help="Pick a killed run up where it stopped: fastq files still in the fastq directory are aligned (from the read their checkpoint reached), & samples an earlier run finished are counted from their Signature files without being aligned again (Default: True)")
    parser_fastq_count_signatures.add_argument("-fs", "--fastq_suf", type=str, default='.fastq.gz', help="Fastq suffix used to name a sample counted from a Signature file an earlier run left (Default: .fastq.gz)")
    parser_fastq_count_signatures.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # signature_convert_dir() [signatures_convert]:
    parser_fastq_signatures_convert.add_argument("-i", "--dir", help="Directory holding Signature files (or, with -r, a run directory holding 'Signature' directories)", required=True)
    parser_fastq_signatures_convert.add_argument("-sf", "--signature_suf", type=str, choices=['.parquet', '.csv', '.csv.gz'], default='.csv', help="Format to write (Default: .csv, i.e. back to human-readable)")
    parser_fastq_signatures_convert.add_argument("-o", "--out_dir", type=str, help="Directory for the new files (Default: beside the originals)", default=None)
    parser_fastq_signatures_convert.add_argument("-rp", "--replace", action="store_true", help="Delete each original once its new file is written (Default: False)", default=False)
    parser_fastq_signatures_convert.add_argument("-r", "--recursive", action="store_true", help="Search the directory for 'Signature' directories (Default: False)", default=False)
    parser_fastq_signatures_convert.add_argument("-sg", "--signature_folder", type=str, help="Signature directory name (Default: 'Signature')", default='Signature')
    parser_fastq_signatures_convert.add_argument("-s", "--show", action="store_true", help="Print a line per file & the total (Default: False)", default=False)

    # count_signatures_dir() [signatures_dir]:
    parser_fastq_count_signatures_dir.add_argument("-i", "--df_ref", help="Annotated reference library file path", required=True)
    parser_fastq_count_signatures_dir.add_argument("-sd", "--signature_dir", help="Directory containing signature .csv files from 'edms fastq signatures' (Default: the 'Signature' directory in its out_dir); searched recursively with -r", required=True)

    parser_fastq_count_signatures_dir.add_argument("-r", "--recursive", action="store_true", help="Search signature_dir recursively for signature folders & combine them into a single output (Default: False)", default=False)
    parser_fastq_count_signatures_dir.add_argument("-sf", "--signature_folder", help="Signature directory name to search for with -r (Default: 'Signature')", default='Signature')
    parser_fastq_count_signatures_dir.add_argument("-n", "--n_extra_nt", type=int, help="Number of extra nucleotide differences that were allowed for Signature match; >0 also writes the 'Exact_match' outputs (Default: 0)", default=0)
    parser_fastq_count_signatures_dir.add_argument("-Q", "--min_phred", type=int, nargs='+', help="Phred+33 thresholds to recount at, read from the '{id_col}_Q#' columns count_signatures() wrote (Default: 0 10 20 30)", default=[0, 10, 20, 30])
    parser_fastq_count_signatures_dir.add_argument("-qc", "--fastq_col", help="Fastq column name in the annotated reference library; restricts each fastq file to the pegRNAs whose column value matches it (Default: None => every pegRNA is used for every fastq file). Cut site outcomes assigned by 'edms fastq signatures' are counted with or without this", default=None)
    parser_fastq_count_signatures_dir.add_argument("-m", "--meta", help="Meta file path", default=argparse.SUPPRESS)
    parser_fastq_count_signatures_dir.add_argument("-st", "--stats", help="'edms fastq signatures' stats file path (or a directory searched recursively for '*_stats.csv') with 'file', 'reads_total', & 'reads_processed' columns (Default: None => inferred from the signature dataframes)", default=argparse.SUPPRESS)
    parser_fastq_count_signatures_dir.add_argument("-qs", "--fastq_suf", help="Fastq file suffix appended to the signature filenames to recover 'fastq_file' (Default: '.fastq.gz')", default='.fastq.gz')
    parser_fastq_count_signatures_dir.add_argument("-o", "--out_dir", help="Output directory", default='./out/')
    parser_fastq_count_signatures_dir.add_argument("-f", "--out_file", help="Output filename", default=f"{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_count_signatures.csv")
    parser_fastq_count_signatures_dir.add_argument("-sc", "--signature_col", help="Signature column name in the annotated reference library (Default: 'Signature')", default='Signature')
    parser_fastq_count_signatures_dir.add_argument("-I", "--id_col", help="ID column name in the annotated reference library (Default: 'ID')", default='ID')
    parser_fastq_count_signatures_dir.add_argument("-e", "--edit_col", help="Edit column name in the annotated reference library (Default: 'Edit')", default='Edit')
    parser_fastq_count_signatures_dir.add_argument("-ad", "--align_dims", type=parse_tuple_int, default=(0, 0), help="Alignment range that was used formatted as 'start,end' (Default: 0,0 = all reads)")
    parser_fastq_count_signatures_dir.add_argument("-l", "--literal_eval", action='store_true', dest='literal_eval', help="Convert string representations", default=False)
    parser_fastq_count_signatures_dir.add_argument("-p", "--plot_suf", type=str, help="Plot file suffix (Default: None => no plot, '.all' => .png, .pdf, & .svg)", default=argparse.SUPPRESS)
    parser_fastq_count_signatures_dir.add_argument("-s", "--show", action="store_true", help="Display plots interactively", default=False)
    parser_fastq_count_signatures_dir.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # editing_per_library():
    parser_fastq_editing_per_library.add_argument("-e", "--edit_dc", help="Path to directory with edit outcomes files", required=True)
    parser_fastq_editing_per_library.add_argument("-p", "--paired_regions_dc", help="Path to directory with paired regions files", required=True)
    parser_fastq_editing_per_library.add_argument("-qi", "--fastq_ids", help="Path to file containing fastq IDs for 'genotyping' and 'paired_regions'", required=True)

    parser_fastq_editing_per_library.add_argument("-o", "--out_dir", type=str, help="Output directory to save results (Default: ./out/date_time)", default=f"./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}")
    parser_fastq_editing_per_library.add_argument("-c", "--count", default="count", help="Column to use for epeg-ngRNA counts (Default: 'count')")
    parser_fastq_editing_per_library.add_argument("-ps", "--psuedocount", type=int, default=1, help="Pseudocount to add to all counts (Default: 1)")

    # extract_umis():
    parser_fastq_extract_umis.add_argument("-q", "--fastq_dir", help="Directory containing FASTQ files", required=True)

    parser_fastq_extract_umis.add_argument("-o", "--out_dir", help="Output directory (Default: ./extract_umis)", default=f'./extract_umis')
    parser_fastq_extract_umis.add_argument("-b", "--bc_pattern", help="UMI barcode pattern (Default: NNNNNNNNNNNNNNNN)", default="NNNNNNNNNNNNNNNN")
    parser_fastq_extract_umis.add_argument("-e", "--env", help="Conda environment with umi_tools installed (name or path, Default: umi_tools)", default="umi_tools")
    parser_fastq_extract_umis.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # trim_motifs() [trim]:
    parser_fastq_trim_motifs.add_argument("-q", "--fastq_dir", help="Directory containing FASTQ files (with UMIs extracted)", required=True)

    parser_fastq_trim_motifs.add_argument("-o", "--out_dir", help="Output directory (Default: ./trim_motifs)", default=f'./trim_motifs')

    parser_fastq_trim_motifs.add_argument("-C", "--config_key", type=str, help="[Required (Option 1)] Config file key (FWD primer_REV primer) with 'motif5' and 'motif3'", default=argparse.SUPPRESS)
    parser_fastq_trim_motifs.add_argument("-i", "--in_file", help="[Required (Option 2)] Input file (.txt or .csv) with sequences for PrimeDesign. Format: target_name,target_sequence (column names required)", default=argparse.SUPPRESS)
    parser_fastq_trim_motifs.add_argument("-m5", "--motif5", help="[Required (Option 3 and/or)] 5' motif sequence to trim", default=argparse.SUPPRESS)
    parser_fastq_trim_motifs.add_argument("-m3", "--motif3", help="[Required (Option 3 and/or)] 3' motif sequence to trim", default=argparse.SUPPRESS)

    parser_fastq_trim_motifs.add_argument("-l", "--motif_length", type=int, help="Trim 'in_file' motifs to this length (Default: 21)", default=21)
    parser_fastq_trim_motifs.add_argument("-r", "--error_rate", type=float, help="Maximum error rate allowed in each motif (Default: 0.1 = 10%%)", default=0.1)
    parser_fastq_trim_motifs.add_argument("-E", "--max_expected_errors", type=float, help="Maximum expected errors after trimming motifs (Default: None; 0.2 recommended)", default=argparse.SUPPRESS)
    parser_fastq_trim_motifs.add_argument("-e", "--env", help="Conda environment with cutadapt installed (name or path, Default: umi_tools)", default="umi_tools")
    parser_fastq_trim_motifs.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)
    parser_fastq_trim_motifs.add_argument("-S", "--no_summary", dest="summary", action="store_false", help="Skip summarizing cutadapt logs as a .csv file and stacked bar plot (Default: False)", default=True)

    # trim_motifs_summary() [trim_summary]:
    parser_fastq_trim_motifs_summary.add_argument("-p", "--pt", help="Trim motifs output directory, its '.trim_motifs' log subdirectory, or a combined sh log file (Default: ./trim_motifs)", default='./trim_motifs')
    parser_fastq_trim_motifs_summary.add_argument("-o", "--out_dir", help="Output directory (Default: the '.trim_motifs' log subdirectory or the combined sh log file's directory)", default=None)
    parser_fastq_trim_motifs_summary.add_argument("-c", "--csv_file", help="Summary .csv file name (Default: trim_motifs_summary.csv)", default='trim_motifs_summary.csv')
    parser_fastq_trim_motifs_summary.add_argument("-f", "--plot_file", help="Summary plot file name (Default: trim_motifs_summary.pdf)", default='trim_motifs_summary.pdf')
    parser_fastq_trim_motifs_summary.add_argument("-W", "--figsize_width", type=float, help="Figure width (Default: 6)", default=6)
    parser_fastq_trim_motifs_summary.add_argument("-H", "--figsize_height_per_fastq", type=float, help="Figure height per FASTQ file (Default: 0.35)", default=0.35)
    parser_fastq_trim_motifs_summary.add_argument("-P", "--figsize_height_pad", type=float, help="Additional figure height for axis labels and legend (Default: 1.5)", default=1.5)
    parser_fastq_trim_motifs_summary.add_argument("-s", "--show", action="store_true", help="Show plot (Default: False)", default=False)

    # make_sams():
    parser_fastq_make_sams.add_argument("-q", "--fastq_dir", help="Directory containing FASTQ files", required=True)

    parser_fastq_make_sams.add_argument("-o", "--out_dir", help="Output directory (Default: ./make_sams)", default=f'./make_sams')

    parser_fastq_make_sams_group = parser_fastq_make_sams.add_mutually_exclusive_group(required=True)
    parser_fastq_make_sams_group.add_argument("-i", "--in_file", help="Input file (.txt or .csv) with sequences for PrimeDesign. Format: target_name,target_sequence,index (column names required)", default=argparse.SUPPRESS)
    parser_fastq_make_sams_group.add_argument("-f", "--fasta", help="Reference FASTA file for alignment", default=argparse.SUPPRESS)

    parser_fastq_make_sams.add_argument("-s", "--sensitivity", choices=["very-sensitive", "sensitive", "fast", "very-fast", "very-sensitive-local", "sensitive-local", "fast-local", "very-fast-local"], 
                                        default="very-sensitive", help="Bowtie2 sensitivity setting (Default: very-sensitive)")
    parser_fastq_make_sams.add_argument("-e", "--env", help="Conda environment with bowtie2 installed (name or path, Default: umi_tools)", default="umi_tools")
    parser_fastq_make_sams.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # make_bams():
    parser_fastq_make_bams.add_argument("-s", "--sam_dir", help="Directory containing SAM files", required=True)

    parser_fastq_make_bams.add_argument("-o", "--out_dir", help="Output directory (Default: ./make_bams)", default=f'./make_bams')
    parser_fastq_make_bams.add_argument("-e", "--env", help="Conda environment with samtools installed (name or path, Default: umi_tools)", default="umi_tools")
    parser_fastq_make_bams.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # bam_umi_tags():
    parser_fastq_bam_umi_tags.add_argument("-b", "--bam_dir", help="Directory containing bam files", required=True)

    parser_fastq_bam_umi_tags.add_argument("-o", "--out_dir", help="Output directory (Default: ./bam_umi_tags)", default=f'./bam_umi_tags')
    parser_fastq_bam_umi_tags.add_argument("-e", "--env", help="Conda environment with fgbio installed (name or path, Default: umi_tools)", default="umi_tools")
    parser_fastq_bam_umi_tags.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # group_umis():
    parser_fastq_group_umis.add_argument("-b", "--bam_dir", help="Directory containing BAM files", required=True)

    parser_fastq_group_umis.add_argument("-o", "--out_dir", help="Output directory (Default: ./group_umis)", default=f'./group_umis')
    parser_fastq_group_umis.add_argument("-s", "--strategy", choices=["Identical","Edit","Adjacency", "Paired"], help="umi grouping strategy (Default: Adjacency)", default="Adjacency")
    parser_fastq_group_umis.add_argument("-E", "--edits", type=int, help="Maximum edit distance to group UMIs (Default: 1)", default=1)
    parser_fastq_group_umis.add_argument("-e", "--env", help="Conda environment with fgbio installed (name or path, Default: umi_tools)", default="umi_tools")
    parser_fastq_group_umis.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # consensus_umis():
    parser_fastq_consensus_umis.add_argument("-b", "--bam_dir", help="Directory containing grouped BAM files", required=True)

    parser_fastq_consensus_umis.add_argument("-o", "--out_dir", help="Output directory (Default: ./consensus_umis)", default=f'./consensus_umis')
    parser_fastq_consensus_umis.add_argument("-m", "--min_reads", type=int, help="Minimum reads per UMI to call consensus (Default: 1)", default=1)
    parser_fastq_consensus_umis.add_argument("-e", "--env", help="Conda environment with fgbio installed (name or path, Default: umi_tools)", default="umi_tools")
    parser_fastq_consensus_umis.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # bam_to_fastq():
    parser_fastq_bam_to_fastq.add_argument("-b", "--bam_dir", help="Directory containing BAM files", required=True)

    parser_fastq_bam_to_fastq.add_argument("-o", "--out_dir", help="Output directory (Default: ./bam_to_fastq)", default=f'./bam_to_fastq')
    parser_fastq_bam_to_fastq.add_argument("-e", "--env", help="Conda environment with samtools installed (name or path, Default: umi_tools)", default="umi_tools")
    parser_fastq_bam_to_fastq.add_argument("-sh", "--sh", action="store_true", help="Combine output log files into a single file in working directory (Default: False)", default=False)

    # cat():
    add_common_plot_cat_args(parser_fastq_cat, fastq_parser=True)

    # stack():
    add_common_plot_stack_args(parser_fastq_stack, fastq_parser=True)

    # vol():
    add_common_plot_vol_args(parser_fastq_vol, fastq_parser=True)
    
    # torn():
    add_common_plot_scat_args(parser_fastq_torn, fastq_torn_parser=True)

    # corr():
    add_common_plot_scat_args(parser_fastq_corr, fastq_corr_parser=True)

    # heat():
    add_common_plot_heat_args(parser_fastq_heat, fastq_parser=True)
    
    # Set defaults
    parser_fastq_savemoney.set_defaults(func=fq.savemoney)
    parser_fastq_revcom.set_defaults(func=fq.revcom_fastqs)
    parser_fastq_unzip.set_defaults(func=fq.unzip_fastqs)
    parser_fastq_comb.set_defaults(func=fq.comb_fastqs)
    parser_fastq_genotyping.set_defaults(func=fq.genotyping)
    parser_fastq_abundances.set_defaults(func=fq.abundances)
    parser_fastq_count_motif.set_defaults(func=fq.count_motif)
    parser_fastq_plot_motif.set_defaults(func=fq.plot_motif)
    parser_fastq_plot_alignments.set_defaults(func=fq.plot_alignments)
    parser_fastq_count_region.set_defaults(func=fq.count_region)
    parser_fastq_count_alignments.set_defaults(func=fq.count_alignments)
    parser_fastq_plot_paired.set_defaults(func=fq.plot_paired)
    parser_fastq_paired_regions.set_defaults(func=fq.paired_regions)
    parser_fastq_count_signatures.set_defaults(func=fq.count_signatures)
    parser_fastq_signatures_convert.set_defaults(func=fq.signature_convert_dir)
    parser_fastq_count_signatures_dir.set_defaults(func=fq.count_signatures_dir)
    parser_fastq_editing_per_library.set_defaults(func=fq.editing_per_library)
    parser_fastq_extract_umis.set_defaults(func=fq.extract_umis)
    parser_fastq_trim_motifs.set_defaults(func=fq.trim_motifs)
    parser_fastq_trim_motifs_summary.set_defaults(func=fq.trim_motifs_summary)
    parser_fastq_make_sams.set_defaults(func=fq.make_sams)
    parser_fastq_make_bams.set_defaults(func=fq.make_bams)
    parser_fastq_bam_umi_tags.set_defaults(func=fq.bam_umi_tags)
    parser_fastq_group_umis.set_defaults(func=fq.group_umis)
    parser_fastq_consensus_umis.set_defaults(func=fq.consensus_umis)
    parser_fastq_bam_to_fastq.set_defaults(func=fq.bam_to_fastq)
    parser_fastq_cat.set_defaults(func=fq.cat)
    parser_fastq_stack.set_defaults(func=fq.stack)
    parser_fastq_vol.set_defaults(func=fq.vol)
    parser_fastq_torn.set_defaults(func=fq.torn)
    parser_fastq_corr.set_defaults(func=fq.corr)

    '''
    edms.bio.pe:
    - prime_designer() [designer]: Execute PrimeDesign saturation mutagenesis (EDMS version)
    - pilot_screen() [pilot]: Create pilot screen for EDMS
    - epegRNA_linkers() [linkers]: Generate epegRNA linkers between PBS and 3' hairpin motif & finish annotations
    - merge(): rejoins epeg/ngRNAs & creates ngRNA_groups
    - sensor_designer() [sensor]: design pegRNA sensors
    - pegRNA_outcome() [outcome]: confirm that pegRNAs should create the predicted edits
    - pegRNA_signature() [signature]: create signatures for pegRNA outcomes using alignments
    - epegRNA_fastas() [fasta]: generate FASTA files representing epegRNAs cloned into a linearized vector
    '''
    parser_pe = subparsers.add_parser("pe", help="Prime Editing", formatter_class=formatter_class)
    subparsers_pe = parser_pe.add_subparsers()

    parser_pe_prime_designer = subparsers_pe.add_parser("designer", help="Execute PrimeDesign saturation mutagenesis (EDMS version)", description="Execute PrimeDesign saturation mutagenesis (EDMS version)", formatter_class=formatter_class)
    parser_pe_pilot_screen = subparsers_pe.add_parser("pilot", help="Determine pilot screen for EDMS", description="Determine pilot screen for EDMS", formatter_class=formatter_class)
    parser_pe_epegRNA_linkers = subparsers_pe.add_parser("linkers", help="Generate epegRNA linkers between PBS and 3' hairpin motif", description="Generate epegRNA linkers between PBS and 3' hairpin motif", formatter_class=formatter_class)
    parser_pe_merge = subparsers_pe.add_parser("merge", help="rejoins epeg/ngRNAs & creates ngRNA groups", description="rejoins epeg/ngRNAs & creates ngRNA groups", formatter_class=formatter_class)
    parser_pe_sensor_designer = subparsers_pe.add_parser("sensor", help='Design pegRNA sensors', description='Design pegRNA sensors', formatter_class=formatter_class)
    parser_pe_pegRNA_outcome = subparsers_pe.add_parser("outcome", help="Confirm that pegRNAs should create the predicted edit", description="Confirm that pegRNAs should create the predicted edit", formatter_class=formatter_class)
    parser_pe_pegRNA_signature = subparsers_pe.add_parser("signature", help="Create signatures for pegRNA outcomes using alignments", description="Create signatures for pegRNA outcomes using alignments", formatter_class=formatter_class)
    parser_pe_epegRNA_fasta = subparsers_pe.add_parser("fasta", help="Generate FASTA files representing epegRNAs cloned into a linearized vector", description="Generate FASTA files representing epegRNAs cloned into a linearized vector", formatter_class=formatter_class)

    # prime_designer() [designer]:
    parser_pe_prime_designer.add_argument("-i", "--in_file", type=str, dest='in_file', help="[Required (Option 1)] Input file (.csv or .txt) with sequences for PrimeDesign. Format: target_name,target_sequence,index (Required). See examples below...")
    parser_pe_prime_designer.add_argument("-n", "--name", type=str, dest='target_name',help="[Required (Option 2)] Name of the target")
    parser_pe_prime_designer.add_argument("-f5", "--flank5", type=str, dest='flank5_sequence', help="[Required (Option 2)] 5' flank sequence (in-frame, length divisible by 3)")
    parser_pe_prime_designer.add_argument("-t", "--target", type=str, dest='target_sequence', help="[Required (Option 2)] Target sequence (in-frame, length divisible by 3)")
    parser_pe_prime_designer.add_argument("-f3", "--flank3", type=str, dest='flank3_sequence', help="[Required (Option 2)] 3' flank sequence (in-frame, length divisible by 3)")
    parser_pe_prime_designer.add_argument("-x", "--index", type=int, default=1,
                        help="[Required (Option 2)] Index of 1st amino acid or base in target sequence (Default: 1)")
    
    parser_pe_prime_designer.add_argument("-pf", "--pe_format", type=str, default="NNNNNNNNNNNNNNNNN/NNN[NGG]",
                        help="Prime editing formatting including the spacer, cut index -> /, and protospacer adjacent motif (PAM) -> [PAM] (Default: NNNNNNNNNNNNNNNNN/NNN[NGG]). Warning: Changing pe_format prevents silent mutations from being applied.")
    parser_pe_prime_designer.add_argument("-pl", "--pbs_length_list", type=int, default=argparse.SUPPRESS, nargs="+",
                        help="List of primer binding site (PBS) lengths for the pegRNA extension")
    parser_pe_prime_designer.add_argument("-rl", "--rtt_length_list", type=int, default=argparse.SUPPRESS, nargs="+",
                        help="List of reverse transcription template (RTT) lengths for the pegRNA extension")
    parser_pe_prime_designer.add_argument("-ndmin", "--nicking_distance_minimum", type=int, default=0,
                        help="Minimum nicking distance for pegRNA designs (Default: 0 nt)")
    parser_pe_prime_designer.add_argument("-ndmax", "--nicking_distance_maximum", type=int, default=100,
                        help="Maximum nicking distance for pegRNA designs (Default: 100 nt)")
    parser_pe_prime_designer.add_argument("-fc1", "--filter_c1_extension", action="store_true",
                        help="Filter against pegRNA extensions that start with a C base (Default: False)", default=False)
    parser_pe_prime_designer.add_argument("-nsm", "--no_silent_mutation", dest="silent_mutation", action="store_false",
                        help="Disable silent mutation", default=True)
    parser_pe_prime_designer.add_argument("-gwd", "--genome_wide_design", action="store_true",
                        help="Whether this is a genome-wide pooled design. This option designs a set of pegRNAs per input without ranging PBS and RTT parameters", default=False)
    parser_pe_prime_designer.add_argument("-sm", "--saturation_mutagenesis", type=str, choices=['aa', 'aa_subs', 'aa_ins', 'aa_dels', 'aa_silent', 'base'], help="Saturation mutagenesis design with prime editing. The 'aa' option makes all amino acid substitutions ('aa_subs'), +1 amino acid insertions ('aa_ins'), and -1 amino acid deletions ('aa_dels'). The 'aa_silent' option makes all possible silent codon changes. The 'base' option makes DNA base changes.", default=None)
    parser_pe_prime_designer.add_argument("-npe", "--number_of_pegrnas", type=int, default=3,
                        help="Max number of pegRNAs to design (Default: 3)")
    parser_pe_prime_designer.add_argument("-nng", "--number_of_ngrnas", type=int, default=3,
                        help="Max number of ngRNAs to design (Default: 3)")
    parser_pe_prime_designer.add_argument("-ndp", "--nicking_distance_pooled", type=int, default=75,
                        help="The nicking distance between pegRNAs and ngRNAs for pooled designs. PE3b annotation is priority (PE3b seed -> PE3b non-seed), followed by nicking distance closest to this parameter. (Default: 75 bp)")
    parser_pe_prime_designer.add_argument("-hd", "--homology_downstream", type=int, default=10,
                        help="Minimum RT extension length downstream of an edit for pegRNA designs (Default: 10 nt)")
    parser_pe_prime_designer.add_argument("-plp", "--pbs_length_pooled_list", type=int, dest='pbs_length_pooled_list', nargs="+", default=[11,13,15],
                        help="List of PBS lengths to design pegRNAs for pooled design applications (Default: 11,13,15)")
    parser_pe_prime_designer.add_argument("-rmp", "--rtt_max_length_pooled", type=int, default=50,
                        help="Maximum RTT length to design pegRNAs for pooled design applications (Default: 50 nt)")
    parser_pe_prime_designer.add_argument("-sc", "--scaffold_sequence", type=str, default="GTTTAAGAGCTATGCTGGAAACAGCATAGCAAGTTTAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC",
                        help="sgRNA scaffold sequence (Default: SpCas9 flip + extend)")
    parser_pe_prime_designer.add_argument("-e", "--enzymes", type=str, nargs="+", help="list of type IIS RE enzymes (i.e., Esp3I, BsaI, BspMI) to check for in pegRNAs and ngRNAs (Default: ['Esp3I'])", default=['Esp3I'])
    parser_pe_prime_designer.add_argument("-dr", "--dont_replace", action='store_false',dest='replace', help="Do not replace pegRNAs and remove ngRNAs with RE enzyme sites", default=True)
    parser_pe_prime_designer.add_argument("-o", "--out_dir", type=str, help="Name of output directory (Default: ./PrimeDesign/DATETIMESTAMP_PrimeDesign)", default='./PrimeDesign/DATETIMESTAMP_PrimeDesign')
    parser_pe_prime_designer.add_argument("-pd", '--pegRNAs_dir', type=str, help='Directory to save pegRNAs with RE sites before and after codon swap (Default: ./pegRNAs)', default='./pegRNAs')
    parser_pe_prime_designer.add_argument("-nd", '--ngRNAs_dir', type=str, help='Directory to save ngRNAs with RE sites before removal (Default: ./ngRNAs)', default='./ngRNAs')

    # Help message for edms pe prime_designer because input file format can't be captured as block text by Myformatter(RichHelpFormatter):
    if any(["edms" in argv for argv in sys.argv]) and "pe" in sys.argv and "designer" in sys.argv and ("--help" in sys.argv or "-h" in sys.argv):
        parser_pe_prime_designer.print_help()
        rprint("""[red]
Examples:[/red]
  [cyan]--in_file[/cyan] [dark_magenta]IN_FILE[/dark_magenta]
  [blue]Input file (.csv or .txt) with sequences for PrimeDesign.
  Format: target_name,target_sequence,index

  *** Example saturation_mutagenesis.CSV file *** ---------------------------------------
  |											|
  |	target,ATGTGC(TGTGATGGTATGCCGGCGTAGTAA)TCGTAG,1		                        |
  |											|
  ---------------------------------------------------------------------------------------

  *** Example saturation_mutagenesis.TXT file *** ---------------------------------------
  |											|
  |	target	ATGTGC(TGTGATGGTATGCCGGCGTAGTAA)TCGTAG   1                              |
  |											|
  ---------------------------------------------------------------------------------------

  *** Example not_saturation_mutagenesis.CSV file *** -----------------------------------
  |											|
  |	target_01_substitution,ATGTGCTGTGATGGTAT(G/A)CCGGCGTAGTAATCGTAGC,1		|
  |	target_01_insertion,ATGTGCTGTGATGGTATG(+ATCTCGATGA)CCGGCGTAGTAATCGTAGC,1	|
  |	target_01_deletion,ATGTGCTGTGATGG(-TATGCCG)GCGTAGTAATCGTAGC,1			|
  |											|
  ---------------------------------------------------------------------------------------

  *** Example not_saturation_mutagenesis.TXT file *** -----------------------------------
  |											|
  |	target_01_substitution	ATGTGCTGTGATGGTAT(G/A)CCGGCGTAGTAATCGTAGC   1           |
  |	target_01_insertion	ATGTGCTGTGATGGTATG(+ATCTCGATGA)CCGGCGTAGTAATCGTAGC  1   |
  |	target_01_deletion	ATGTGCTGTGATGG(-TATGCCG)GCGTAGTAATCGTAGC    1           |
  |											|
  ---------------------------------------------------------------------------------------

  *** Formatting different DNA edits *** ------------------------------------------------
  |											|
  |	Substitution edit:	Format: (reference/edit)	Example:(G/A)		|
  |	Insertion edit:		Format: (+insertion)		Example:(+ATCG)		|
  |	Deletion edit:		Format: (-deletion)		Example:(-ATCG)		|
  |											|
  ---------------------------------------------------------------------------------------

  *** Combination edit example *** ------------------------------------------------------
  |											|
  |	Reference:			ATGCTGTGAT G TCGTGATG    A			|
  |	Edit:				A--CTGTGAT C TCGTGATGatcgA			|
  |	Sequence format:	A(-TG)CTGTGAT(G/C)TCGTGATG(+atcg)A			|
  |											|
  ---------------------------------------------------------------------------------------[/blue]""")
        sys.exit()

    # Pilot_Screen() [pilot]:
    parser_pe_pilot_screen.add_argument("-i", "--pegRNAs", type=str, dest='pegRNAs_dir',help="Directory with pegRNAs from prime_designer() output", required=True)
    parser_pe_pilot_screen.add_argument("-m", "--mutations", type=str, dest='mutations_pt', help="Path to mutations file (COSMIC or ClinVar)", required=True)
    
    parser_pe_pilot_screen.add_argument("-d", "--database", type=str, choices=['COSMIC', 'ClinVar'], default='COSMIC', help="Database to use for priority mutations (Default: 'COSMIC')")
    parser_pe_pilot_screen.add_argument("-l", "--literal_eval", action='store_false', dest='literal_eval', help="Convert string representations", default=False)

    # epegRNA_linkers() [linkers]:
    parser_pe_epegRNA_linkers.add_argument("-i", "--pegRNAs", help='Path to pegRNAs file',required=True)

    parser_pe_epegRNA_linkers.add_argument("-ems", '--epegRNA_motif_sequence', default='tevo2', help='epegRNA motif name or sequence; tevo2: CGTCGGTTCTACCTAGTTACGACGTTAAACCAACTAGGA, tevopreQ1: CGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAA (Default: tevo2)')
    parser_pe_epegRNA_linkers.add_argument("-lp", '--linker_pattern', type=str, default=argparse.SUPPRESS, help='epegRNA linker pattern (Default: NNNNNNNN)')
    parser_pe_epegRNA_linkers.add_argument("-em", '--excluded_motifs', type=str, nargs="+", default=['Esp3I'], help="list of motifs or type IIS RE enzymes (i.e., Esp3I, BsaI, BspMI) to exclude from linker generation (Default: ['Esp3I'])")
    parser_pe_epegRNA_linkers.add_argument("-ko", '--ckpt_dir', type=str, help='Checkpoint directory path (Default: ../epegRNAs/ckpt)', default='../epegRNAs/ckpt')
    parser_pe_epegRNA_linkers.add_argument("-kf", '--ckpt_file', help='Checkpoint file name (Default: YYMMDD_HHMMSS_epegRNA_linkers.csv)', default=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_epegRNA_linkers.csv')
    parser_pe_epegRNA_linkers.add_argument("-cp", '--ckpt_pt', type=str, default='', help='Previous checkpoint full path (Example: ../epegRNAs/ckpt/YYMMDD_HHMMSS_epegRNA_linkers.csv)')
    parser_pe_epegRNA_linkers.add_argument("-o", "--out_dir", type=str, help="Output directory (Default: ../epegRNAs)", default='../epegRNAs')
    parser_pe_epegRNA_linkers.add_argument("-f", "--out_file", type=str, help="Name of the output file (Default: epegRNAs.csv)", default='epegRNAs.csv')
    parser_pe_epegRNA_linkers.add_argument("-l", "--literal_eval", action='store_true', dest='literal_eval', help="Convert string representations", default=False)

    # merge():
    parser_pe_merge.add_argument("-e", "--epegRNAs", type=str, help="Directory or file with epegRNAs", required=True)
    parser_pe_merge.add_argument("-n", "--ngRNAs", type=str, help="Directory or file with ngRNAs", required=True)
    
    parser_pe_merge.add_argument("-g", "--ngRNAs_groups", type=str, dest='ngRNAs_groups_max', help="Maximum # of ngRNAs per epegRNA (Default: 3)", default=3)
    parser_pe_merge.add_argument("-es", "--epegRNA_suffix", type=str, help="Suffix for epegRNAs columns (Default: _epegRNA)", default='_epegRNA')
    parser_pe_merge.add_argument("-ns", "--ngRNA_suffix", type=str, help="Suffix for ngRNAs columns (Default: _ngRNA)", default='_ngRNA')
    parser_pe_merge.add_argument("-f", "--out_file", type=str, dest='file', help="Output file path (Default: ../epeg_ngRNAs/epeg_ngRNAs.csv)", default='../epeg_ngRNAs/epeg_ngRNAs.csv')
    parser_pe_merge.add_argument("-l", "--literal_eval", action='store_true', dest='literal_eval', help="Convert string representations", default=False)

    # sensor_designer() [sensor]:
    parser_pe_sensor_designer.add_argument("-i", "--pegRNAs", type=str, help="Path to pegRNAs file", required=True)
    
    parser_pe_sensor_designer.add_argument("-sl", "--sensor_length", type=int, default=60, help="Total length of the sensor in bp (Default: 60)")
    parser_pe_sensor_designer.add_argument("-bs", "--before_spacer", type=int, default=5, help="Amount of nucleotide context to put before the protospacer in the sensor (Default = 5)")
    parser_pe_sensor_designer.add_argument("-so", "--sensor_orientation", type=str, default='revcom', help="Orientation of the sensor relative to the protospacer (Options: 'revcom' [Default b/c minimize recombination] or ’forward’")
    parser_pe_sensor_designer.add_argument("-o", "--out_dir", type=str, help="Output directory (Default: ../pegRNAs_tester)", default='../sensor_designer')
    parser_pe_sensor_designer.add_argument("-f", "--out_file", type=str, help="Name of the output file (Default: pegRNAs.csv)", default='pegRNAs.csv')
    parser_pe_sensor_designer.add_argument("-l", "--literal_eval", action='store_true', dest='literal_eval', help="Convert string representations", default=False)

    # pegRNA_outcome() [outcome]:
    parser_pe_pegRNA_outcome.add_argument("-i", "--pegRNAs", type=str, help="Path to pegRNAs file", required=True)

    parser_pe_pegRNA_outcome.add_argument("-in", "--in_file", type=str, help="Path to PrimeDesign input file (required columns: target_name, target_sequence, index). Verify all expected edits are present in pegRNA library (for saturation mutagenesis only)")
    parser_pe_pegRNA_outcome.add_argument("-o", "--out_dir", type=str, help="Output directory (Default: ../pegRNA_outcome)", default='../pegRNA_outcome')
    parser_pe_pegRNA_outcome.add_argument("-f", "--out_file", type=str, help="Name of the output file (Default: pegRNAs.csv)", default='pegRNAs.csv')
    parser_pe_pegRNA_outcome.add_argument("-d", "--detailed", action='store_true', help="Return detailed geometry checks", default=False)
    parser_pe_pegRNA_outcome.add_argument("-l", "--literal_eval", action='store_true', dest='literal_eval', help="Convert string representations", default=False)

    # pegRNA_signature() [signature]:
    parser_pe_pegRNA_signature.add_argument("-i", "--pegRNAs", type=str, help="Path to pegRNAs file", required=True)

    parser_pe_pegRNA_signature.add_argument("-C", "--config_key", type=str, help="Config file key (FWD primer_REV primer) with 'motif5' (flank5) & 'motif3' (flank3)", default=argparse.SUPPRESS)
    parser_pe_pegRNA_signature.add_argument("-f5", "--flank5", type=str, dest='flank5_sequence', help=f"Flank 5' sequence", default=argparse.SUPPRESS)
    parser_pe_pegRNA_signature.add_argument("-f3", "--flank3", type=str, dest='flank3_sequence', help=f"Flank 3' sequence", default=argparse.SUPPRESS)
    parser_pe_pegRNA_signature.add_argument("-f5l", "--flank5_length", type=int, help="Length of flank5 sequence to include in alignment if provided (Default: 0)", default=0)
    parser_pe_pegRNA_signature.add_argument("-f3l", "--flank3_length", type=int, help="Length of flank3 sequence to include in alignment if provided (Default: 0)", default=0)
    parser_pe_pegRNA_signature.add_argument("-rs", "--reference_sequence", type=str, help="Column name for reference sequences (Default: 'Reference_sequence')", default='Reference_sequence')
    parser_pe_pegRNA_signature.add_argument("-es", "--edit_sequence", type=str, help="Column name for edit sequences (Default: 'Edit_sequence')", default='Edit_sequence')
    parser_pe_pegRNA_signature.add_argument("-sp", "--spacer_sequence", type=str, help="Column name for pegRNA spacer sequences used for 'Signature_nick_index' (Default: 'Spacer_sequence')", default='Spacer_sequence')
    parser_pe_pegRNA_signature.add_argument("-nsp", "--ngRNA_spacer_sequence", type=str, help="Column name for ngRNA spacer sequences in the same row as the pegRNA used for 'Signature_ngRNA_nick_index'; probably 'ngRNA_Spacer_sequence' (Default: None)", default=None)
    parser_pe_pegRNA_signature.add_argument("-o", "--out_dir", type=str, help="Output directory (Default: ../pegRNA_signature)", default='../pegRNA_signature')
    parser_pe_pegRNA_signature.add_argument("-f", "--out_file", type=str, help="Name of the output file (Default: pegRNAs.csv)", default='pegRNAs.csv')
    parser_pe_pegRNA_signature.add_argument("-l", "--literal_eval", action='store_true', dest='literal_eval', help="Convert string representations", default=False)

    parser_pe_pegRNA_signature.add_argument("-ms", "--match_score", type=float, help="Match score for pairwise alignment", default=argparse.SUPPRESS)
    parser_pe_pegRNA_signature.add_argument("-mms", "--mismatch_score", type=float, help="Mismatch score for pairwise alignment", default=argparse.SUPPRESS)
    parser_pe_pegRNA_signature.add_argument("-ogs", "--open_gap_score", type=float, help="Open gap score for pairwise alignment", default=argparse.SUPPRESS)
    parser_pe_pegRNA_signature.add_argument("-egs", "--extend_gap_score", type=float, help="Extend gap score for pairwise alignment", default=argparse.SUPPRESS)

    # epegRNA_fasta() [fasta]:
    parser_pe_epegRNA_fasta.add_argument("-i", "--df", type=str, help="Path to epegRNAs file", required=True)
    parser_pe_epegRNA_fasta.add_argument("-lv", "--linearized_vector", type=str, help="Linearized vector sequence such that final plasmid is linearized vector + insert (string or .fasta)", required=True)

    parser_pe_epegRNA_fasta.add_argument("-o", "--out_dir", type=str, help="Output directory for FASTA files (Default: ./fasta)", default='./fasta')
    parser_pe_epegRNA_fasta.add_argument("-I", "--id", type=str, help="epegRNA ID column name (Default: ID)", default='ID')
    parser_pe_epegRNA_fasta.add_argument("-dg", "--dont_tG", dest="tG", default=True, action="store_false", help="Don't add 5' G to spacer if needed")
    parser_pe_epegRNA_fasta.add_argument("-dme", "--dont_make_extension", dest="make_extension", default=True, action="store_false", help="Don't build extension from RTT, PBS, and linker")
    parser_pe_epegRNA_fasta.add_argument("-ng", "--ngRNA", default=False, action="store_true", help="ngRNA mode just includes spacer and scaffold (Default: False)")
    parser_pe_epegRNA_fasta.add_argument("-es", "--spacer", type=str, help="epegRNA spacer column name (Default: Spacer_sequence)", default='Spacer_sequence')
    parser_pe_epegRNA_fasta.add_argument("-esc", "--scaffold", type=str, default="Scaffold_sequence", help="epegRNA scaffold column")
    parser_pe_epegRNA_fasta.add_argument("-ee", "--extension", type=str, default="Extension_sequence", help="epegRNA extension column")
    parser_pe_epegRNA_fasta.add_argument("-er", "--RTT", type=str, default="RTT_sequence", help="epegRNA RTT column name")
    parser_pe_epegRNA_fasta.add_argument("-ep", "--PBS", type=str, default="PBS_sequence", help="epegRNA PBS column name")
    parser_pe_epegRNA_fasta.add_argument("-el", "--linker", type=str, default="Linker_sequence", help="epegRNA Linker column name")
    parser_pe_epegRNA_fasta.add_argument("-l", "--literal_eval", action='store_true', dest='literal_eval', help="Convert string representations", default=False)

    # Set defaults
    parser_pe_prime_designer.set_defaults(func=pe.prime_designer)
    parser_pe_pilot_screen.set_defaults(func=pe.pilot_screen)
    parser_pe_epegRNA_linkers.set_defaults(func=pe.epegRNA_linkers)
    parser_pe_merge.set_defaults(func=pe.merge)
    parser_pe_sensor_designer.set_defaults(func=pe.sensor_designer)
    parser_pe_pegRNA_outcome.set_defaults(func=pe.pegRNA_outcome)
    parser_pe_pegRNA_signature.set_defaults(func=pe.pegRNA_signature)
    parser_pe_epegRNA_fasta.set_defaults(func=pe.epegRNA_fasta)

    '''
    edms.bio.dms:
    - dms_designer() [designer]: Execute PrimeDesign saturation mutagenesis (EDMS version)
    - merge(): combine one or more DMSDesign outputs into one edit-sequence library
    - dms_signature() [signature]: create signatures for DMS outcomes using alignments
    '''
    parser_dms = subparsers.add_parser("dms", help="Deep Mutation Scanning", formatter_class=formatter_class)
    subparsers_dms = parser_dms.add_subparsers()

    parser_dms_dms_designer = subparsers_dms.add_parser("designer", help="Execute PrimeDesign saturation mutagenesis (EDMS version)", description="Execute PrimeDesign saturation mutagenesis (EDMS version)", formatter_class=formatter_class)
    parser_dms_merge = subparsers_dms.add_parser("merge", help="Combine one or more DMSDesign outputs into one edit-sequence library", description="Combine one or more DMSDesign outputs into one edit-sequence library", formatter_class=formatter_class)
    parser_dms_dms_signature = subparsers_dms.add_parser("signature", help="Create signatures for DMS outcomes using alignments", description="Create signatures for DMS outcomes using alignments", formatter_class=formatter_class)
    
    # dms_designer() [designer]:
    parser_dms_dms_designer.add_argument("-i", "--in_file", type=str, dest='in_file', help="[Required (Option 1)] Input file (.csv or .txt) with sequences for DMSDesign. Format: target_name,target_sequence,index (Required). See examples below...")
    parser_dms_dms_designer.add_argument("-n", "--name", type=str, dest='target_name',help="[Required (Option 2)] Name of the target")
    parser_dms_dms_designer.add_argument("-f5", "--flank5", type=str, dest='flank5_sequence', help="[Required (Option 2)] 5' flank sequence (in-frame, length divisible by 3)")
    parser_dms_dms_designer.add_argument("-t", "--target", type=str, dest='target_sequence', help="[Required (Option 2)] Target sequence (in-frame, length divisible by 3)")
    parser_dms_dms_designer.add_argument("-f3", "--flank3", type=str, dest='flank3_sequence', help="[Required (Option 2)] 3' flank sequence (in-frame, length divisible by 3)")
    parser_dms_dms_designer.add_argument("-x", "--index", type=int, default=1, help="[Required (Option 2)] Index of 1st amino acid or base in target sequence (Default: 1)")
    parser_dms_dms_designer.add_argument("-s", "--silent_mutation", type=int, help="Number of silent codon changes to add (Default: 0)", default=0)
    parser_dms_dms_designer.add_argument("-smode", "--silent_mutation_mode", type=str, help="Silent mutation placement mode; close, upstream, downstream, distribute, or barcode (Default: barcode)", default='barcode')
    parser_dms_dms_designer.add_argument("-sm", "--saturation_mutagenesis", type=str, choices=['aa', 'aa_subs', 'aa_ins', 'aa_dels', 'aa_silent', 'base'], help="Saturation mutagenesis design with prime editing. The 'aa' option makes all amino acid substitutions ('aa_subs'), +1 amino acid insertions ('aa_ins'), and -1 amino acid deletions ('aa_dels'). The 'aa_silent' option makes all possible silent codon changes. The 'base' option makes DNA base changes.", default=None)
    parser_dms_dms_designer.add_argument("-e", "--enzymes", type=str, nargs="+", help="list of type IIS RE enzymes (i.e., Esp3I, BsaI, BspMI) to check for in pegRNAs and ngRNAs (Default: ['Esp3I'])", default=['Esp3I'])
    parser_dms_dms_designer.add_argument("-dr", "--dont_replace", action='store_false',dest='replace', help="Do not replace or remove DMS oligos with RE enzyme sites", default=True)
    parser_dms_dms_designer.add_argument("-o", "--out_dir", type=str, help="Name of output directory for DMSDesign (Default: ./DMSDesign/DATETIMESTAMP_DMSDesign)", default='./DMSDesign/DATETIMESTAMP_DMSDesign')
    parser_dms_dms_designer.add_argument("-sd", '--save_dir', type=str, help='Directory to save final annotated DMSDesign output (Default: ./dms)', default='./dms')
    parser_dms_dms_designer.add_argument("-sf", '--save_file', type=str, help='filename for final annotated DMSDesign output (if None, generated from target_name or in_file)', default=argparse.SUPPRESS)

    # [here] Help message for edms pe prime_designer because input file format can't be captured as block text by Myformatter(RichHelpFormatter):
    if any(["edms" in argv for argv in sys.argv]) and "dms" in sys.argv and "designer" in sys.argv and ("--help" in sys.argv or "-h" in sys.argv):
        parser_dms_dms_designer.print_help()
        rprint("""[red]
Examples:[/red]
  [cyan]--file[/cyan] [dark_magenta]IN_FILE[/dark_magenta]
  [blue]Input file (.csv or .txt) with sequences for PrimeDesign.
  Format: target_name,target_sequence,index

  *** Example saturation_mutagenesis.CSV file *** ---------------------------------------
  |											|
  |	target,ATGTGC(TGTGATGGTATGCCGGCGTAGTAA)TCGTAG,1		                        |
  |											|
  ---------------------------------------------------------------------------------------

  *** Example saturation_mutagenesis.TXT file *** ---------------------------------------
  |											|
  |	target	ATGTGC(TGTGATGGTATGCCGGCGTAGTAA)TCGTAG   1                              |
  |											|
  ---------------------------------------------------------------------------------------

  *** Example not_saturation_mutagenesis.CSV file *** -----------------------------------
  |											|
  |	target_01_substitution,ATGTGCTGTGATGGTAT(G/A)CCGGCGTAGTAATCGTAGC,1		|
  |	target_01_insertion,ATGTGCTGTGATGGTATG(+ATCTCGATGA)CCGGCGTAGTAATCGTAGC,1	|
  |	target_01_deletion,ATGTGCTGTGATGG(-TATGCCG)GCGTAGTAATCGTAGC,1			|
  |											|
  ---------------------------------------------------------------------------------------

  *** Example not_saturation_mutagenesis.TXT file *** -----------------------------------
  |											|
  |	target_01_substitution	ATGTGCTGTGATGGTAT(G/A)CCGGCGTAGTAATCGTAGC   1           |
  |	target_01_insertion	ATGTGCTGTGATGGTATG(+ATCTCGATGA)CCGGCGTAGTAATCGTAGC  1   |
  |	target_01_deletion	ATGTGCTGTGATGG(-TATGCCG)GCGTAGTAATCGTAGC    1           |
  |											|
  ---------------------------------------------------------------------------------------

  *** Formatting different DNA edits *** ------------------------------------------------
  |											|
  |	Substitution edit:	Format: (reference/edit)	Example:(G/A)		|
  |	Insertion edit:		Format: (+insertion)		Example:(+ATCG)		|
  |	Deletion edit:		Format: (-deletion)		Example:(-ATCG)		|
  |											|
  ---------------------------------------------------------------------------------------

  *** Combination edit example *** ------------------------------------------------------
  |											|
  |	Reference:			ATGCTGTGAT G TCGTGATG    A			|
  |	Edit:				A--CTGTGAT C TCGTGATGatcgA			|
  |	Sequence format:	A(-TG)CTGTGAT(G/C)TCGTGATG(+atcg)A			|
  |											|
  ---------------------------------------------------------------------------------------[/blue]""")
        sys.exit()

    # merge():
    parser_dms_merge.add_argument("-d", "--dms_designs", type=str, help="Directory or file with DMS designs", required=True)
    
    parser_dms_merge.add_argument("-f", "--out_file", type=str, dest='file', help="Output file path (Default: ../DMSDesign_combined/DMSDesign_combined.csv)", default='../DMSDesign_combined/DMSDesign_combined.csv')
    parser_dms_merge.add_argument("-l", "--literal_eval", action='store_true', dest='literal_eval', help="Convert string representations", default=False)

    # dms_signature() [signature]:
    parser_dms_dms_signature.add_argument("-i", "--pegRNAs", type=str, help="Path to pegRNAs file", required=True)

    parser_dms_dms_signature.add_argument("-C", "--config_key", type=str, help="Config file key (FWD primer_REV primer) with 'motif5' (flank5) & 'motif3' (flank3)", default=argparse.SUPPRESS)
    parser_dms_dms_signature.add_argument("-f5", "--flank5", type=str, dest='flank5_sequence', help=f"Flank 5' sequence", default=argparse.SUPPRESS)
    parser_dms_dms_signature.add_argument("-f3", "--flank3", type=str, dest='flank3_sequence', help=f"Flank 3' sequence", default=argparse.SUPPRESS)
    parser_dms_dms_signature.add_argument("-f5l", "--flank5_length", type=int, help="Length of flank5 sequence to include in alignment if provided (Default: 0)", default=0)
    parser_dms_dms_signature.add_argument("-f3l", "--flank3_length", type=int, help="Length of flank3 sequence to include in alignment if provided (Default: 0)", default=0)
    parser_dms_dms_signature.add_argument("-rs", "--reference_sequence", type=str, help="Column name for reference sequences (Default: 'Reference_sequence')", default='Reference_sequence')
    parser_dms_dms_signature.add_argument("-es", "--edit_sequence", type=str, help="Column name for edit sequences (Default: 'Edit_sequence_with_silent_mutations')", default='Edit_sequence_with_silent_mutations')
    parser_dms_dms_signature.add_argument("-o", "--out_dir", type=str, help="Output directory (Default: ../pegRNA_signature)", default='../pegRNA_signature')
    parser_dms_dms_signature.add_argument("-f", "--out_file", type=str, help="Name of the output file (Default: pegRNAs.csv)", default='pegRNAs.csv')
    parser_dms_dms_signature.add_argument("-l", "--literal_eval", action='store_true', dest='literal_eval', help="Convert string representations", default=False)

    parser_dms_dms_signature.add_argument("-ms", "--match_score", type=float, help="Match score for pairwise alignment", default=argparse.SUPPRESS)
    parser_dms_dms_signature.add_argument("-mms", "--mismatch_score", type=float, help="Mismatch score for pairwise alignment", default=argparse.SUPPRESS)
    parser_dms_dms_signature.add_argument("-ogs", "--open_gap_score", type=float, help="Open gap score for pairwise alignment", default=argparse.SUPPRESS)
    parser_dms_dms_signature.add_argument("-egs", "--extend_gap_score", type=float, help="Extend gap score for pairwise alignment", default=argparse.SUPPRESS)

    # Set defaults
    parser_dms_dms_designer.set_defaults(func=dms.dms_designer)
    parser_dms_merge.set_defaults(func=dms.merge)
    parser_dms_dms_signature.set_defaults(func=dms.dms_signature)

    '''
    edms.bio.plate:
    - parse_csv_to_tidy() [parse]: parse a CSV that contains one or more plate blocks into tidy format
    - make_plate() [make]: make a plate DataFrame from a CSV file path or existing DataFrame.
    '''
    parser_plate = subparsers.add_parser("plate", help="Plates for biological experiments", formatter_class=formatter_class)
    subparsers_plate = parser_plate.add_subparsers()

    parser_plate_parse_csv_to_tidy = subparsers_plate.add_parser("parse", help="Parse a CSV that contains one or more plate blocks into tidy format", description="Parse a CSV that contains one or more plate blocks into tidy format", formatter_class=formatter_class)
    parser_plate_make = subparsers_plate.add_parser("make", help="Make a plate DataFrame from a CSV file path or existing DataFrame", description="Make a plate DataFrame from a CSV file path or existing DataFrame", formatter_class=formatter_class)

    # parse_csv_to_tidy():
    parser_plate_parse_csv_to_tidy.add_argument("-i","--csv_pt", type=str, help="Path to input CSV file", required=True)

    parser_plate_parse_csv_to_tidy.add_argument("-f","--file", type=str, help="Output file path", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_make_plate.csv')
    parser_plate_parse_csv_to_tidy.add_argument("-p","--default_plate_name", type=str, help="Default plate name formatting (Default: '{well}-well {index}')", default=argparse.SUPPRESS)
    
    # make_plate():
    parser_plate_make.add_argument("-i","--df", type=str, help="Path to input CSV file (tidy format; e.g., output from edms plate parse)", required=True)
    parser_plate_make.add_argument("-v","--values", type=str, nargs="+", help="Column name(s) in df to use as values in the plate. If multple, values in columns will be joined with '_'.", required=True)

    parser_plate_make.add_argument("-I","--index", type=str, nargs="+", help="Columns to use as index (default: 'plate' 'row').", default=['plate', 'row'])
    parser_plate_make.add_argument("-c","--columns", type=str, help=" Column to use as columns (default: 'col').", default='col')
    parser_plate_make.add_argument("-f","--file", type=str, help="Output file path", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_make_plate.csv')

    # Set defaults
    parser_plate_parse_csv_to_tidy.set_defaults(func=pt.parse_csv_to_tidy)
    parser_plate_make.set_defaults(func=pt.make)

    '''
    edms.bio.pwes:
    - clustering: Compute 3D PWES clustering analysis
    - hist: Generates a histogram of the number edits for each cluster.
    - cat: creates categorical graphs for PWES 3D clustering results
    - torn: generates tornado plots for visualizing PWES clusters
    '''
    parser_pwes = subparsers.add_parser("pwes", help="Proximity-Weighted Enrichment Score (PWES) clustering", formatter_class=formatter_class)
    subparsers_pwes = parser_pwes.add_subparsers()

    parser_pwes_clustering = subparsers_pwes.add_parser("clustering", help="Compute 3D PWES clustering analysis", description="Compute 3D PWES clustering analysis", formatter_class=formatter_class)
    parser_pwes_hist = subparsers_pwes.add_parser("hist", help="Generate a histogram of the number edits for each cluster", description="Generate a histogram of the number edits for each cluster", formatter_class=formatter_class)
    parser_pwes_cat = subparsers_pwes.add_parser("cat", help="Create categorical graphs for PWES 3D clustering results", description="Create categorical graphs for PWES 3D clustering results", formatter_class=formatter_class)   
    parser_pwes_torn = subparsers_pwes.add_parser("torn", help="Generate tornado plots for visualizing PWES clusters", description="Generate tornado plots for visualizing PWES clusters", formatter_class=formatter_class)
    parser_pwes_heatmap = subparsers_pwes.add_parser("heatmap", help="Generate heatmap for PWES clustering results", description="Generate heatmap for PWES clustering results", formatter_class=formatter_class)
    parser_pwes_heatmap_cbar = subparsers_pwes.add_parser("heatmap_cbar", help="Generate heatmap colorbar for PWES clustering results", description="Generate heatmap colorbar for PWES clustering results", formatter_class=formatter_class)
    parser_pwes_clustermap = subparsers_pwes.add_parser("clustermap", help="Generate clustermap for PWES clustering results", description="Generate clustermap for PWES clustering results", formatter_class=formatter_class)

    # clustering():
    parser_pwes_clustering.add_argument("-p", "--pdb_file", type=str, help="PDB id or path to PDB file for structureural information. If PDB id is given, will attempt to retrieve from config or RCSB PDB.", required=True)
    parser_pwes_clustering.add_argument("-i", "--df", type=str, help="Path to input file with edit scores and AA positions.")
    parser_pwes_clustering.add_argument("-x", "--x_col", type=str, help="Column name in input file with AA positions (Default: 'AA Number')", default='AA Number')
    parser_pwes_clustering.add_argument("-sc", "--scores_col", type=str, help="Column name in input file with edit scores (Default: 'log2(FC)')", default='log2(FC)')
    parser_pwes_clustering.add_argument("-id", "--id_col", type=str, help="Column name in input file with unique IDs for epegRNAs (if not using index)", default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-I", "--iter_cols", type=str, nargs="+", help="If provided, run clustering separately for each value (or combination of values) in df[iter_cols]. Outputs are saved under: out_dir/<iter_cols>=<value>/  (or multi-col combo folder). The structure-derived distance matrices are computed once and reused.", default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-gc", "--gene_col", type=str, help="Column name in input file with gene names (if multiple subunits)", default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-gm", "--gene_map", type=json.loads, help='Dict mapping gene names to chain IDs in PDB file (if multiple subunits; e.g., {"FOXA1": "O"})', default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-t", "--tanh_a", type=float, help="Parameter for tanh transformation of scores (Default: 1.0)", default=1.0)
    parser_pwes_clustering.add_argument("-gs", "--gauss_std", type=float, help="Standard deviation for Gaussian distance factor (Default: 16.0)", default=16)
    parser_pwes_clustering.add_argument("-d", "--dend_t", type=float, help="Threshold for cutting dendrogram in clustering (Default: 10.0)", default=10)
    parser_pwes_clustering.add_argument("-a", "--aa_int", type=str, help="Tuple of (aa_min, aa_max) defining the aas to calculate pdists. The default is None, which takes the min/max of df_centroids", default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-po", "--pos_only", action='store_true', help="If True, only use positive scores for clustering (Default: False)", default=False) 
    parser_pwes_clustering.add_argument("-o", "--out_dir", type=str, help="Directory for output files (Default: ../out)", default='../out')
    parser_pwes_clustering.add_argument("-f", "--out_prefix", type=str, help="Prefix for output files (Default: timestamp)", default=f'{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}')
    parser_pwes_clustering.add_argument("-hk","--hist_kwargs", type=json.loads, help='Dict of keyword arguments to pass to hist() for histogram generation (e.g., {"y_axis": "Count"})', default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-ck", "--cat_kwargs", type=json.loads, help='Dict of keyword arguments to pass to cat() for categorical plot generation (e.g., {"line": 10})', default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-tk", "--torn_kwargs", type=json.loads, help='Dict of keyword arguments to pass to torn() for tornado plot generation (e.g., {"display_legend": False})', default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-hmk", "--heatmap_kwargs", type=json.loads, help='Dict of keyword arguments to pass to heatmap() for heatmap generation (e.g., {"mask_on": True})', default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-cbk", "--heatmap_cbar_kwargs", type=json.loads, help='Dict of keyword arguments to pass to heatmap_cbar() for heatmap colorbar generation (e.g., {"orientation": "vertical"})', default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-cmk", "--clustermap_kwargs", type=json.loads, help='Dict of keyword arguments to pass to clustermap() for clustermap generation (e.g., {"color_list": ["blue", "red", ...]})', default=argparse.SUPPRESS)
    parser_pwes_clustering.add_argument("-np", "--no_pymol", action='store_false', dest='pymol', help="Do not include PyMOL script generation", default=True)
    parser_pwes_clustering.add_argument("-s", "--show", action='store_true', help="Show plots", default=False)

    # hist():
    parser_pwes_hist.add_argument("-i", "--df_clus", type=str, help="Path to input file with clustering results (must have cluster_col column for cluster labels)", required=True)
    
    parser_pwes_hist.add_argument("-c", "--cluster_col", type=str, help="Column name in input file with cluster labels (Default: 'cl_new')", default='cl_new')
    add_common_plot_cat_args(parser_pwes_hist, pwes_parsers=True)

    # cat():
    parser_pwes_cat.add_argument("-i", "--df_clus", type=str, help="Path to input file with clustering results (must have cluster_col column for cluster labels and scores_col column for scores)", required=True)
    
    parser_pwes_cat.add_argument("-c", "--cluster_col", type=str, help="Column name in input file with cluster labels (Default: 'cl_new')", default='cl_new')
    parser_pwes_cat.add_argument("-ss", "--scores_col", type=str, help="Column name in input file with sgRNA scores (Default: 'log2(FC)')", default='log2(FC)')
    add_common_plot_cat_args(parser_pwes_cat, pwes_parsers=True)

    # torn():
    parser_pwes_torn.add_argument("-df", "--df", type=str, help="Path to input file with preclustering results (must have scores_col column for scores)", required=True)
    parser_pwes_torn.add_argument("-i", "--df_clus", type=str, help="Path to input file with clustering results (must have cluster_col column for cluster labels and scores_col column for scores)", required=True)
    
    parser_pwes_torn.add_argument("-c", "--cluster_col", type=str, help="Column name in input file with cluster labels (Default: 'cl_new')", default='cl_new')
    parser_pwes_torn.add_argument("-ss", "--scores_col", type=str, help="Column name in input file with edit scores (Default: 'log2(FC)')", default='log2(FC)')
    parser_pwes_torn.add_argument("-to", "--together", dest="individual", action="store_true", help="Show all clusters together on one plot (otherwise, show clusters on individual plots)", default=False)
    add_common_plot_scat_args(parser_pwes_torn, pwes_torn_parser=True)

    # heatmap():
    parser_pwes_heatmap.add_argument("-i", "--df_scaled", type=str, help="Path to input file with scaled PWES matrix (must be in square format with row and column labels)", required=True)
    
    parser_pwes_heatmap.add_argument("-m", "--mask_on", action="store_true", help="Whether to mask the lower triangle of the heatmap (Default: False)", default=False)
    parser_pwes_heatmap.add_argument("-b", "--blackout", type=str, nargs="+", help="List of prefixes for rows/columns to blackout (e.g., 'X' for non-protein residues) (Default: None)", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-f", "--file", type=str, help="Path to save heatmap (Default: ./out/timestamp_heatmap.all => .png, .pdf, & .svg)", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_heatmap.all')
    parser_pwes_heatmap.add_argument("-fs", "--figsize", type=parse_tuple_float, help="Figure size per subplot as x,y", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-c", "--color", type=str, help="Face color for heatmap rectangles", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-ec", "--edgecol", type=str, help="Edge color for heatmap cells", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-l", "--lw", type=float, help="Line width for heatmap cell borders", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-a", "--alpha", type=float, help="Transparency of blackout rectangles", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-ct", "--center", type=float, help="Value at which to center the colormap", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-cm", "--cmap", type=str, help="Colormap to use for heatmap", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-ns", "--not_sq", dest="sq", action="store_true", help="Don't make heatmap cells square", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-vn", "--vmin", type=float, help="Minimum value for colormap", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-vx", "--vmax", type=float, help="Maximum value for colormap", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-cb", "--cbar", action="store_true", help="Display colorbar", default=False)
    parser_pwes_heatmap.add_argument("-sc", "--spine_color", type=str, help="Color of plot spines", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-sv", "--spine_invisible", dest="spine_visible", action="store_false", help="Don't display plot spines", default=True)
    parser_pwes_heatmap.add_argument("-ws", "--spine_wspace", type=float, help="Width space for subplot grid", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-hs", "--spine_hspace", type=float, help="Height space for subplot grid", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-r", "--dont_rasterize", dest="rasterize", action="store_false", help="Rasterize heatmap for smaller file size", default=True)
    parser_pwes_heatmap.add_argument("-d", "--dpi", type=int, help="Figure dpi", default=argparse.SUPPRESS)
    parser_pwes_heatmap.add_argument("-s", "--show", action="store_true", help="Whether to display the plot (Default: False)", default=False)
    
    # heatmap_cbar():
    parser_pwes_heatmap_cbar.add_argument("-O", "--orientation", type=str, help="Orientation of the colorbar ('vertical' or 'horizontal')", default="vertical")
    parser_pwes_heatmap_cbar.add_argument("-f", "--file", type=str, help="Path to save heatmap colorbar (Default: ./out/timestamp_heatmap_cbar.all => .png, .pdf, & .svg)", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_heatmap_cbar.all')
    parser_pwes_heatmap_cbar.add_argument("-fs", "--figsize", type=parse_tuple_float, help="Figure size as x,y (Default: (0.25, 2))", default=(0.25, 2))
    parser_pwes_heatmap_cbar.add_argument("-c", "--cmap", type=str, help="Colormap to use for heatmap colorbar (Default: 'RdBu_r')", default='RdBu_r')
    parser_pwes_heatmap_cbar.add_argument("-vn", "--vmin", type=float, help="Minimum value for heatmap colorbar (Default: -1)", default=-1)
    parser_pwes_heatmap_cbar.add_argument("-vx", "--vmax", type=float, help="Maximum value for heatmap colorbar (Default: 1)", default=1)
    parser_pwes_heatmap_cbar.add_argument("-l", "--lw", type=float, help="Line width for colorbar outline (Default: 0.5)", default=0.5)
    parser_pwes_heatmap_cbar.add_argument("-ts", "--tick_size", type=int, help="Font size for colorbar ticks (Default: 8)", default=8)
    parser_pwes_heatmap_cbar.add_argument("-tw", "--tick_width", type=float, help="Tick width for colorbar (Default: 0.5)", default=0.5)
    parser_pwes_heatmap_cbar.add_argument("-lf", "--label_font", type=str, help="Label font (Default: Arial)", default="Arial")
    parser_pwes_heatmap_cbar.add_argument("-ls", "--label_size", type=int, help="Label font size (Default: 6)", default=6)
    parser_pwes_heatmap_cbar.add_argument("-d", "--dpi", type=int, help="Figure dpi", default=argparse.SUPPRESS)
    parser_pwes_heatmap_cbar.add_argument("-s", "--show", action="store_true", help="Whether to display the plot (Default: False)", default=False)

    # clustermap():
    parser_pwes_clustermap.add_argument("-i", "--df_scaled", type=str, help="Path to input file with scaled PWES matrix (must be in square format with row and column labels)", required=True)
    parser_pwes_clustermap.add_argument("-l", "--link", type=str, help="Path to input file with linkage matrix for hierarchical clustering (e.g., output from clustering())", required=True)
    parser_pwes_clustermap.add_argument("-c", "--df_clusters", type=str, help="Path to input file with cluster assignments for rows (e.g., output from clustering())", required=True)
    
    parser_pwes_clustermap.add_argument("-cl", "--color_list", type=str, nargs="+", help="List of colors for clusters (e.g., 'blue', 'red', ...). If not provided, default colors will be used.", default=argparse.SUPPRESS)
    parser_pwes_clustermap.add_argument("-f", "--file", type=str, help="Path to save clustermap (Default: ./out/timestamp_clustermap.all => .png, .pdf, & .svg)", default=f'./out/{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}_clustermap.all')
    parser_pwes_clustermap.add_argument("-fs", "--figsize", type=parse_tuple_float, help="Figure size as x,y (Default: (4, 2.2))", default=(4, 2.2))
    parser_pwes_clustermap.add_argument("-ct", "--center", type=float, help="Value at which to center the colormap (Default: 0)", default=0)
    parser_pwes_clustermap.add_argument("-cm", "--cmap", type=str, help="Colormap to use for heatmap (Default: 'RdBu_r')", default='RdBu_r')
    parser_pwes_clustermap.add_argument("-vn", "--vmin", type=float, help="Minimum value for colormap (Default: -1)", default=-1)
    parser_pwes_clustermap.add_argument("-vx", "--vmax", type=float, help="Maximum value for colormap (Default: 1)", default=1)
    parser_pwes_clustermap.add_argument("-lc", "--line_color", type=str, help="Line color for cluster boundaries (Default: 'k')", default='k')
    parser_pwes_clustermap.add_argument("-ls", "--line_style", type=str, help="Line style for cluster boundaries (Default: '--')", default='--')
    parser_pwes_clustermap.add_argument("-lw", "--line_width", type=float, help="Line width for cluster boundaries (Default: 0.25)", default=0.25)
    parser_pwes_clustermap.add_argument("-sc", "--spine_color", type=str, help="Color of plot spines (Default: 'black')", default='black')
    parser_pwes_clustermap.add_argument("-sv", "--spine_invisible", dest="spine_visible", action="store_false", help="Don't display plot spines", default=True)
    parser_pwes_clustermap.add_argument("-r", "--dont_rasterize", dest="rasterize", action="store_false", help="Rasterize heatmap for smaller file size (Default: True)", default=True)
    parser_pwes_clustermap.add_argument("-d", "--dpi", type=int, help="Figure dpi", default=argparse.SUPPRESS)
    parser_pwes_clustermap.add_argument("-s", "--show", action="store_true", help="Whether to display the plot (Default: True)", default=True)

    # Set defaults
    parser_pwes_clustering.set_defaults(func=pwes.clustering)
    parser_pwes_hist.set_defaults(func=pwes.hist)
    parser_pwes_cat.set_defaults(func=pwes.cat)
    parser_pwes_torn.set_defaults(func=pwes.torn)
    parser_pwes_heatmap.set_defaults(func=pwes.heatmap)
    parser_pwes_heatmap_cbar.set_defaults(func=pwes.heatmap_cbar)
    parser_pwes_clustermap.set_defaults(func=pwes.clustermap)
    '''
    edms.bio.nanopore:
    - stage(): build a SAVEMONEY cluster_src/ before the run
    - run(): every scoring stage of the whole-plasmid nanopore QC, in order
    - qc(): per-plasmid read counts, insert comparison, verdict
    - cassette_qc(): the cassette scored element by element against background
    - artifacts(): is a flagged difference real, or consensus smoothing
    - empty_backbone(): consensuses that are backbone with no insert
    - rescue(): every design found in every pool's raw reads
    - master(): one row per well, every analysis joined
    - worklist(): one disposition per well
    - plots(): plate map, by-pool and cassette figures
    - report(): one self-contained HTML page
    '''
    parser_nanopore = subparsers.add_parser("nanopore", help="Whole-plasmid nanopore QC (SAVEMONEY)",
                                            description="Whole-plasmid nanopore QC of a cloned plasmid library (SAVEMONEY)",
                                            formatter_class=formatter_class)
    subparsers_nanopore = parser_nanopore.add_subparsers()

    # run(): every stage in order
    parser_nanopore_run = subparsers_nanopore.add_parser("run", help="Run every stage in order",
                                                         description="Run every stage of the nanopore plasmid QC in order",
                                                         formatter_class=formatter_class)
    parser_nanopore_run.add_argument("-c", "--config", type=str, required=True,
                                     help="Run configuration (.json): paths, cassette layout, plate map, thresholds and report")
    parser_nanopore_run.add_argument("-s", "--stages", type=str, nargs="+", default=argparse.SUPPRESS,
                                     help="Only these stages, in pipeline order (qc cassette artifacts empty rescue master worklist plots report)")
    parser_nanopore_run.set_defaults(func=nanopore.run)

    # one subcommand per stage, so a single step can be re-run on its own
    for _name, _fn, _help in (
        ("stage", nanopore.stage, "Build a SAVEMONEY cluster_src/ (fasta, fastq, samples.csv) before the run"),
        ("qc", nanopore.qc, "Per-plasmid read counts, insert comparison and verdict"),
        ("cassette", nanopore.cassette_qc, "Score the cassette element by element against background"),
        ("artifacts", nanopore.artifacts, "Is a flagged difference real, or consensus smoothing"),
        ("empty", nanopore.empty_backbone, "Flag consensuses that are backbone with no insert"),
        ("identify", nanopore.identify, "Name the design a wrong insert actually holds"),
        ("combine", nanopore.combine, "Pull several runs together into one answer per design"),
        ("rescue", nanopore.rescue, "Find every design in every pool's raw reads"),
        ("master", nanopore.master, "Join every analysis onto the plate map"),
        ("worklist", nanopore.worklist, "One bench disposition per well"),
        ("plots", nanopore.plots, "Plate map, by-pool and cassette figures (png + pdf + svg)"),
        ("report", nanopore.report, "One self-contained HTML page"),
    ):
        _p = subparsers_nanopore.add_parser(_name, help=_help, description=_help,
                                            formatter_class=formatter_class)
        _p.add_argument("-c", "--config", type=str, required=True,
                        help="Run configuration (.json)")
        _p.set_defaults(func=_stage(_fn))
