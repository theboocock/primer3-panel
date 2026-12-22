"""Sanger-genotyping primer pairs for a panel of edited sites.

Templates and target windows in, candidate primer pairs out. Only the thermodynamics
happen here: genomic coordinates, edit margins, specificity and pair selection belong
to the caller, which is where the genome is.

The default parameters below are tuned for one job -- Sanger genotyping of individually
reconstructed strains -- and are documented where they are set.
"""

from __future__ import annotations

import primer3

__all__ = ["GLOBAL", "COLS", "design"]

__version__ = "0.1.0"

# Sanger genotyping of individually reconstructed strains: 400-500 bp product so the
# edited base sits ~200 bp from either primer, well past the noisy first ~50 bases of
# a trace. GC_CLAMP=1 and MAX_POLY_X=4 are the usual guards against 3'-end slippage
# and homopolymer mispriming; the TM window is deliberately narrow (58-62) so a whole
# panel can run on one annealing temperature in one block.
GLOBAL = {
    'PRIMER_TASK': 'generic',
    'PRIMER_PICK_LEFT_PRIMER': 1,
    'PRIMER_PICK_RIGHT_PRIMER': 1,
    'PRIMER_PICK_INTERNAL_OLIGO': 0,
    'PRIMER_NUM_RETURN': 8,
    'PRIMER_PRODUCT_SIZE_RANGE': [[400, 500]],
    'PRIMER_OPT_SIZE': 20, 'PRIMER_MIN_SIZE': 18, 'PRIMER_MAX_SIZE': 25,
    'PRIMER_OPT_TM': 60.0, 'PRIMER_MIN_TM': 58.0, 'PRIMER_MAX_TM': 62.0,
    'PRIMER_PAIR_MAX_DIFF_TM': 2.0,
    'PRIMER_MIN_GC': 40.0, 'PRIMER_MAX_GC': 60.0,
    'PRIMER_GC_CLAMP': 1,
    'PRIMER_MAX_POLY_X': 4,
    'PRIMER_MAX_END_STABILITY': 9.0,
    'PRIMER_MAX_NS_ACCEPTED': 0,
    'PRIMER_SALT_MONOVALENT': 50.0,
    'PRIMER_DNA_CONC': 50.0,
}

COLS = ['amplicon_id', 'rank', 'left_seq', 'left_start', 'left_len', 'left_tm',
        'left_gc', 'left_hairpin_tm', 'left_self_end_th', 'right_seq',
        'right_start', 'right_len', 'right_tm', 'right_gc', 'right_hairpin_tm',
        'right_self_end_th', 'product_size', 'pair_penalty', 'pair_compl_end_th',
        'n_returned', 'left_explain', 'right_explain', 'pair_explain']


def design(amplicon_id: str, template: str, target_start: int, target_len: int,
           global_args: dict | None = None) -> list[list[str]]:
    """Candidate pairs for one amplicon, as rows matching ``COLS``.

    ``target_start`` is 0-based into ``template``. Every value is returned as a string,
    already formatted, so a caller can write the rows out without knowing which columns
    are floats and to how many places.

    An amplicon with no acceptable pair still gets one row, carrying primer3's own
    explanation of why. Returning nothing would hide a failed amplicon.
    """
    res = primer3.bindings.design_primers(
        seq_args={'SEQUENCE_ID': amplicon_id,
                  'SEQUENCE_TEMPLATE': template,
                  'SEQUENCE_TARGET': [int(target_start), int(target_len)]},
        global_args=GLOBAL if global_args is None else global_args)

    n = int(res.get('PRIMER_PAIR_NUM_RETURNED', 0) or 0)
    if n == 0:
        return [[amplicon_id, '0'] + [''] * 16 + ['0',
                str(res.get('PRIMER_LEFT_EXPLAIN', '')),
                str(res.get('PRIMER_RIGHT_EXPLAIN', '')),
                str(res.get('PRIMER_PAIR_EXPLAIN', ''))]]

    rows = []
    for i in range(n):
        lp, rp = res[f'PRIMER_LEFT_{i}'], res[f'PRIMER_RIGHT_{i}']
        rows.append([
            amplicon_id, str(i + 1),
            res[f'PRIMER_LEFT_{i}_SEQUENCE'], str(lp[0]), str(lp[1]),
            f"{res[f'PRIMER_LEFT_{i}_TM']:.2f}",
            f"{res[f'PRIMER_LEFT_{i}_GC_PERCENT']:.1f}",
            f"{res[f'PRIMER_LEFT_{i}_HAIRPIN_TH']:.2f}",
            f"{res[f'PRIMER_LEFT_{i}_SELF_END_TH']:.2f}",
            res[f'PRIMER_RIGHT_{i}_SEQUENCE'], str(rp[0]), str(rp[1]),
            f"{res[f'PRIMER_RIGHT_{i}_TM']:.2f}",
            f"{res[f'PRIMER_RIGHT_{i}_GC_PERCENT']:.1f}",
            f"{res[f'PRIMER_RIGHT_{i}_HAIRPIN_TH']:.2f}",
            f"{res[f'PRIMER_RIGHT_{i}_SELF_END_TH']:.2f}",
            str(res[f'PRIMER_PAIR_{i}_PRODUCT_SIZE']),
            f"{res[f'PRIMER_PAIR_{i}_PENALTY']:.4f}",
            f"{res[f'PRIMER_PAIR_{i}_COMPL_END_TH']:.2f}",
            str(n), '', '', ''])
    return rows
