#!/usr/bin/env python3
"""Standalone test for enzyme_selector.py — bypasses codon optimizer
so we can verify enzyme matching logic in isolation, with a realistic
insert + vector pair."""

import os
from Bio.Seq import Seq

output_file = os.path.join(os.path.dirname(__file__), 'test_enzyme_results.txt')

with open(output_file, 'w', encoding='utf-8') as f:
    try:
        f.write("Starting enzyme_selector test...\n")
        f.flush()

        from enzyme_selector import EnzymeSelector
        f.write("Imported EnzymeSelector\n")
        f.flush()

        selector = EnzymeSelector()

        # Insert: plain coding-ish sequence deliberately avoiding all
        # COMMON_CLONING_ENZYMES recognition sites (so it won't get cut
        # during digestion).
        insert_seq = Seq("ATGGCTGCTGCTGCTGCTGCTGCTGCTGCTTAA")

        # Vector: minimal mock MCS containing EcoRI (GAATTC) and BamHI
        # (GGATCC) sites, each appearing exactly once.
        vector_seq = Seq("TTTTGAATTCTTTTTTTTTTGGATCCTTTT")

        f.write(f"Insert ({len(insert_seq)} bp): {insert_seq}\n")
        f.write(f"Vector ({len(vector_seq)} bp): {vector_seq}\n\n")
        f.flush()

        # --- Diagnostics: run each helper method individually so we can
        # see exactly where things succeed or fail, not just the final
        # exception. ---

        insert_cuts = selector.find_cut_sites(insert_seq)
        f.write(f"Insert cut sites: {insert_cuts}\n")

        vector_cuts = selector.find_cut_sites(vector_seq)
        f.write(f"Vector cut sites: {vector_cuts}\n")

        insert_non_cutters = selector.find_non_cutters(insert_seq)
        f.write(f"Insert non-cutters: {insert_non_cutters}\n")

        vector_unique = selector.find_unique_cutters(vector_seq)
        f.write(f"Vector unique cutters: {vector_unique}\n\n")
        f.flush()

        compatible = selector.check_vector_compatibility(
            insert_seq, vector_seq, selector.enzyme_names
        )
        f.write(f"Compatible enzymes (non-cutter in insert + unique in vector): {compatible}\n\n")
        f.flush()

        pair = selector.recommend_enzyme_pair(insert_seq, vector_seq)

        f.write("SUCCESS - enzyme pair found\n")
        f.write(f"Result: {pair}\n")

    except Exception as e:
        import traceback
        f.write(f"\nERROR: {type(e).__name__}: {e}\n")
        f.write(traceback.format_exc())

print(f"Enzyme selector test results written to {output_file}")