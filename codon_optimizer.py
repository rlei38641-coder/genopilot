# In `codon_optimizer.py`, build a simple lookup table (a Python dictionary) 
# mapping amino acids to the "preferred" codon for your chosen host organism.
#  Write a function that walks through the gene sequence three letters at a time and swaps in preferred codons where possible. 
# This step can be simplified or even skipped for the first working version — it's a nice-to-have that shows depth if you have time.

# Codon optimizer utilities for host-specific gene design.

# The optimizer produces greedy, balanced, or harmonized codon usage,
# while avoiding forbidden sequence motifs and excessive homopolymer runs.

from Bio.Seq import Seq
from Bio.Data import CodonTable
from sequence_utils import HostOrganism
import random
import re

# Acceptable GC content window for optimized sequences.
GC_TARGET_RANGE = (0.40, 0.60)
# Disallow homopolymer runs longer than this threshold.
MAX_HOMOPOLYMER_LEN = 6
# Problematic internal motifs to avoid in optimized DNA sequences.
FORBIDDEN_MOTIFS = ["GGGGG", "CCCCC", "AATAAA", "ATTAAA", "AGGAGG"]

# Use the standard genetic code to map codons to amino acids.
STANDARD_CODON_TABLE = CodonTable.unambiguous_dna_by_name["Standard"]

# Builds a codon-to-amino-acid mapping from the standard genetic code.
def _codon_to_amino_acid_map():
    return {codon: aa for codon, aa in STANDARD_CODON_TABLE.forward_table.items()}


CODON_TO_AA = _codon_to_amino_acid_map()
AA_TO_CODONS = {}
for codon, aa in CODON_TO_AA.items():
    # Build the reverse mapping from amino acid to synonymous codons.
    AA_TO_CODONS.setdefault(aa, []).append(codon)


class CodonOptimizer:
    def __init__(self, host: HostOrganism):
        # Create an optimizer for a specific host organism
        self.host = host
        self.codon_frequency = host.codon_table
        self.aa_to_best_codon = {}
        self.aa_to_codon_pool = {}
        self._build_codon_maps()

    def _build_codon_maps(self):
        # Prepare lookup tables for greedy and weighted codon selection.
        for aa, codons in AA_TO_CODONS.items():
            valid_codons = [codon for codon in codons if codon in self.codon_frequency]
            if not valid_codons:
                continue

            # Order codons by how frequently the host organism uses them.
            sorted_codons = sorted(valid_codons, key=lambda c: self.codon_frequency[c], reverse=True)
            self.aa_to_best_codon[aa] = sorted_codons[0]
            self.aa_to_codon_pool[aa] = []

            for codon in sorted_codons:
                # Weight codons for stochastic selection according to host preference.
                weight = int(self.codon_frequency[codon] * 100)
                weight = max(1, weight)
                self.aa_to_codon_pool[aa].extend([codon] * weight)

    def optimize(self, protein_seq: Seq, strategy: str = "balanced") -> Seq:
        # Convert a protein sequence into an optimized DNA sequence.
        dna_codons = []
        prev_codon = None

        for aa in str(protein_seq):
            codon = self.pick_codon(aa, strategy, prev_codon)
            dna_codons.append(codon)
            prev_codon = codon

        dna_string = "".join(dna_codons)
        cleaned = self._post_process(dna_string)
        return Seq(cleaned)

    def pick_codon(self, amino_acid: str, strategy: str, prev_codon: str = None) -> str:
        # Select a codon for an amino acid using the chosen optimization strategy.
        if amino_acid not in self.aa_to_codon_pool:
            raise ValueError(f"No codons available for amino acid '{amino_acid}'")

        candidates = list(dict.fromkeys(self.aa_to_codon_pool[amino_acid]))

        if prev_codon:
            # Avoid codons that would extend a homopolymer run.
            filtered = [codon for codon in candidates if not self._creates_homopolymer(prev_codon, codon)]
            if filtered:
                candidates = filtered

        if strategy == "max_frequency":
            return self.aa_to_best_codon[amino_acid]

        if strategy == "harmonized":
            return random.choice(self.aa_to_codon_pool[amino_acid])

        if strategy == "balanced":
            return random.choice(candidates)

        raise ValueError(f"Unknown optimization strategy '{strategy}'")

    def _creates_homopolymer(self, prev_codon: str, codon: str) -> bool:
        # Detect whether appending a codon would create an overly long homopolymer.
        overlap = (prev_codon + codon)[-MAX_HOMOPOLYMER_LEN:]
        return any(run in overlap for run in [base * (MAX_HOMOPOLYMER_LEN + 1) for base in "ATGC"])

    def _post_process(self, dna_string: str) -> str:
        # Resolve forbidden motifs and homopolymer problems after initial synthesis.
        position = 0
        while position < len(dna_string):
            region = dna_string[position:position + MAX_HOMOPOLYMER_LEN + 1]
            if any(motif in dna_string for motif in FORBIDDEN_MOTIFS) or re.search(r"([ATGC])\1{" + str(MAX_HOMOPOLYMER_LEN) + r",}", region):
                dna_string = self._resynthesize_region(dna_string, position)
                position = max(0, position - 3)
                continue
            position += 3
        return dna_string

    def _resynthesize_region(self, dna_string: str, position: int) -> str:
        # Replace a codon in the flagged region with a synonymous alternative.
        codon_start = (position // 3) * 3
        aa = CODON_TO_AA.get(dna_string[codon_start:codon_start + 3])
        if aa is None:
            return dna_string

        current_codon = dna_string[codon_start:codon_start + 3]
        pool = [codon for codon in dict.fromkeys(AA_TO_CODONS[aa]) if codon in self.codon_frequency and codon != current_codon]
        if not pool:
            return dna_string

        alternate = min(pool, key=lambda c: abs(self.codon_frequency[c] - self.codon_frequency[current_codon]))
        return dna_string[:codon_start] + alternate + dna_string[codon_start + 3:]

    def calculate_cai(self, dna_seq: Seq) -> float:
        # Compute a codon adaptation index relative to the host preferences
        codons = [str(dna_seq)[i:i+3] for i in range(0, len(dna_seq), 3)]
        if not codons:
            return 0.0

        weights = []
        for codon in codons:
            aa = CODON_TO_AA.get(codon)
            if aa is None or aa not in self.aa_to_best_codon:
                weights.append(0.01)
                continue
            best = self.codon_frequency[self.aa_to_best_codon[aa]]
            current = self.codon_frequency.get(codon, 0.01)
            weights.append(current / best if best else 0.01)

        cai = 1.0
        for weight in weights:
            cai *= max(weight, 0.01)
        return cai ** (1.0 / len(weights))

    def gc_content(self, dna_seq: Seq) -> float:
        # Return the GC fraction of the supplied DNA sequence.
        seq_str = str(dna_seq).upper()
        if not seq_str:
            return 0.0
        gc_count = seq_str.count("G") + seq_str.count("C")
        return gc_count / len(seq_str)

    def compare_before_after(self, original_dna: Seq, optimized_dna: Seq) -> dict:
        # Return before/after metrics for CAI, GC content, and codon changes.
        original_codons = [str(original_dna)[i:i+3] for i in range(0, len(original_dna), 3)]
        optimized_codons = [str(optimized_dna)[i:i+3] for i in range(0, len(optimized_dna), 3)]
        changed = sum(1 for a, b in zip(original_codons, optimized_codons) if a != b)
        return {
            "original_cai": self.calculate_cai(original_dna),
            "optimized_cai": self.calculate_cai(optimized_dna),
            "original_gc": self.gc_content(original_dna),
            "optimized_gc": self.gc_content(optimized_dna),
            "codons_changed": changed,
        }

