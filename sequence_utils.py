# Sequence utilities for gene sequence normalization, validation, and translation.
# This module provides helper classes and functions for working with DNA
# and protein sequences, including host organism codon usage lookup,
# FASTA parsing, sequence cleaning, and Biopython wrappers.

# In `sequence_utils.py`, write simple functions to read a FASTA file (a standard text format for DNA sequences) and store it as a string. 
# Biopython's `SeqIO.read()` does most of this for you. 
# Test this alone before building anything else — you want to confirm you can load and print a real gene sequence correctly

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
from io import StringIO
import re

# Constants for valid DNA and amino acid characters, and canonical start/stop codons.
VALID_DNA_CHARS = set("ATGCN")
VALID_AA_CHARS = set("ACDEFGHIKLMNPQRSTVWY*")
START_CODONS = {"ATG"}
STOP_CODONS = {"TAA", "TAG", "TGA"}

# Codon usage frequency tables for supported host organisms.
# These are looked up by normalized host name.
# Data based on codon usage in highly expressed genes.
CODON_USAGE_TABLES = {
    "Escherichia coli": {
        # Alanine
        "GCA": 0.23, "GCC": 0.30, "GCG": 0.21, "GCT": 0.26,
        # Arginine
        "CGA": 0.04, "CGC": 0.19, "CGG": 0.04, "CGT": 0.37, "AGA": 0.05, "AGG": 0.03,
        # Asparagine
        "AAC": 0.46, "AAT": 0.54,
        # Aspartate
        "GAC": 0.64, "GAT": 0.36,
        # Cysteine
        "TGC": 0.61, "TGT": 0.39,
        # Glutamine
        "CAA": 0.25, "CAG": 0.75,
        # Glutamate
        "GAA": 0.29, "GAG": 0.71,
        # Glycine
        "GGA": 0.06, "GGC": 0.34, "GGG": 0.07, "GGT": 0.53,
        # Histidine
        "CAC": 0.57, "CAT": 0.43,
        # Isoleucine
        "ATA": 0.06, "ATC": 0.60, "ATT": 0.34,
        # Leucine
        "CTA": 0.04, "CTC": 0.12, "CTG": 0.48, "CTT": 0.13, "TTA": 0.13, "TTG": 0.10,
        # Lysine
        "AAA": 0.74, "AAG": 0.26,
        # Methionine
        "ATG": 1.0,
        # Phenylalanine
        "TTC": 0.57, "TTT": 0.43,
        # Proline
        "CCA": 0.20, "CCC": 0.12, "CCG": 0.53, "CCT": 0.15,
        # Serine
        "TCA": 0.15, "TCC": 0.14, "TCG": 0.10, "TCT": 0.18, "AGC": 0.25, "AGT": 0.18,
        # Threonine
        "ACA": 0.19, "ACC": 0.41, "ACG": 0.21, "ACT": 0.19,
        # Tryptophan
        "TGG": 1.0,
        # Tyrosine
        "TAC": 0.61, "TAT": 0.39,
        # Valine
        "GTA": 0.11, "GTC": 0.25, "GTG": 0.47, "GTT": 0.17,
    },
    "Saccharomyces cerevisiae": {
        # Alanine
        "GCA": 0.26, "GCC": 0.18, "GCG": 0.19, "GCT": 0.37,
        # Arginine
        "CGA": 0.15, "CGC": 0.06, "CGG": 0.04, "CGT": 0.13, "AGA": 0.48, "AGG": 0.14,
        # Asparagine
        "AAC": 0.58, "AAT": 0.42,
        # Aspartate
        "GAC": 0.64, "GAT": 0.36,
        # Cysteine
        "TGC": 0.49, "TGT": 0.51,
        # Glutamine
        "CAA": 0.59, "CAG": 0.41,
        # Glutamate
        "GAA": 0.43, "GAG": 0.57,
        # Glycine
        "GGA": 0.17, "GGC": 0.11, "GGG": 0.10, "GGT": 0.62,
        # Histidine
        "CAC": 0.57, "CAT": 0.43,
        # Isoleucine
        "ATA": 0.25, "ATC": 0.42, "ATT": 0.33,
        # Leucine
        "CTA": 0.21, "CTC": 0.08, "CTG": 0.13, "CTT": 0.21, "TTA": 0.24, "TTG": 0.13,
        # Lysine
        "AAA": 0.64, "AAG": 0.36,
        # Methionine
        "ATG": 1.0,
        # Phenylalanine
        "TTC": 0.40, "TTT": 0.60,
        # Proline
        "CCA": 0.29, "CCC": 0.15, "CCG": 0.17, "CCT": 0.39,
        # Serine
        "TCA": 0.21, "TCC": 0.11, "TCG": 0.11, "TCT": 0.23, "AGC": 0.17, "AGT": 0.17,
        # Threonine
        "ACA": 0.25, "ACC": 0.31, "ACG": 0.19, "ACT": 0.25,
        # Tryptophan
        "TGG": 1.0,
        # Tyrosine
        "TAC": 0.57, "TAT": 0.43,
        # Valine
        "GTA": 0.22, "GTC": 0.16, "GTG": 0.29, "GTT": 0.33,
    },
    "Homo sapiens": {
        # Alanine
        "GCA": 0.28, "GCC": 0.30, "GCG": 0.11, "GCT": 0.31,
        # Arginine
        "CGA": 0.07, "CGC": 0.19, "CGG": 0.07, "CGT": 0.15, "AGA": 0.20, "AGG": 0.20,
        # Asparagine
        "AAC": 0.54, "AAT": 0.46,
        # Aspartate
        "GAC": 0.63, "GAT": 0.37,
        # Cysteine
        "TGC": 0.55, "TGT": 0.45,
        # Glutamine
        "CAA": 0.27, "CAG": 0.73,
        # Glutamate
        "GAA": 0.29, "GAG": 0.71,
        # Glycine
        "GGA": 0.16, "GGC": 0.33, "GGG": 0.17, "GGT": 0.34,
        # Histidine
        "CAC": 0.60, "CAT": 0.40,
        # Isoleucine
        "ATA": 0.08, "ATC": 0.49, "ATT": 0.43,
        # Leucine
        "CTA": 0.07, "CTC": 0.20, "CTG": 0.39, "CTT": 0.13, "TTA": 0.07, "TTG": 0.14,
        # Lysine
        "AAA": 0.42, "AAG": 0.58,
        # Methionine
        "ATG": 1.0,
        # Phenylalanine
        "TTC": 0.63, "TTT": 0.37,
        # Proline
        "CCA": 0.28, "CCC": 0.33, "CCG": 0.11, "CCT": 0.28,
        # Serine
        "TCA": 0.15, "TCC": 0.24, "TCG": 0.06, "TCT": 0.19, "AGC": 0.19, "AGT": 0.15,
        # Threonine
        "ACA": 0.24, "ACC": 0.36, "ACG": 0.11, "ACT": 0.29,
        # Tryptophan
        "TGG": 1.0,
        # Tyrosine
        "TAC": 0.64, "TAT": 0.36,
        # Valine
        "GTA": 0.12, "GTC": 0.24, "GTG": 0.40, "GTT": 0.24,
    },
}


class HostOrganism:
    def __init__(self, name: str):
        # Initialize the host organism with a normalized name and codon usage table.
        self.name = self.normalize_name(name)
        self.codon_table = self.load_codon_table()


    def normalize_name(self, name: str) -> str:
        # Normalize common organism aliases to a canonical organism name.
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Organism name cannot be empty")

        cleaned = name.strip()
        alias_key = re.sub(r"[^a-z0-9]+", " ", cleaned.lower()).strip()
        aliases = {
            "e coli": "Escherichia coli",
            "escherichia coli": "Escherichia coli",
            "s cerevisiae": "Saccharomyces cerevisiae",
            "saccharomyces cerevisiae": "Saccharomyces cerevisiae",
            "h sapiens": "Homo sapiens",
            "homo sapiens": "Homo sapiens",
        }

        # Return a canonical organism name if the alias is recognized.
        return aliases.get(alias_key, cleaned)

    def load_codon_table(self) -> dict:
        # Load the codon usage table for the normalized host organism
        if self.name not in CODON_USAGE_TABLES:
            supported = ", ".join(sorted(CODON_USAGE_TABLES))
            raise ValueError(f"Unsupported organism '{self.name}'. Supported organisms: {supported}")
        # Return a copy of the table to avoid accidental external mutation.
        return dict(CODON_USAGE_TABLES[self.name])


# Wraps a raw user-provided gene target and normalizes it
class SequenceInput:
    def __init__(self, raw_input: str, input_type: str = "auto"):
        # Create a normalized sequence input object from raw text.
        self.raw_input = raw_input.strip()

        if input_type == "auto":
            input_type = self.detect_input_type(self.raw_input)

        self.input_type = input_type.lower()

        if self.input_type == "fasta":
            # Parse FASTA-formatted content and then re-detect the sequence type.
            self.sequence = self._read_fasta(self.raw_input)
            self.input_type = self.detect_input_type(self.sequence)
        else:
            # Clean plain sequence input and strip whitespace/non-letters.
            self.sequence = self.clean_sequence(self.raw_input)

        self.is_valid, self.error_message = self.validate()

    def detect_input_type(self, raw_input: str) -> str:
        # Detect whether the input is DNA or protein based on allowed characters.
        cleaned = re.sub(r"\s+", "", raw_input).upper()

        if not cleaned:
            raise ValueError("Empty sequence input")

        if re.fullmatch(r"[ATGCN]+", cleaned):
            return "dna"

        if re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY*]+", cleaned):
            return "protein"

        raise ValueError("Unrecognized sequence type")

    def clean_sequence(self, raw_input: str) -> str:
        # Clean a sequence string by removing headers and non-alphabet characters.
        lines = []
        for line in raw_input.splitlines():
            stripped = line.strip()
            if not stripped or stripped.startswith(">"):
                continue
            lines.append(stripped)

        cleaned = "".join(lines).upper()
        return re.sub(r"[^A-Z]", "", cleaned)

    def _read_fasta(self, raw_input: str) -> str:
        # Parse a FASTA-formatted string and return the uppercase sequence.
        handle = StringIO(raw_input)
        record = SeqIO.read(handle, "fasta")
        return str(record.seq).upper()

    def validate(self) -> tuple[bool, str]:
        # Validate the stored sequence according to its detected type.
        if self.input_type == "dna":
            if len(self.sequence) % 3 != 0:
                return False, "DNA sequence length must be a multiple of 3"

            if self.sequence[:3] not in START_CODONS:
                return False, "DNA sequence must start with a valid start codon"

            codons = [self.sequence[i:i+3] for i in range(0, len(self.sequence), 3)]
            if not any(codon in STOP_CODONS for codon in codons):
                return False, "DNA sequence must contain at least one in-frame stop codon"

            for codon in codons[:-1]:
                if codon in STOP_CODONS:
                    return False, "Internal stop codon found before the final codon"

            return True, ""

        if self.input_type == "protein":
            if not set(self.sequence).issubset(VALID_AA_CHARS):
                return False, "Protein sequence contains invalid amino acid characters"
            return True, ""

        return False, "Unknown sequence type"

    def to_seq_object(self) -> Seq:
        # Convert the normalized sequence string to a Biopython Seq object.
        return Seq(self.sequence)


def load_fasta_file(filepath: str) -> list[SequenceInput]:
    # Load every record from a multi-record FASTA file as SequenceInput objects.
    records = SeqIO.parse(filepath, "fasta")
    return [SequenceInput(record.format("fasta"), input_type="fasta") for record in records]


def translate_dna(seq: Seq) -> Seq:
    # Translate a DNA Seq object to protein, stopping at the first stop codon.
    try:
        return seq.translate(to_stop=True)
    except CodonTable.TranslationError as exc:
        raise ValueError(f"Translation failed: {exc}") from exc


def reverse_complement(seq: Seq) -> Seq:
    # Return the reverse complement of a DNA or RNA Seq object.
    return seq.reverse_complement()


def read_fasta(file_path):
    # Read a single-record FASTA file and return its sequence string.
    with open(file_path, "r") as handle:
        record = SeqIO.read(handle, "fasta")
    return str(record.seq)

