# Restriction-enzyme utilities for selecting cloning-compatible enzymes.

# This module identifies which enzymes cut a given insert or vector, ranks
# candidate enzymes for directional cloning, and returns overhang metadata used
# by downstream primer design.


from Bio.Restriction import AllEnzymes, RestrictionBatch, Analysis
from Bio.Seq import Seq

COMMON_CLONING_ENZYMES = [
    "EcoRI",
    "BamHI",
    "HindIII",
    "XhoI",
    "NotI",
    "NdeI",
    "XbaI",
    "SalI",
]
MIN_FLANKING_BASES = 6


class NoCompatibleEnzymeError(ValueError):
    """Raised when no suitable enzyme pair can be found for a cloning strategy."""


class UnknownEnzymeError(ValueError):
    """Raised when an enzyme name isn't recognized by Biopython's restriction data."""


class EnzymeSelector:
    def __init__(self, enzyme_names: list[str] = None):
        # Initialize a restriction-enzyme selector from a list of enzyme names.
        if enzyme_names is None:
            enzyme_names = COMMON_CLONING_ENZYMES
        self.enzyme_names = list(enzyme_names)
        self.batch = RestrictionBatch(self.enzyme_names)

    def find_cut_sites(self, seq: Seq) -> dict:
        # Return a mapping of enzyme name to all cut positions in a sequence.
        analysis = Analysis(self.batch, seq)
        result = {}
        for enzyme in self.batch:
            enzyme_name = str(enzyme)
            positions = analysis.mapping.get(enzyme, [])
            result[enzyme_name] = sorted(positions)
        return result

    def find_unique_cutters(self, seq: Seq) -> list[str]:
        # Return enzymes with exactly one cut site in the sequence.
        cut_sites = self.find_cut_sites(seq)
        return [
            enzyme_name
            for enzyme_name, positions in cut_sites.items()
            if len(positions) == 1
        ]

    def find_non_cutters(self, seq: Seq) -> list[str]:
        # Return enzymes with zero cut sites in the sequence.
        cut_sites = self.find_cut_sites(seq)
        return [
            enzyme_name
            for enzyme_name, positions in cut_sites.items()
            if len(positions) == 0
        ]

    def check_vector_compatibility(self, insert_seq: Seq, vector_seq: Seq, candidate_enzymes: list[str]) -> list[str]:
        # Find enzymes that are non-cutting in the insert and unique in the vector MCS.
        insert_non_cutters = set(self.find_non_cutters(insert_seq))
        vector_unique = set(self.find_unique_cutters(vector_seq))
        compatible = sorted(insert_non_cutters & set(candidate_enzymes) & vector_unique)
        return compatible

    def recommend_enzyme_pair(self, insert_seq: Seq, vector_seq: Seq) -> tuple[str, str]:
        # Recommend a directional enzyme pair for cloning the insert into the vector.
        candidate_enzymes = [str(enzyme) for enzyme in self.batch]
        compatible = self.check_vector_compatibility(insert_seq, vector_seq, candidate_enzymes)

        if not compatible:
            raise NoCompatibleEnzymeError(
                "No compatible enzyme pair found for the insert and vector."
            )

        enzyme_overhangs = []
        for enzyme_name in compatible:
            overhang = self.get_overhang(enzyme_name)
            if not overhang:
                continue
            enzyme = next(enzyme for enzyme in self.batch if str(enzyme) == enzyme_name)
            if enzyme.is_5overhang() or enzyme.is_3overhang():
                enzyme_overhangs.append((enzyme_name, overhang))

        if len(enzyme_overhangs) < 2:
            raise NoCompatibleEnzymeError(
                "No compatible directional enzyme pair with usable sticky ends found."
            )

        def revcomp(seq: str) -> str:
            comp = str.maketrans("ACGTacgt", "TGCAtgca")
            return seq.translate(comp)[::-1]

        for idx, (left_name, left_overhang) in enumerate(enzyme_overhangs):
            for right_name, right_overhang in enzyme_overhangs[idx + 1:]:
                if left_overhang == right_overhang:
                    continue
                if left_overhang == revcomp(right_overhang):
                    continue
                return left_name, right_name

        raise NoCompatibleEnzymeError(
            "No non-palindromic, non-matching overhang pair found for directional cloning."
        )

    def get_overhang(self, enzyme_name: str) -> str:
        # Return the sticky-end overhang sequence for the given enzyme.
        #
        # Overhang is a fixed property of the enzyme itself, not of whichever
        # subset of enzymes this particular EnzymeSelector was constructed
        # to search over. Looking this up against the full Biopython
        # AllEnzymes catalog (rather than self.batch) means callers can pass
        # any enzyme name Biopython recognizes -- including ones selected by
        # a *different* EnzymeSelector instance with a broader search list
        # (e.g. agent.py's retry escalation from COMMON_CLONING_ENZYMES to
        # AllEnzymes) -- without raising a spurious "not found" error.
        enzyme = next((e for e in AllEnzymes if str(e) == enzyme_name), None)
        if enzyme is None:
            raise UnknownEnzymeError(f"'{enzyme_name}' is not a recognized restriction enzyme.")
        site = str(enzyme.site)
        if enzyme.is_5overhang():
            return site[enzyme.fst5:enzyme.fst5 + abs(enzyme.ovhg)]
        if enzyme.is_3overhang():
            return site[enzyme.fst3:enzyme.fst3 + abs(enzyme.ovhg)]
        return ""