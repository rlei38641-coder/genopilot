from Bio.Restriction import AllEnzymes
from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt
from Bio.SeqUtils import gc_fraction
from enzyme_selector import EnzymeSelector

PRIMER_LEN_RANGE = (18, 25)
TM_TARGET_RANGE = (55.0, 65.0)
GC_CLAMP_REQUIRED = False
MAX_TM_DIFFERENCE = 3.0
MAX_HAIRPIN_DELTA_G = -2.0


class PrimerDesignError(RuntimeError):
    """Raised when a valid primer pair cannot be designed within the allowed attempts."""


class Primer:
    def __init__(self, sequence: str, direction: str, tm: float, gc_content: float, has_gc_clamp: bool):
        """Simple container for primer metadata used during validation and reporting."""
        self.sequence = sequence
        self.direction = direction
        self.tm = tm
        self.gc_content = gc_content
        self.has_gc_clamp = has_gc_clamp

    def __repr__(self) -> str:
        """Return a readable summary for debugging and demo output."""
        return (
            f"Primer(sequence={self.sequence}, direction={self.direction}, "
            f"tm={self.tm:.2f}, gc={self.gc_content:.2f}, gc_clamp={self.has_gc_clamp})"
        )


class PrimerDesigner:
    def __init__(self, target_seq: Seq, enzyme_5prime: str = None, enzyme_3prime: str = None):
        """Store the target and optional enzyme adapters for primer construction."""
        self.target_seq = Seq(str(target_seq))
        self.enzyme_5prime = enzyme_5prime
        self.enzyme_3prime = enzyme_3prime
        # Build the internal selector over the full enzyme catalog, not just
        # COMMON_CLONING_ENZYMES. enzyme_5prime/enzyme_3prime may have been
        # chosen by an EnzymeSelector upstream (agent.py) that searched a
        # broader list on retry -- if this selector's batch didn't include
        # that enzyme, site/overhang lookups would either crash or (worse)
        # silently return "" and produce a primer missing its cut site.
        self.enzyme_selector = EnzymeSelector([str(e) for e in AllEnzymes])

    def _get_enzyme_site(self, enzyme_name: str) -> str:
        """Return a short enzyme boundary site for a given enzyme name."""
        if not enzyme_name:
            return ""
        enzyme = next((e for e in self.enzyme_selector.batch if str(e) == enzyme_name), None)
        if enzyme is None:
            return ""
        return str(enzyme.site)

    def _fit_length(self, target_region: str, is_reverse: bool = False) -> tuple[str, float, float, bool]:
        """Adjust primer length until it lands in the target Tm range."""
        for length in range(PRIMER_LEN_RANGE[0], PRIMER_LEN_RANGE[1] + 1):
            if is_reverse:
                primer_seq = str(target_region[-length:])
            else:
                primer_seq = str(target_region[:length])

            tm = self.calculate_tm(primer_seq)
            gc = self.calculate_gc(primer_seq)
            gc_clamp = self.check_gc_clamp(primer_seq)

            if TM_TARGET_RANGE[0] <= tm <= TM_TARGET_RANGE[1]:
                return primer_seq, tm, gc, gc_clamp

        # Fall back to the shortest valid primer if no exact fit exists.
        fallback_len = min(max(PRIMER_LEN_RANGE[0], 18), PRIMER_LEN_RANGE[1])
        if is_reverse:
            primer_seq = str(target_region[-fallback_len:])
        else:
            primer_seq = str(target_region[:fallback_len])
        return primer_seq, self.calculate_tm(primer_seq), self.calculate_gc(primer_seq), self.check_gc_clamp(primer_seq)

    def design_forward_primer(self, length: int = 20) -> Primer:
        """Create a forward primer from the 5' end of the target region."""
        target_region = self.target_seq
        primer_seq, tm, gc_content, has_gc_clamp = self._fit_length(target_region, is_reverse=False)

        if self.enzyme_5prime:
            site = self._get_enzyme_site(self.enzyme_5prime)
            overhang = self.enzyme_selector.get_overhang(self.enzyme_5prime)
            spacer = "AAAC" if not overhang else "" 
            primer_seq = spacer + site + primer_seq
            tm = self.calculate_tm(primer_seq)
            gc_content = self.calculate_gc(primer_seq)
            has_gc_clamp = self.check_gc_clamp(primer_seq)

        return Primer(str(primer_seq), "forward", tm, gc_content, has_gc_clamp)

    def design_reverse_primer(self, length: int = 20) -> Primer:
        """Create a reverse primer from the 3' end of the target region."""
        target_region = self.target_seq
        rc_target = str(target_region.reverse_complement())
        primer_seq, tm, gc_content, has_gc_clamp = self._fit_length(Seq(rc_target), is_reverse=True)

        if self.enzyme_3prime:
            site = self._get_enzyme_site(self.enzyme_3prime)
            overhang = self.enzyme_selector.get_overhang(self.enzyme_3prime)
            spacer = "AAAC" if not overhang else ""
            primer_seq = spacer + site + primer_seq
            tm = self.calculate_tm(primer_seq)
            gc_content = self.calculate_gc(primer_seq)
            has_gc_clamp = self.check_gc_clamp(primer_seq)

        return Primer(str(primer_seq), "reverse", tm, gc_content, has_gc_clamp)

    def calculate_tm(self, primer_seq: str) -> float:
        """Calculate primer annealing temperature using nearest-neighbor thermodynamics."""
        return mt.Tm_NN(primer_seq, dnac1=50, dnac2=50, Na=50, Mg=0, dNTPs=0)

    def calculate_gc(self, primer_seq: str) -> float:
        """Return the GC fraction of the primer sequence."""
        return gc_fraction(primer_seq)

    def check_gc_clamp(self, primer_seq: str) -> bool:
        """Require a G or C at the 3' terminus of the primer."""
        if len(primer_seq) < 1:
            return False
        last_base = primer_seq[-1].upper()
        return last_base in {"G", "C"}

    def check_hairpin(self, primer_seq: str) -> float:
        """Estimate hairpin potential by scanning for self-complementarity in the primer."""
        seq = str(primer_seq).upper()
        rc = str(Seq(seq).reverse_complement())
        best_match = 0

        for i in range(len(seq)):
            window = rc[i:i + 4]
            if len(window) < 4:
                continue
            match = 0
            for j, base in enumerate(window):
                if seq[j] == base:
                    match += 1
            best_match = max(best_match, match)

        # Approximate ΔG in kcal/mol: more matching means more stable hairpin.
        delta_g = -0.5 * best_match 
        return delta_g

    def check_primer_dimer(self, primer1: Primer, primer2: Primer) -> bool:
        """Flag likely primer-primer dimers via 3' end complementarity."""
        seq1 = primer1.sequence.upper()
        seq2 = primer2.sequence.upper()
        ends1 = seq1[-8:]
        ends2 = seq2[-8:]
        rc2 = str(Seq(ends2).reverse_complement())
        return ends1[:5] in rc2 or rc2[:5] in ends1

    def validate_pair(self, fwd: Primer, rev: Primer) -> tuple[bool, list[str]]:
        """Validate the forward/reverse primer pair against the design constraints."""
        reasons = []

        if not (TM_TARGET_RANGE[0] <= fwd.tm <= TM_TARGET_RANGE[1]):
            reasons.append("forward primer TM outside target range")
        if not (TM_TARGET_RANGE[0] <= rev.tm <= TM_TARGET_RANGE[1]):
            reasons.append("reverse primer TM outside target range")
        if abs(fwd.tm - rev.tm) > MAX_TM_DIFFERENCE:
            reasons.append("primer pair TM mismatch exceeds threshold")
        if GC_CLAMP_REQUIRED and (not fwd.has_gc_clamp or not rev.has_gc_clamp):
            reasons.append("missing GC clamp at 3' end")
        if self.check_hairpin(fwd.sequence) < MAX_HAIRPIN_DELTA_G:
            reasons.append("forward primer hairpin risk too high")
        if self.check_hairpin(rev.sequence) < MAX_HAIRPIN_DELTA_G:
            reasons.append("reverse primer hairpin risk too high")
        if self.check_primer_dimer(fwd, rev):
            reasons.append("primer-dimer risk detected")

        return (len(reasons) == 0, reasons)

    def design_primer_pair(self, max_attempts: int = 5) -> tuple[Primer, Primer]:
        """Design and validate a forward/reverse pair, retrying on failure."""
        for attempt in range(max_attempts):
            fwd = self.design_forward_primer()
            rev = self.design_reverse_primer()
            is_valid, reasons = self.validate_pair(fwd, rev)
            if is_valid:
                return fwd, rev

        raise PrimerDesignError(
            f"Unable to design a valid primer pair after {max_attempts} attempts. "
            f"Reasons: {reasons if 'reasons' in locals() else 'unknown'}"
        )