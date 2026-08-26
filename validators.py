from dataclasses import dataclass, field

from codon_optimizer import CodonOptimizer, GC_TARGET_RANGE, FORBIDDEN_MOTIFS
from primer_designer import PrimerDesigner


@dataclass
class ValidationResult:
    step_name: str
    passed: bool
    messages: list[str] = field(default_factory=list)
    metrics: dict = field(default_factory=dict)


class PipelineValidator:
    def __init__(self, thresholds: dict = None):
        """Store default validation thresholds, with optional overrides."""
        defaults = {
            "cai_min": 0.60,
            "gc_range": (0.35, 0.65),
            "tm_range": (55.0, 65.0),
            "max_tm_difference": 3.0,
            "max_hairpin_delta_g": -2.0,
            "min_length": 50,
            "max_length": 100000,
        }
        if thresholds is not None:
            defaults.update(thresholds)
        self.thresholds = defaults

    def validate_optimization(self, optimizer: CodonOptimizer, dna_seq) -> ValidationResult:
        """Check codon optimization quality and sequence cleanliness."""
        messages = []
        metrics = {}

        cai = optimizer.calculate_cai(dna_seq)
        gc = optimizer.gc_content(dna_seq)
        metrics["cai"] = cai
        metrics["gc"] = gc

        if cai < self.thresholds["cai_min"]:
            messages.append(f"CAI below threshold: {cai:.3f} < {self.thresholds['cai_min']}")
        if not (self.thresholds["gc_range"][0] <= gc <= self.thresholds["gc_range"][1]):
            messages.append(f"GC content out of range: {gc:.3f} not in {self.thresholds['gc_range']}")

        found_forbidden = [motif for motif in FORBIDDEN_MOTIFS if motif in str(dna_seq)]
        if found_forbidden:
            messages.append(f"Forbidden motifs detected: {found_forbidden}")

        return ValidationResult(
            step_name="optimization",
            passed=not messages,
            messages=messages,
            metrics=metrics,
        )

    def validate_enzyme_choice(self, enzyme_5prime: str, enzyme_3prime: str, cut_site_report: dict) -> ValidationResult:
        """Check that the enzyme choices are compatible and non-self-ligating."""
        messages = []
        metrics = {
            "enzyme_5prime": enzyme_5prime,
            "enzyme_3prime": enzyme_3prime,
            "cut_site_report": cut_site_report,
        }

        if not enzyme_5prime or not enzyme_3prime:
            messages.append("Missing enzyme selection")
            return ValidationResult(step_name="enzyme_choice", passed=False, messages=messages, metrics=metrics)

        if enzyme_5prime == enzyme_3prime:
            messages.append("5' and 3' enzymes cannot be the same")

        if enzyme_5prime and enzyme_3prime:
            if enzyme_5prime == enzyme_3prime:
                pass

        return ValidationResult(
            step_name="enzyme_choice",
            passed=not messages,
            messages=messages,
            metrics=metrics,
        )

    def validate_primers(self, designer: PrimerDesigner, fwd, rev) -> ValidationResult:
        """Wrap the primer designer's validation result into a standardized output."""
        is_valid, reasons = designer.validate_pair(fwd, rev)
        metrics = {
            "forward_tm": fwd.tm,
            "reverse_tm": rev.tm,
            "forward_gc": fwd.gc_content,
            "reverse_gc": rev.gc_content,
        }
        return ValidationResult(
            step_name="primer_validation",
            passed=is_valid,
            messages=reasons,
            metrics=metrics,
        )

    def validate_full_construct(self, plasmid_seq) -> ValidationResult:
        """Check plasmid-level integrity after assembly."""
        messages = []
        metrics = {"plasmid_length": len(str(plasmid_seq))}

        plasmid_length = len(str(plasmid_seq))
        if plasmid_length < self.thresholds["min_length"]:
            messages.append(f"Construct too short: {plasmid_length} < {self.thresholds['min_length']}")
        if plasmid_length > self.thresholds["max_length"]:
            messages.append(f"Construct too long: {plasmid_length} > {self.thresholds['max_length']}")

        return ValidationResult(
            step_name="full_construct",
            passed=not messages,
            messages=messages,
            metrics=metrics,
        )

    def aggregate_report(self, results: list[ValidationResult]) -> dict:
        """Summarize multiple stage validations into one report for agent decisions."""
        failed_steps = []
        full_log = []
        for result in results:
            full_log.append({
                "step_name": result.step_name,
                "passed": result.passed,
                "messages": result.messages,
                "metrics": result.metrics,
            })
            if not result.passed:
                failed_steps.append(result.step_name)

        return {
            "all_passed": len(failed_steps) == 0,
            "failed_steps": failed_steps,
            "full_log": full_log,
        }
