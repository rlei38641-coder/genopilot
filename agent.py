import argparse
import json
import os
from dataclasses import dataclass, field
from pathlib import Path

import anthropic
from Bio.Restriction import AllEnzymes
from Bio.Seq import Seq

from codon_optimizer import CodonOptimizer
from enzyme_selector import COMMON_CLONING_ENZYMES, EnzymeSelector, NoCompatibleEnzymeError
from plasmid_visualizer import Feature, PlasmidMap
from primer_designer import PrimerDesignError, PrimerDesigner
from sequence_utils import HostOrganism, SequenceInput, translate_dna
from validators import PipelineValidator


# Minimal but real MCS excerpt (EcoRI + BamHI), standing in for a full
# vector backbone until real vector selection/upload is wired in.
DEFAULT_VECTOR_SEQ = Seq("TTTTGAATTCTTTTTTTTTTGGATCCTTTT" + "GCT" * 240)


@dataclass
class AgentTool:
	"""Describes one pipeline stage as a callable, LLM-legible capability.

	This intentionally does not depend on any agent framework: the pipeline
	is executed as deterministic Python control flow (see run_full_pipeline),
	and this class only documents each stage for narration/explanation
	purposes (see GenoPilotAgent.explain_decision).
	"""

	name: str
	func: object
	description: str


@dataclass
class PipelineState:
	"""Mutable results and diagnostics produced by each pipeline stage."""

	target_gene: str
	host_organism: str
	optimized_dna: object = None
	enzyme_pair: tuple = None
	primers: tuple = None
	plasmid_path: str = None
	validation_log: list = field(default_factory=list)
	retry_counts: dict = field(default_factory=dict)


class PipelineFailureError(RuntimeError):
	"""Raised when a pipeline stage remains invalid after its retry budget."""


class GenoPilotAgent:
	"""Orchestrate sequence design, validation, and artifact generation.

	Pipeline stages run as deterministic Python methods with their own
	local retry/re-execution logic (see run_enzyme_step and
	run_primer_step). Claude is called directly, via the Anthropic API,
	only where natural-language explanation is needed (explain_decision).
	"""

	_OPTIMIZATION_STRATEGIES = ("max_frequency", "balanced", "harmonized")

	def __init__(self, model: str = "claude-sonnet-5", max_retries_per_step: int = 3):
		if max_retries_per_step < 0:
			raise ValueError("max_retries_per_step must be non-negative")
		self.max_retries_per_step = max_retries_per_step
		self.validator = PipelineValidator()
		self.model = model
		self.llm = anthropic.Anthropic()
		self.tools = self._build_tools()

	def _build_tools(self) -> list[AgentTool]:
		"""Describe each deterministic pipeline stage as a named capability."""
		return [
			AgentTool(
				name="optimize_sequence",
				func=self.run_optimization_step,
				description="Run host-specific codon optimization. Input is a PipelineState object.",
			),
			AgentTool(
				name="select_enzymes",
				func=self.run_enzyme_step,
				description="Choose a directional restriction-enzyme pair for an optimized PipelineState.",
			),
			AgentTool(
				name="design_primers",
				func=self.run_primer_step,
				description="Design and validate primers for the selected enzyme pair in a PipelineState.",
			),
			AgentTool(
				name="visualize_plasmid",
				func=self.run_visualization_step,
				description="Render the annotated plasmid map and GenBank file for a completed PipelineState.",
			),
		]

	def _record(self, state: PipelineState, result) -> None:
		state.validation_log.append(result)

	def _retry_allowed(self, state: PipelineState, step_name: str) -> bool:
		attempts = state.retry_counts.get(step_name, 0)
		if attempts >= self.max_retries_per_step:
			return False
		state.retry_counts[step_name] = attempts + 1
		return True

	def run_optimization_step(self, state: PipelineState) -> PipelineState:
		"""Optimize the target and retry with progressively broader strategies."""
		host = HostOrganism(state.host_organism)
		optimizer = CodonOptimizer(host)
		sequence_input = SequenceInput(state.target_gene)
		if not sequence_input.is_valid:
			raise ValueError(sequence_input.error_message)
		protein = sequence_input.to_seq_object()
		if sequence_input.input_type == "dna":
			protein = translate_dna(protein)
		protein_text = str(protein).rstrip("*")

		while True:
			strategy_index = min(state.retry_counts.get("optimization", 0), len(self._OPTIMIZATION_STRATEGIES) - 1)
			state.optimized_dna = optimizer.optimize(Seq(protein_text), self._OPTIMIZATION_STRATEGIES[strategy_index])
			result = self.validator.validate_optimization(optimizer, state.optimized_dna)
			self._record(state, result)
			if result.passed or not self._retry_allowed(state, "optimization"):
				return state

	def run_enzyme_step(self, state: PipelineState) -> PipelineState:
		"""Select enzymes, expanding the search from common to all known enzymes."""
		if state.optimized_dna is None:
			raise ValueError("Optimization must complete before enzyme selection")
		vector_seq = DEFAULT_VECTOR_SEQ
		while True:
			try:
				enzyme_names = COMMON_CLONING_ENZYMES
				if state.retry_counts.get("enzyme", 0) > 0:
					enzyme_names = [str(enzyme) for enzyme in AllEnzymes]
				selector = EnzymeSelector(enzyme_names)
				state.enzyme_pair = selector.recommend_enzyme_pair(state.optimized_dna, vector_seq)
				result = self.validator.validate_enzyme_choice(
					*state.enzyme_pair, selector.find_cut_sites(vector_seq)
				)
				self._record(state, result)
				if result.passed:
					return state
				# Validation ran without raising but the choice was rejected
				# (e.g. failed downstream checks). This must consume a retry
				# too, or the loop spins forever re-trying the same enzymes
				# against the same vector.
				if not self._retry_allowed(state, "enzyme"):
					raise PipelineFailureError(
						self._failure_trace(state, "enzyme", "; ".join(result.messages))
					)
			except NoCompatibleEnzymeError as exc:
				if not self._retry_allowed(state, "enzyme"):
					raise PipelineFailureError(self._failure_trace(state, "enzyme", str(exc))) from exc

	def run_primer_step(self, state: PipelineState) -> PipelineState:
		"""Design primers, retrying enzyme selection when primer geometry fails."""
		if not state.enzyme_pair:
			raise ValueError("Enzyme selection must complete before primer design")
		try:
			designer = PrimerDesigner(state.optimized_dna, *state.enzyme_pair)
			state.primers = designer.design_primer_pair()
			self._record(state, self.validator.validate_primers(designer, *state.primers))
			return state
		except PrimerDesignError as exc:
			if not self._retry_allowed(state, "primer"):
				raise PipelineFailureError(self._failure_trace(state, "primer", str(exc))) from exc
			state.retry_counts["enzyme"] = state.retry_counts.get("enzyme", 0) + 1
			# Upstream re-execution: re-run enzyme selection with a fresh
			# pair, then retry primer design against the new pair rather
			# than returning early with state.primers still unset.
			state = self.run_enzyme_step(state)
			return self.run_primer_step(state)

	def run_visualization_step(self, state: PipelineState) -> PipelineState:
		"""Create the image and GenBank artifacts for the completed construct."""
		if state.optimized_dna is None or not state.enzyme_pair or not state.primers:
			raise ValueError("Optimization, enzymes, and primers must complete before visualization")
		insert_len = len(state.optimized_dna)
		plasmid = PlasmidMap(
			insert_len, f"{state.host_organism} Construct", sequence=str(state.optimized_dna)
		)
		plasmid.add_feature(Feature("Optimized insert", 0, insert_len, "insert", 1))
		# state.enzyme_pair was chosen specifically because neither enzyme
		# cuts inside the insert (see EnzymeSelector.check_vector_compatibility),
		# so their real recognition sites live in the primer-added 5'/3'
		# flanking sequence, not at any position inside state.optimized_dna.
		# Marking them at the insert's two boundaries -- rather than both
		# near position 0 -- signals "these sites flank the cloned insert
		# via the primers" without claiming a false in-insert location.
		flank_positions = (0, insert_len - 1)
		for enzyme_name, position in zip(state.enzyme_pair, flank_positions):
			plasmid.add_feature(Feature(enzyme_name, position, position + 1, "cut_site", 1))
		output_path = Path("output") / "plasmid_map.png"
		plasmid.render(output_path)
		plasmid.export_genbank(output_path.with_suffix(".gb"))
		state.plasmid_path = str(output_path)
		self._record(state, self.validator.validate_full_construct(state.optimized_dna))
		return state

	def _failure_trace(self, state: PipelineState, step_name: str, error: str) -> str:
		return f"Pipeline failed at {step_name}: {error}. Trace: {self.aggregate_report(state)}"

	def run_full_pipeline(self, target_gene: str, host_organism: str) -> PipelineState:
		"""Run all stages in order and stop at the first exhausted hard failure."""
		state = PipelineState(target_gene=target_gene, host_organism=host_organism)
		for step_name, step in (("optimization", self.run_optimization_step), ("enzyme", self.run_enzyme_step),
								("primer", self.run_primer_step), ("visualization", self.run_visualization_step)):
			state = step(state)
			latest = state.validation_log[-1] if state.validation_log else None
			if latest is not None and not latest.passed and state.retry_counts.get(step_name, 0) >= self.max_retries_per_step:
				raise PipelineFailureError(self._failure_trace(state, step_name, "; ".join(latest.messages)))
		return state

	def aggregate_report(self, state: PipelineState) -> dict:
		"""Return a serializable summary of validation results and retry history."""
		return {
			"all_passed": all(result.passed for result in state.validation_log),
			"retry_counts": state.retry_counts,
			"full_log": [result.__dict__ for result in state.validation_log],
		}

	def explain_decision(self, state: PipelineState, step_name: str) -> str:
		"""Ask Claude to explain one recorded pipeline decision in plain English."""
		data = json.dumps(self.aggregate_report(state), default=str, indent=2)
		prompt = f"Explain in plain English why the GenoPilot pipeline chose its result for {step_name}.\n{data}"
		response = self.llm.messages.create(
			model=self.model,
			max_tokens=1000,
			messages=[{"role": "user", "content": prompt}],
		)
		return "".join(block.text for block in response.content if block.type == "text")


def main() -> None:
	"""Run the command-line demo and open the generated map on Windows."""
	parser = argparse.ArgumentParser(description="Run the GenoPilot design pipeline")
	parser.add_argument("--gene", default="MKTIIALSYIFCLVFADYKDDD")
	parser.add_argument("--host", default="Escherichia coli")
	args = parser.parse_args()
	agent = GenoPilotAgent()
	state = agent.run_full_pipeline(args.gene, args.host)
	print(json.dumps(agent.aggregate_report(state), default=str, indent=2))
	if state.plasmid_path and os.name == "nt":
		os.startfile(os.path.abspath(state.plasmid_path))


if __name__ == "__main__":
	main()