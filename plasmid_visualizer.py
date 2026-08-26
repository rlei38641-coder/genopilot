from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO


@dataclass
class Feature:
	"""A named, strand-aware interval on the circular plasmid."""

	name: str
	start: int
	end: int
	feature_type: str
	strand: int


class PlasmidMap:
	"""Render annotated plasmid features and export them as GenBank records."""

	_COLORS = {
		"insert": "#2563eb",
		"promoter": "#16a34a",
		"ori": "#6b7280",
		"resistance_marker": "#dc2626",
		"cut_site": "#111827",
	}
	_LABELS = {
		"insert": "Insert",
		"promoter": "Promoter",
		"ori": "Origin",
		"resistance_marker": "Resistance marker",
		"cut_site": "Restriction site",
	}

	def __init__(self, total_length: int, plasmid_name: str = "GenoPilot Construct", sequence: str = None):
		"""Create an empty map with a fixed number of base pairs.

		`sequence`, if provided, is the real DNA for this construct and is
		used when exporting a GenBank file. Without it, export_genbank falls
		back to an all-N placeholder sequence (rendering still works either
		way, since rendering only needs total_length).
		"""
		if total_length <= 0:
			raise ValueError("total_length must be positive")
		if sequence is not None and len(sequence) != total_length:
			raise ValueError(
				f"sequence length ({len(sequence)}) must match total_length ({total_length})"
			)
		self.total_length = total_length
		self.plasmid_name = plasmid_name
		self.sequence = str(sequence) if sequence is not None else None
		self.features: list[Feature] = []

	def add_feature(self, feature: Feature) -> None:
		"""Validate and add one zero-based, half-open feature interval."""
		if feature.start < 0 or feature.start >= feature.end or feature.end > self.total_length:
			raise ValueError(
				f"Feature coordinates must satisfy 0 <= start < end <= {self.total_length}"
			)
		if feature.strand not in (-1, 1):
			raise ValueError("feature strand must be 1 or -1")
		self.features.append(feature)

	def add_cut_sites(self, cut_site_dict: dict) -> None:
		"""Convert enzyme-to-position results into one-base map features."""
		for enzyme_name, positions in cut_site_dict.items():
			if isinstance(positions, int):
				positions = [positions]
			for position in positions:
				if not 1 <= position <= self.total_length:
					raise ValueError(f"Cut site position must be between 1 and {self.total_length}")
				self.add_feature(
					Feature(
						name=str(enzyme_name),
						start=position - 1,
						end=position,
						feature_type="cut_site",
						strand=1,
					)
				)

	def _polar_position(self, base_position: int) -> float:
		"""Return the angle for a base position, measured in radians."""
		return (base_position / self.total_length) * 2 * np.pi

	def _draw_backbone(self, ax) -> None:
		"""Draw the neutral outer ring that represents the plasmid backbone."""
		ax.add_patch(
			patches.Circle(
				(0, 0), 1.0, fill=False, linewidth=10, edgecolor="#d1d5db", zorder=1
			)
		)
		ax.add_patch(
			patches.Circle(
				(0, 0), 1.0, fill=False, linewidth=1, edgecolor="#374151", zorder=2
			)
		)

	def _draw_feature_arc(self, ax, feature: Feature) -> None:
		"""Draw one feature as a colored arc or a restriction-site tick."""
		theta_start = np.degrees(self._polar_position(feature.start))
		theta_end = np.degrees(self._polar_position(feature.end))
		color = self._COLORS.get(feature.feature_type, "#7c3aed")

		# Restriction sites are points, so they use radial ticks instead of arcs.
		if feature.feature_type == "cut_site":
			ax.plot(
				[np.cos(np.radians(theta_start)) * 0.9, np.cos(np.radians(theta_start)) * 1.12],
				[np.sin(np.radians(theta_start)) * 0.9, np.sin(np.radians(theta_start)) * 1.12],
				color=color,
				linewidth=2,
				solid_capstyle="round",
				zorder=5,
			)
			return

		radius = {"insert": 1.0, "promoter": 1.08, "ori": 0.92, "resistance_marker": 1.16}.get(
			feature.feature_type, 1.0
		)
		width = 0.1
		ax.add_patch(
			patches.Wedge(
				(0, 0), radius, theta_start, theta_end, width=width,
				facecolor=color, edgecolor="white", linewidth=1, alpha=0.9, zorder=3
			)
		)
		if feature.strand == -1:
			arrow_angle = np.radians(theta_start + (theta_end - theta_start) * 0.18)
			x, y = radius * np.cos(arrow_angle), radius * np.sin(arrow_angle)
			tangent = np.array([-np.sin(arrow_angle), np.cos(arrow_angle)])
			arrow = patches.FancyArrow(
				x, y, -tangent[0] * 0.12, -tangent[1] * 0.12,
				width=0.025, head_width=0.1, head_length=0.1,
				color=color, length_includes_head=True, zorder=4
			)
			ax.add_patch(arrow)

	def _add_labels(self, ax) -> None:
		"""Place feature names outside the ring with leader lines."""
		label_features = [feature for feature in self.features if feature.feature_type != "cut_site"]
		for index, feature in enumerate(label_features):
			midpoint = (feature.start + feature.end) / 2
			angle = self._polar_position(midpoint)
			label_radius = 1.48 + (index % 2) * 0.16
			x, y = label_radius * np.cos(angle), label_radius * np.sin(angle)
			alignment = "left" if x >= 0 else "right"
			anchor_x, anchor_y = 1.2 * np.cos(angle), 1.2 * np.sin(angle)
			ax.annotate(
				feature.name,
				xy=(anchor_x, anchor_y), xytext=(x, y),
				ha=alignment, va="center", fontsize=9, color="#111827",
				arrowprops={"arrowstyle": "-", "color": "#9ca3af", "linewidth": 0.8},
			)

	def render(self, output_path: str = "plasmid_map.png", show_legend: bool = True) -> str:
		"""Render the map to an image and return the output path."""
		fig, ax = plt.subplots(figsize=(9, 9), constrained_layout=True)
		self._draw_backbone(ax)
		for feature in self.features:
			self._draw_feature_arc(ax, feature)
		self._add_labels(ax)

		if show_legend:
			# Only include categories that are present in this particular construct.
			legend_items = [
				patches.Patch(color=color, label=self._LABELS[feature_type])
				for feature_type, color in self._COLORS.items()
				if any(feature.feature_type == feature_type for feature in self.features)
			]
			if legend_items:
				ax.legend(handles=legend_items, loc="lower center", bbox_to_anchor=(0.5, -0.08),
						  ncol=min(3, len(legend_items)), frameon=False)

		ax.set_title(self.plasmid_name, fontsize=16, fontweight="bold", pad=18)
		ax.set_aspect("equal")
		ax.set_xlim(-1.85, 1.85)
		ax.set_ylim(-1.85, 1.85)
		ax.axis("off")
		output = Path(output_path)
		output.parent.mkdir(parents=True, exist_ok=True)
		fig.savefig(output, dpi=220, bbox_inches="tight", facecolor="white")
		plt.close(fig)
		return str(output)

	def export_genbank(self, output_path: str) -> str:
		"""Write the annotated map as a standard GenBank file."""
		locus_name = self.plasmid_name.replace(" ", "_")[:16]
		# Use the real construct sequence when we have it; fall back to an
		# all-N placeholder only if this PlasmidMap was built without one.
		seq_obj = Seq(self.sequence) if self.sequence is not None else Seq("N" * self.total_length)
		record = SeqRecord(seq_obj, id=locus_name,
				   name=locus_name, description="Annotated GenoPilot plasmid construct")
		record.annotations["molecule_type"] = "DNA"
		type_map = {"insert": "CDS", "promoter": "promoter", "ori": "rep_origin",
					"resistance_marker": "misc_feature", "cut_site": "misc_feature"}
		# GenBank uses zero-based half-open FeatureLocation coordinates here.
		for feature in self.features:
			qualifiers = {"label": [feature.name], "note": [feature.feature_type]}
			record.features.append(
				SeqFeature(FeatureLocation(feature.start, feature.end, strand=feature.strand),
						   type=type_map.get(feature.feature_type, "misc_feature"), qualifiers=qualifiers)
			)
		output = Path(output_path)
		output.parent.mkdir(parents=True, exist_ok=True)
		SeqIO.write(record, output, "genbank")
		return str(output)