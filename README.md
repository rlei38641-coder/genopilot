# GenoPilot

GenoPilot is an automated pipeline for designing recombinant DNA constructs. Given a target protein or gene sequence and a host organism, it performs host-specific codon optimization, selects a compatible pair of restriction enzymes for directional cloning, designs and thermodynamically validates PCR primers, and renders an annotated plasmid map with a matching GenBank (`.gb`) export.

Built for the SAPA-GP "Song Li Scholarship" Business Pitch Competition.

## Features

- **Codon optimization** — max-frequency, balanced, and harmonized strategies tailored to the target host organism
- **Restriction enzyme selection** — finds enzyme pairs compatible with directional cloning into a given vector, expanding its search when the common cloning enzyme set doesn't work
- **PCR primer design** — validates melting temperature, GC content, 3' GC clamp, hairpin risk, and primer-dimer risk
- **Plasmid visualization** — renders an annotated circular plasmid map (PNG) and exports a matching GenBank file
- **Agent-orchestrated retry logic** — each pipeline stage retries locally with a progressively broader strategy on failure; when primer design fails for reasons rooted in enzyme choice, the agent re-executes enzyme selection upstream and retries primer design against the new pair, rather than failing outright

## Project structure

| File | Responsibility |
|---|---|
| `agent.py` | Orchestrates the pipeline: runs each stage, manages retries and upstream re-execution, aggregates a validation report |
| `sequence_utils.py` | Loads and validates DNA/protein sequence input |
| `codon_optimizer.py` | Codon optimization strategies |
| `enzyme_selector.py` | Restriction enzyme selection for cloning compatibility |
| `primer_designer.py` | PCR primer design and thermodynamic validation |
| `validators.py` | Centralized validation logic used by every pipeline stage |
| `plasmid_visualizer.py` | Circular plasmid map rendering and GenBank export |

## Setup

```bash
pip install -r requirements.txt
```

An Anthropic API key is only required for `explain_decision`, which asks Claude to summarize a pipeline decision in plain English. The core design pipeline (`run_full_pipeline`) runs entirely offline and doesn't need one.

```powershell
$env:ANTHROPIC_API_KEY = "your-key-here"
```

## Usage

```bash
python agent.py --gene "MKTIIALSYIFCLVFADYKDDD" --host "Escherichia coli"
```

This runs the full pipeline, prints a JSON summary of validation results and retry counts for each stage, and (on Windows) opens the generated plasmid map image.

## How the retry logic works

Every stage records a pass/fail validation result before moving on:

- **Optimization** retries with progressively broader codon strategies (max-frequency → balanced → harmonized) if GC content or codon adaptation index falls outside the target range.
- **Enzyme selection** starts with a small set of common cloning enzymes and expands to Biopython's full enzyme catalog if no compatible directional pair is found.
- **Primer design** retries locally first; if primer geometry still can't be satisfied, the agent treats this as an upstream problem, re-runs enzyme selection to get a new enzyme pair, and retries primer design against it — rather than failing the whole pipeline on a primer issue that was really caused by an earlier choice.

Every stage has a configurable retry budget (`max_retries_per_step`), and the pipeline raises a `PipelineFailureError` with a full trace of what was tried if a stage exhausts its retries without passing validation.

## Output

Running the pipeline produces:

- `output/plasmid_map.png` — an annotated circular plasmid map
- `output/plasmid_map.gb` — a standard GenBank file with the real construct sequence and annotated features

## Authors
* **Ryan Lei** - [Github Profile](https://github.com/rlei38641-coder)