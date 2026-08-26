#!/usr/bin/env python3
"""Test the fixed agent pipeline."""

import sys
import os
import json

output_file = os.path.join(os.path.dirname(__file__), 'test_fixed_results.txt')

with open(output_file, 'w', encoding='utf-8') as f:
    try:
        f.write("=== GenoPilot Pipeline Test ===\n\n")
        f.write("Step 1: Import GenoPilotAgent...\n")
        f.flush()
        
        from agent import GenoPilotAgent
        f.write("[OK] Agent imported successfully\n\n")
        f.flush()
        
        f.write("Step 2: Initialize agent...\n")
        agent = GenoPilotAgent(max_retries_per_step=3)
        f.write("[OK] Agent created with max_retries_per_step=3\n\n")
        f.flush()
        
        f.write("Step 3: Run pipeline...\n")
        f.write("  Sequence: ATGGCATAA (M + A + Stop)\n")
        f.write("  Organism: Escherichia coli\n\n")
        f.flush()
        
        state = agent.run_full_pipeline("ATGGCATAA", "Escherichia coli")
        
        f.write("[OK] Pipeline completed successfully!\n\n")
        f.write("Output Files:\n")
        f.write("  - Plasmid map: {}\n".format(state.plasmid_path))
        f.write("  - GenBank file: {}\n\n".format(state.plasmid_path.replace('.png', '.gb')))
        
        f.write("Validation Results:\n")
        f.write("  - Total steps: {}\n".format(len(state.validation_log)))
        f.write("  - All passed: {}\n".format(all(r.passed for r in state.validation_log)))
        f.write("  - Retry counts: {}\n\n".format(state.retry_counts))
        
        f.write("Step Details:\n")
        for i, result in enumerate(state.validation_log):
            f.write("\n  Step {}: {}\n".format(i+1, result.step_name))
            f.write("    Status: {}\n".format("PASSED" if result.passed else "FAILED"))
            if result.messages:
                f.write("    Messages: {}\n".format(result.messages))
            if result.metrics:
                f.write("    Metrics: {}\n".format(result.metrics))
        
        report = agent.aggregate_report(state)
        f.write("\n\nFinal Report:\n")
        f.write(json.dumps(report, indent=2, default=str))
        
        f.write("\n\n" + "="*50)
        f.write("\n[SUCCESS] Pipeline executed end-to-end!\n")
        f.write("="*50 + "\n")
        
    except Exception as e:
        import traceback
        f.write("\n" + "="*50 + "\n")
        f.write("[ERROR] {}: {}\n".format(type(e).__name__, str(e)))
        f.write("="*50 + "\n\n")
        f.write(traceback.format_exc())

print("Test results written to: {}".format(output_file))
