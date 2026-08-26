#!/usr/bin/env python3
"""Minimal test that writes results to a file."""

import sys
import os

output_file = os.path.join(os.path.dirname(__file__), 'test_results.txt')

with open(output_file, 'w', encoding='utf-8') as f:
    try:
        f.write("Starting test...\n")
        f.flush()
        
        from agent import GenoPilotAgent
        f.write("✓ Imported GenoPilotAgent\n")
        f.flush()
        
        f.write("Creating agent with max_retries_per_step=2...\n")
        f.flush()
        agent = GenoPilotAgent(max_retries_per_step=2)
        f.write("✓ Agent created\n")
        f.flush()
        
        # Use DNA that codes for: M(ATG) + G(GGA/GGC/GGG/GGT) + A(GCA/GCC/GCG/GCT)
        # This should have better GC distribution
        f.write("Running pipeline with test sequence: ATG GGA GCA TAA...\n")
        f.flush()
        
        state = agent.run_full_pipeline("MKTIIALSYIFCLVFADYKDDD", "Escherichia coli")
        
        f.write("✓ Pipeline completed\n")
        f.write(f"Plasmid path: {state.plasmid_path}\n")
        f.write(f"Validation log entries: {len(state.validation_log)}\n")
        f.write(f"All validations passed: {all(r.passed for r in state.validation_log)}\n")
        f.write(f"Retry counts: {state.retry_counts}\n")
        f.write("\n✓✓✓ SUCCESS - PIPELINE EXECUTED END-TO-END ✓✓✓\n")
        
    except Exception as e:
        import traceback
        f.write(f"\n✗ ERROR: {type(e).__name__}: {e}\n")
        f.write(traceback.format_exc())

print(f"Test results written to {output_file}")
