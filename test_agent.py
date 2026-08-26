#!/usr/bin/env python3
"""Quick test of the agent pipeline."""

import sys
sys.path.insert(0, '.')

import json
import traceback

try:
    from agent import GenoPilotAgent
    
    print("[TEST] GenoPilotAgent initialization...", flush=True)
    agent = GenoPilotAgent(max_retries_per_step=2)
    print("[PASS] Agent initialized", flush=True)
    
    print("\n[TEST] Pipeline with protein: MAGGV (mixed GC content)...", flush=True)
    # Alanine, Glycine, Valine have good GC content options
    state = agent.run_full_pipeline("MAGGVGGVGGV", "Escherichia coli")
    print(f"[PASS] Pipeline completed", flush=True)
    print(f"  Plasmid: {state.plasmid_path}", flush=True)
    print(f"  Validation steps: {len(state.validation_log)}", flush=True)
    print(f"  All passed: {all(r.passed for r in state.validation_log)}", flush=True)
    
    report = agent.aggregate_report(state)
    print(f"\n[REPORT]\n{json.dumps(report, default=str, indent=2)}", flush=True)
    print("\n[SUCCESS] Pipeline executed end-to-end successfully!", flush=True)
    
except Exception as e:
    print(f"\n[ERROR] {type(e).__name__}: {e}", flush=True)
    traceback.print_exc()
    sys.exit(1)
