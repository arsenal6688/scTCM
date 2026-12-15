# -*- coding: utf-8 -*-
"""Print the commands for running the QSYQ validation from the repository root."""
from __future__ import annotations


def main() -> None:
    root = "results"
    print("=== QSYQ donor-aware Consensus validation steps ===")
    print("Run all commands from the repository root.")
    print("")
    print("Step 1. Remove stale outputs and recreate the result directory:")
    print(f"rm -rf {root}")
    print(f"mkdir -p {root}")
    print("")
    print("Step 2. Validate the fixed 49-background, 50-total-formula mixed screen:")
    print("python sctcm/scripts/validate_qsyq_distant_candidate_screen.py")
    print("")
    print("Step 3. Run focused QSYQ tests before expensive scoring:")
    print("python -m unittest discover -s sctcm/tests -p 'test_qsyq_*.py'")
    print("")
    print("Step 4. Build the shared BATMAN herb target library once:")
    print(
        "python -c \"from sctcm.validation.batman_target_library import "
        "ensure_batman_herb_pkl; from sctcm.validation.formula_benchmark_panel "
        "import DEFAULT_BATMAN_HERB_PKL; "
        "ensure_batman_herb_pkl(DEFAULT_BATMAN_HERB_PKL)\""
    )
    print("")
    print("Step 5. Start independent Major and whole-QSYQ subtype jobs in parallel:")
    print(f"nohup python sctcm/scripts/run_qsyq_target_library_ab.py --dataset major > {root}/qsyq_target_library_ab_major.log 2>&1 &")
    print(f"nohup python sctcm/scripts/run_qsyq_target_library_ab.py --dataset macrophage > {root}/qsyq_target_library_ab_macrophage.log 2>&1 &")
    print("")
    print("Step 6. Check the two jobs separately:")
    print("jobs -l")
    print(f"tail -n 100 {root}/qsyq_target_library_ab_major.log")
    print(f"tail -n 100 {root}/qsyq_target_library_ab_macrophage.log")
    print("")
    print("Step 7. Only after both logs end in [DONE], start broad pathway enrichment:")
    print(f"nohup python sctcm/scripts/run_qsyq_consensus_inflammation_validation.py > {root}/qsyq_consensus_inflammation.log 2>&1 &")
    print("")
    print("Step 8. Check mechanism validation:")
    print(f"tail -n 100 {root}/qsyq_consensus_inflammation.log")
    print("")
    print("Step 9. Build the three-level table and summary figure in the foreground:")
    print("python sctcm/scripts/summarize_qsyq_consensus_validation.py")


if __name__ == "__main__":
    main()
