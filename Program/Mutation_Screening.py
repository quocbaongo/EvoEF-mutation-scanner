#!/usr/bin/env python3
"""Massive single-point mutation screening with the EvoEF physical energy
function: protein stability (total energy), protein-protein binding energy, or
both in one run.

Each mutant is built only once (BuildMutant) and every requested energy is
computed on that same model, so ``--mode both`` costs far less than running a
stability screening and a binding screening one after the other.

Workflow
--------
1. Repair the input structure with EvoEF (RepairStructure).
2. Compute the wild-type energies (ComputeStability and/or ComputeBinding).
3. For every position and every substitution, build the mutant and compute the
   requested energies, in parallel.
4. Write one result file per calculation, in the formats read by
   ``3.Analysis/Analysis.py``:

   * ``wt_mutant_stability_file.txt``
   * ``wt_mutant_binding_result_<group1>_<group2>.txt``  (one per --split)

   ::

       Wild-type 101.16
       FA41A 101.10
       AA1D,AB1D 98.25        (identical chains are mutated together)

In an oligomer, a substitution is applied simultaneously to the equivalent
position of every identical chain unless ``--MutChain`` restricts it.

Exit status: 0 = everything computed, 1 = fatal error, 2 = some calculations
failed (the successful results are still written; failures go to
``failed_mutations.txt``), 130 = interrupted.
"""

from __future__ import annotations

import argparse
import logging
import multiprocessing as mp
import os
import sys
from typing import List, Optional

from function import (
    EvoEFError,
    build_mutations,
    calculation_name,
    compute_wild_type,
    default_cpu_count,
    evaluate_mutation,
    group_identical_chains,
    order_groups_by_proximity,
    parse_mutated_chains,
    parse_split,
    read_chains,
    repair_structure,
    resolve_executable,
    result_filename,
)

log = logging.getLogger("evoef_screening")

MAX_LOGGED_FAILURES = 10
FAILURE_NAME = "failed_mutations.txt"


def existing_file(path: str) -> str:
    if not os.path.isfile(path):
        raise argparse.ArgumentTypeError(f"{path} does not exist or is not a file")
    return path


def positive_int(text: str) -> int:
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError("must be >= 1")
    return value


def non_negative_float(text: str) -> float:
    value = float(text)
    if value < 0:
        raise argparse.ArgumentTypeError("must be >= 0")
    return value


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Automatic workflow to screen the change in stability "
                    "(total energy) and/or protein-protein binding energy upon "
                    "single amino-acid substitutions using the EvoDesign physical "
                    "energy function (EvoEF). In an oligomeric structure a "
                    "substitution is applied to all identical chains "
                    "simultaneously.")
    parser.add_argument("--mode", choices=("stability", "binding", "both"),
                        default="both",
                        help="Which energies to compute (default: both). "
                             "'binding' and 'both' need at least one --split.")
    parser.add_argument("--EvoEFSuffix", default="EvoEF",
                        help="EvoEF executable: a name found on PATH or the path "
                             "to the binary (default: EvoEF)")
    parser.add_argument("--PDBFile", required=True, type=existing_file,
                        help="A protein or protein-protein complex structure in "
                             "PDB format")
    parser.add_argument("--split", action="append", default=[],
                        help="Two chain groups separated by a comma, e.g. 'A,BC' = "
                             "binding energy between chain A and chains B+C. May be "
                             "given several times to screen several interfaces in "
                             "one run.")
    parser.add_argument("--MutChain", default=None,
                        help="Comma-separated chain IDs to mutate (default: all). "
                             "Identical chains that are all listed are mutated "
                             "simultaneously ('A,B' on a homodimer = both copies "
                             "together); a single listed copy ('A') is mutated alone.")
    parser.add_argument("--cpus", type=positive_int, default=default_cpu_count(),
                        help="Number of parallel EvoEF processes (default: all "
                             "CPUs available to this process)")
    parser.add_argument("--timeout", type=non_negative_float, default=1800.0,
                        help="Time limit in seconds for each EvoEF call; 0 disables "
                             "it (default: 1800)")
    parser.add_argument("--outdir", default=".",
                        help="Directory for the result files (default: current "
                             "directory)")
    parser.add_argument("--verbose", action="store_true", help="Debug logging")
    args = parser.parse_args(argv)

    if args.mode in ("binding", "both") and not args.split:
        parser.error(f"--mode {args.mode} needs at least one --split "
                     "(use --mode stability to skip the binding screening)")
    if args.mode == "stability" and args.split:
        parser.error("--split is only used with --mode binding or both")
    return args


def main(argv: Optional[List[str]] = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    timeout = args.timeout or None
    pdb_file = os.path.abspath(args.PDBFile)
    outdir = os.path.abspath(args.outdir)

    try:
        executable = resolve_executable(args.EvoEFSuffix)
        os.makedirs(outdir, exist_ok=True)

        # 1. Repair the starting structure.
        log.info("Repairing %s with EvoEF", os.path.basename(pdb_file))
        repaired = repair_structure(executable, pdb_file, outdir, timeout)

        # 2. Inspect the repaired structure and validate the user input.
        chains, all_chain_ids = read_chains(repaired)
        mutated_chains = parse_mutated_chains(args.MutChain, chains)

        calculations = []
        if args.mode in ("stability", "both"):
            calculations.append(("stability",))
        if args.mode in ("binding", "both"):
            for split in args.split:
                group1, group2 = parse_split(split, all_chain_ids)
                if ("binding", group1, group2) not in calculations:
                    calculations.append(("binding", group1, group2))
        calculations = tuple(calculations)

        groups = order_groups_by_proximity(chains, group_identical_chains(chains))
        for group in groups:
            log.info("Molecule with %d chain(s) %s, %d residues",
                     len(group), ",".join(group), len(chains[group[0]].residues))
        mutations = build_mutations(chains, groups, mutated_chains)
        if not mutations:
            raise ValueError("The chain selection leaves nothing to mutate")

        # 3. Wild-type references.
        wild_type = compute_wild_type(executable, repaired, calculations, timeout)
        for calc in calculations:
            log.info("Wild-type %s energy: %.2f", calculation_name(calc),
                     wild_type[calc])
    except (EvoEFError, ValueError, OSError) as exc:
        log.error("%s", exc)
        return 1

    # 4. Screen all mutants in parallel.
    tasks = [(executable, repaired, tokens, calculations, timeout)
             for tokens in mutations]
    workers = min(args.cpus, len(tasks))
    chunksize = max(1, len(tasks) // (workers * 4))
    log.info("Screening %d mutations (%s) on %d process(es)", len(tasks),
             "; ".join(calculation_name(c) for c in calculations), workers)

    energies = {calc: {} for calc in calculations}
    failures = {}                       # (label, calculation) -> reason
    report_every = max(1, len(tasks) // 10)
    try:
        with mp.Pool(workers) as pool:
            for done, (label, got, errors) in enumerate(
                    pool.imap_unordered(evaluate_mutation, tasks, chunksize), 1):
                for calc, energy in got.items():
                    energies[calc][label] = energy
                for calc, error in errors.items():
                    failures[(label, calc)] = error
                    if len(failures) <= MAX_LOGGED_FAILURES:
                        log.warning("Mutation %s (%s) failed: %s", label,
                                    calculation_name(calc), error)
                    elif len(failures) == MAX_LOGGED_FAILURES + 1:
                        log.warning("Further failures are only listed in the "
                                    "failure file")
                if done % report_every == 0 or done == len(tasks):
                    log.info("%d/%d mutations done", done, len(tasks))
    except KeyboardInterrupt:
        log.error("Interrupted; no result file was written")
        return 130

    # 5. Write the results once, in a deterministic order.
    for calc in calculations:
        result_file = os.path.join(outdir, result_filename(calc))
        with open(result_file, "w") as handle:
            handle.write(f"Wild-type {wild_type[calc]:.2f}\n")
            for tokens in mutations:
                label = ",".join(tokens)
                if label in energies[calc]:
                    handle.write(f"{label} {energies[calc][label]:.2f}\n")
        log.info("Wrote %d %s energies to %s", len(energies[calc]),
                 calculation_name(calc), result_file)

    failure_file = os.path.join(outdir, FAILURE_NAME)
    if failures:
        with open(failure_file, "w") as handle:
            for tokens in mutations:
                label = ",".join(tokens)
                for calc in calculations:
                    if (label, calc) in failures:
                        handle.write(f"{label}\t{calculation_name(calc)}\t"
                                     f"{failures[(label, calc)]}\n")
        log.error("%d calculation(s) failed; see %s", len(failures), failure_file)
        return 2
    if os.path.exists(failure_file):
        os.remove(failure_file)       # stale file from an earlier, partly failed run
    return 0


if __name__ == "__main__":
    sys.exit(main())
