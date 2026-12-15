#!/usr/bin/env python3
"""Helper functions for the combined EvoEF stability + binding mutation screening.

This module wraps the EvoEF command-line program (RepairStructure, BuildMutant,
ComputeStability, ComputeBinding) and contains the structure-handling logic used
to enumerate all single-point mutations of a protein or protein complex.

Design notes
------------
* EvoEF is always launched with an argument list (never through a shell), so
  paths containing spaces or shell metacharacters are safe.
* Every EvoEF call runs inside its own temporary directory.  Parallel workers
  therefore cannot overwrite each other's intermediate files, and cleanup is
  automatic, even when a call fails.
* A non-zero exit status, a timeout or an unparsable output raises
  ``EvoEFError``.  The screening script turns that into a per-mutation failure
  instead of aborting the whole run.
* A *calculation* is a tuple: ``("stability",)`` or ``("binding", group1,
  group2)``.  Each mutant is built once and every requested calculation is run
  on that single model.
* Only the 20 standard amino acids are screened.  Waters, ions, ligands,
  modified residues and residues with insertion codes are reported and skipped,
  rather than crashing the program.
"""

from __future__ import annotations

import glob
import logging
import os
import re
import shutil
import subprocess
import tempfile
from collections import Counter, OrderedDict
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from Bio.PDB import PDBParser

log = logging.getLogger("evoef_screening")

# One-letter codes in alphabetical order (the order used by Analysis.py).
AMINO_ACIDS: List[str] = list("ACDEFGHIKLMNPQRSTVWY")

AA_3TO1: Dict[str, str] = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}

# Protonation-state / disulfide names that are still the same amino acid.
RESNAME_ALIASES: Dict[str, str] = {
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS",
    "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
    "CYX": "CYS",
}


class EvoEFError(RuntimeError):
    """Raised when an EvoEF call fails or its output cannot be interpreted."""


# --------------------------------------------------------------------------
# Running EvoEF
# --------------------------------------------------------------------------
def resolve_executable(command: str) -> str:
    """Return the absolute path of the EvoEF executable.

    ``command`` may be a bare program name found on PATH or a path to the
    binary.  The path is made absolute because workers run EvoEF from
    temporary working directories.
    """
    path = shutil.which(command)
    if path is None:
        raise EvoEFError(
            f"EvoEF executable '{command}' was not found or is not executable. "
            "Install EvoEF and pass its location with --EvoEFSuffix."
        )
    return os.path.abspath(path)


def run_evoef(executable: str, arguments: Sequence[str], cwd: str,
              timeout: Optional[float] = None) -> str:
    """Run EvoEF without a shell and return its standard output."""
    cmd = [executable] + list(arguments)
    try:
        proc = subprocess.run(
            cmd, cwd=cwd, stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            encoding="utf-8", errors="replace", timeout=timeout,
        )
    except subprocess.TimeoutExpired as exc:
        raise EvoEFError(
            f"EvoEF timed out after {timeout} s ({' '.join(arguments)})") from exc
    except OSError as exc:
        raise EvoEFError(f"Could not launch EvoEF: {exc}") from exc

    if proc.returncode != 0:
        detail = (proc.stderr.strip() or proc.stdout.strip())[-500:]
        raise EvoEFError(
            f"EvoEF exited with status {proc.returncode} "
            f"({' '.join(arguments)}): {detail}")
    return proc.stdout


_TOTAL_RE = re.compile(
    r"^\s*Total\s*=\s*([-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?)",
    re.IGNORECASE | re.MULTILINE,
)


def parse_total_energy(output: str) -> float:
    """Extract the value of the first ``Total = <number>`` line of EvoEF output."""
    match = _TOTAL_RE.search(output)
    if match is None:
        raise EvoEFError("No 'Total = <value>' line found in the EvoEF output")
    return float(match.group(1))


def _single_match(directory: str, pattern: str, what: str) -> str:
    matches = sorted(glob.glob(os.path.join(directory, pattern)))
    if len(matches) != 1:
        raise EvoEFError(
            f"Expected exactly one {what} ({pattern}) but found {len(matches)}")
    return matches[0]


def repair_structure(executable: str, pdb_file: str, output_dir: str,
                     timeout: Optional[float] = None) -> str:
    """Run EvoEF RepairStructure and store ``<name>_Repair.pdb`` in ``output_dir``."""
    pdb_name = os.path.basename(pdb_file)
    with tempfile.TemporaryDirectory(prefix="evoef_repair_") as tmp:
        shutil.copyfile(pdb_file, os.path.join(tmp, pdb_name))
        run_evoef(executable,
                  ["--command=RepairStructure", f"--pdb={pdb_name}"],
                  tmp, timeout)
        repaired = _single_match(tmp, "*_Repair.pdb", "repaired structure")
        destination = os.path.join(output_dir, os.path.basename(repaired))
        shutil.copyfile(repaired, destination)
    return destination


Calculation = Tuple[str, ...]   # ("stability",) or ("binding", group1, group2)


def compute_stability(executable: str, pdb_name: str, cwd: str,
                      timeout: Optional[float] = None) -> float:
    """Total (stability) energy of a structure (EvoEF ComputeStability)."""
    output = run_evoef(
        executable, ["--command=ComputeStability", f"--pdb={pdb_name}"],
        cwd, timeout)
    return parse_total_energy(output)


def compute_binding(executable: str, pdb_name: str, group1: str, group2: str,
                    cwd: str, timeout: Optional[float] = None) -> float:
    """Binding energy between chain groups ``group1`` and ``group2`` (ComputeBinding)."""
    output = run_evoef(
        executable,
        ["--command=ComputeBinding", f"--split={group1},{group2}",
         f"--pdb={pdb_name}"],
        cwd, timeout)
    return parse_total_energy(output)


def run_calculation(executable: str, pdb_name: str, calculation: Calculation,
                    cwd: str, timeout: Optional[float] = None) -> float:
    """Run one calculation on ``pdb_name`` (a file name relative to ``cwd``)."""
    kind = calculation[0]
    if kind == "stability":
        return compute_stability(executable, pdb_name, cwd, timeout)
    if kind == "binding":
        return compute_binding(executable, pdb_name, calculation[1],
                               calculation[2], cwd, timeout)
    raise ValueError(f"Unknown calculation {calculation!r}")


def calculation_name(calculation: Calculation) -> str:
    """Human-readable name used in logs and the failure file."""
    if calculation[0] == "stability":
        return "stability"
    return f"binding {calculation[1]},{calculation[2]}"


def result_filename(calculation: Calculation) -> str:
    """Result file name; the prefixes are the ones ``3.Analysis/Analysis.py`` requires."""
    if calculation[0] == "stability":
        return "wt_mutant_stability_file.txt"
    return f"wt_mutant_binding_result_{calculation[1]}_{calculation[2]}.txt"


def compute_wild_type(executable: str, pdb_file: str,
                      calculations: Sequence[Calculation],
                      timeout: Optional[float] = None) -> Dict[Calculation, float]:
    """Run every calculation on an unmutated structure (copied to a scratch directory)."""
    pdb_name = os.path.basename(pdb_file)
    with tempfile.TemporaryDirectory(prefix="evoef_wt_") as tmp:
        shutil.copyfile(pdb_file, os.path.join(tmp, pdb_name))
        return {calc: run_calculation(executable, pdb_name, calc, tmp, timeout)
                for calc in calculations}


def evaluate_mutation(task: Tuple[str, str, Tuple[str, ...],
                                  Tuple[Calculation, ...], Optional[float]]
                      ) -> Tuple[str, Dict[Calculation, float], Dict[Calculation, str]]:
    """Worker: build one (possibly multi-chain) mutant, then run every calculation on it.

    ``task`` is ``(executable, repaired_pdb, mutation_tokens, calculations,
    timeout)``.  Returns ``(label, energies, errors)``, two dictionaries keyed by
    calculation; every requested calculation appears in exactly one of them.
    The function never raises, so one bad mutant cannot take down the whole
    multiprocessing pool.  If the mutant cannot be built, all calculations fail
    with that error; otherwise they succeed or fail independently.
    """
    executable, repaired_pdb, tokens, calculations, timeout = task
    label = ",".join(tokens)
    energies: Dict[Calculation, float] = {}
    errors: Dict[Calculation, str] = {}
    try:
        with tempfile.TemporaryDirectory(prefix="evoef_mut_") as tmp:
            pdb_name = os.path.basename(repaired_pdb)
            shutil.copyfile(repaired_pdb, os.path.join(tmp, pdb_name))
            with open(os.path.join(tmp, "mutation.txt"), "w") as handle:
                handle.write(label + ";\n")
            try:
                run_evoef(executable,
                          ["--command=BuildMutant", f"--pdb={pdb_name}",
                           "--mutant_file=mutation.txt"],
                          tmp, timeout)
                model = os.path.basename(
                    _single_match(tmp, "*_Model_0001.pdb", "mutant model"))
            except Exception as exc:  # noqa: BLE001 - reported per mutation
                message = f"{type(exc).__name__}: {exc}"
                return label, {}, {calc: message for calc in calculations}
            for calc in calculations:
                try:
                    energies[calc] = run_calculation(executable, model, calc,
                                                     tmp, timeout)
                except Exception as exc:  # noqa: BLE001 - reported per mutation
                    errors[calc] = f"{type(exc).__name__}: {exc}"
    except Exception as exc:  # noqa: BLE001 - e.g. scratch-directory problems
        message = f"{type(exc).__name__}: {exc}"
        return label, {}, {calc: message for calc in calculations}
    return label, energies, errors


# --------------------------------------------------------------------------
# Structure handling
# --------------------------------------------------------------------------
@dataclass(eq=False)
class ChainData:
    """Standard-amino-acid content of one chain."""

    chain_id: str
    residues: List[Tuple[str, int]]   # (one-letter code, residue number)
    center: np.ndarray                # geometric centre of the retained atoms

    @property
    def sequence(self) -> str:
        return "".join(aa for aa, _ in self.residues)


def read_chains(pdb_file: str) -> Tuple["OrderedDict[str, ChainData]", List[str]]:
    """Read the first model of ``pdb_file``.

    Returns ``(chains, all_chain_ids)``.  ``chains`` only holds chains that
    contain standard amino acids; ``all_chain_ids`` lists every chain ID in the
    file, which is what ``--split`` is validated against.
    """
    structure = PDBParser(QUIET=True).get_structure("complex", pdb_file)
    model = next(iter(structure))

    chains: "OrderedDict[str, ChainData]" = OrderedDict()
    all_ids: List[str] = []
    skipped: Counter = Counter()
    ambiguous: List[str] = []

    for chain in model:
        if not chain.id.strip():
            raise ValueError(
                "The structure contains a chain without a chain ID; "
                "EvoEF mutation files require one.")
        all_ids.append(chain.id)
        residues: List[Tuple[str, int]] = []
        coords: List[np.ndarray] = []

        # EvoEF mutation tokens (e.g. MC2D) carry no insertion code, so a residue
        # number that is shared with an inserted residue (2, 2A, ...) is ambiguous.
        # Every residue with such a number is excluded from the screening.
        icode_numbers = {r.id[1] for r in chain
                         if not r.id[0].strip() and r.id[2].strip()}

        for residue in chain:
            hetfield, number, icode = residue.id
            name = residue.get_resname().strip().upper()
            aa = AA_3TO1.get(RESNAME_ALIASES.get(name, name))
            if hetfield.strip() or aa is None:
                skipped[name] += 1          # water, ion, ligand, modified residue ...
                continue
            if number in icode_numbers:
                ambiguous.append(f"{chain.id}{number}{icode.strip()}")
                continue
            residues.append((aa, int(number)))
            coords.extend(atom.coord for atom in residue)

        if residues:
            chains[chain.id] = ChainData(chain.id, residues,
                                         np.mean(coords, axis=0))

    if skipped:
        summary = ", ".join(f"{k} x{v}" for k, v in sorted(skipped.items()))
        log.warning("Ignored non-standard / hetero residues: %s", summary)
    if ambiguous:
        log.warning("Ignored residues whose number is shared with an insertion-coded "
                    "residue (cannot be addressed by EvoEF): %s", ", ".join(ambiguous))
    if not chains:
        raise ValueError("No standard amino-acid chains were found in the structure")
    return chains, all_ids


def group_identical_chains(chains: "OrderedDict[str, ChainData]") -> List[List[str]]:
    """Group chains that have identical sequences (copies of the same molecule).

    Groups, and the chains inside each group, keep their order of first
    appearance in the PDB file.
    """
    groups: "OrderedDict[str, List[str]]" = OrderedDict()
    for chain_id, data in chains.items():
        groups.setdefault(data.sequence, []).append(chain_id)
    return list(groups.values())


def order_groups_by_proximity(chains: "OrderedDict[str, ChainData]",
                              groups: List[List[str]]) -> List[List[str]]:
    """Order the chains of every group so that index *k* is the copy closest to
    the *k*-th chain of the first group.

    This reproduces the chain order that ``Analysis.py`` uses to build its
    mutation labels, so that the two programs agree for hetero-oligomers.  If
    the nearest-centre pairing is not one-to-one, the PDB order is kept.
    """
    if not groups:
        return groups
    pivots = groups[0]
    ordered = [list(pivots)]
    for group in groups[1:]:
        if len(group) != len(pivots):
            ordered.append(list(group))
            continue
        paired = []
        for pivot in pivots:
            distances = [np.linalg.norm(chains[pivot].center - chains[c].center)
                         for c in group]
            paired.append(group[int(np.argmin(distances))])
        if sorted(paired) == sorted(group):
            ordered.append(paired)
        else:
            log.warning("Chains %s could not be paired one-to-one with chains %s; "
                        "keeping PDB order", ",".join(group), ",".join(pivots))
            ordered.append(list(group))
    return ordered


def build_mutations(chains: "OrderedDict[str, ChainData]",
                    groups: List[List[str]],
                    mutated_chains: Optional[Set[str]] = None
                    ) -> List[Tuple[str, ...]]:
    """Enumerate every single-point substitution.

    A mutation is a tuple of EvoEF tokens ``<WT><chain><number><MUT>``.  The
    same substitution is applied simultaneously at the equivalent position of
    every chain of a group of identical chains, restricted to
    ``mutated_chains`` when that is given.  Equivalent positions are matched
    by index in the chain sequence, using each chain's own residue numbers.
    """
    mutations: List[Tuple[str, ...]] = []
    for group in groups:
        selected = [c for c in group
                    if mutated_chains is None or c in mutated_chains]
        if not selected:
            continue
        reference = chains[group[0]]
        for position, (wild_type, _) in enumerate(reference.residues):
            for aa in AMINO_ACIDS:
                if aa == wild_type:
                    continue
                mutations.append(tuple(
                    f"{wild_type}{c}{chains[c].residues[position][1]}{aa}"
                    for c in selected))
    return mutations


def parse_split(split: str, all_chain_ids: Sequence[str]) -> Tuple[str, str]:
    """Validate ``--split`` (for example ``A,BC``) and return the two chain groups."""
    parts = [part.strip() for part in split.split(",")]
    if len(parts) != 2 or not all(parts):
        raise ValueError(
            "--split needs exactly two chain groups separated by a comma, e.g. 'A,BC'")
    group1, group2 = parts
    overlap = set(group1) & set(group2)
    if overlap:
        raise ValueError(
            f"Chain(s) {''.join(sorted(overlap))} appear on both sides of --split")
    unknown = (set(group1) | set(group2)) - set(all_chain_ids)
    if unknown:
        raise ValueError(
            f"Chain(s) {''.join(sorted(unknown))} given in --split are not in the "
            f"structure (available: {''.join(all_chain_ids)})")
    return group1, group2


def parse_mutated_chains(value: Optional[str],
                         chains: "OrderedDict[str, ChainData]") -> Optional[Set[str]]:
    """Validate ``--MutChain`` (for example ``A,B``); ``None`` means all chains."""
    if value is None:
        return None
    selected = {c.strip() for c in value.split(",") if c.strip()}
    unknown = selected - set(chains)
    if not selected or unknown:
        raise ValueError(
            f"--MutChain refers to unknown chain(s) {','.join(sorted(unknown)) or value}; "
            f"protein chains in the structure: {','.join(chains)}")
    return selected


def default_cpu_count() -> int:
    """CPUs available to this process (honours affinity masks on clusters)."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except AttributeError:  # macOS / Windows
        return max(1, os.cpu_count() or 1)
