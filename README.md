# Automated mutation screening with EvoEF
<br>
<p align="center">
  <a href="https://quocbaongo.github.io/EvoEF-mutation-scanner/">
    <img src="CaseStudy_leptin_mutation_screening/interactive_viewer.png" width="900"
         alt="Interactive viewer: Leptin mutational landscape (left) linked to its 3D structure (right)">
  </a>
</p>
<p align="center">
  <b><a href="https://quocbaongo.github.io/Leptin_mutation_screening_outcome/">▶ Try the live interactive demo</a></b><br>
  Interactive viewer: Leptin mutational landscape (left) linked to its 3D structure (right)<br>
  Click a row or cell of the heatmap and the residue is highlighted in the 3D structure.
</p>

<br>
<p align="center">
  <a href="https://quocbaongo.github.io/EvoEF-mutation-scanner/">
    <img src="CaseStudy_leptin_mutation_screening/Antibody_screening.png" width="900">
  </a>
</p>
<p align="center">
  <b><a href="https://quocbaongo.github.io/Hemagglutinin_Antibody_mutation_screening">▶ Try the live interactive demo</a></b><br>
  Interactive viewer: Antibody mutational landscape, which indicates the interaction hotspots between Antibody and Hemagglutinin
</p>
<br>

**EvoEF (EvoDesign physical Energy Function)** is a physical energy function that was developed for de novo protein sequence design given a protein backbone scaffold. The energy function can be specifically used to assess the impact of mutations on protein structural stability and protein-protein binding energy. The first version of the energy function can be found [here](https://github.com/tommyhuangthu/EvoEF), and the second version can be found [here](https://github.com/tommyhuangthu/EvoEF2).

When utilizing EvoEF to screen the effects of mutations on protein stability and binding energy, users must follow the following procedure:

  1. Introducing mutations into the wild-type (WT) protein.
  2. Computing the energies of both the WT and mutant (MT) proteins.
  3. Comparing the differences.

Strictly following the demonstrated procedure for every single point mutation can be highly impractical and exhaustive when performing large-scale mutation screening. To address this challenge, we developed a Python-based program to automatically screen all the possible single-point mutations on a protein structure to evaluate their effects on protein stability, on the interaction energy with biological partners, or on both in a single run. Each mutant is built only once and all requested energies are computed on it. A second script turns the raw energies into ΔΔG tables, a mutational-landscape heatmap, a 3D map of the results and an interactive viewer that links the heatmap to the structure. For instance, screening all the possible single-point mutations on leptin protein structure (146 amino acids, resulting in 2774 mutation possibilities) using 128 CPUs in parallel takes less than 30 seconds to complete.

**Important note**

  1. Our program provides an automated workflow utilizing the EvoEF program as an energy function to evaluate mutation effects on protein function. The validation of this energy function can be found in the original publications ([here for EvoEF](https://pmc.ncbi.nlm.nih.gov/articles/PMC6589126/) and [here for EvoEF2](https://academic.oup.com/bioinformatics/article/36/4/1135/5582267)). To use our automated mutation screening program, users must install the EvoEF program, and the installation instructions are available on their respective GitHub repositories.
  2. When introducing mutation possibilities on multimeric protein structures, such as viral glycoproteins SARS-CoV-2, our developed program applies each mutation possibility to the same amino acids in all monomers of the multimeric proteins, unless specified otherwise using the **--MutChain** flag (see [Multimeric proteins](#multimeric-proteins)).
  3. Only the 20 standard amino acids are screened. Waters, ions, ligands, modified residues and residues sharing their number with an insertion-coded residue are reported and skipped.
  4. ΔΔG = E(mutant) − E(wild-type) in kcal/mol unit. A positive ΔΔG is detrimental (destabilising, or weaker binding), a negative ΔΔG is beneficial (stabilising, or tighter binding). EvoEF is a fast empirical function, so we recommend reading the results by rank and sign rather than as exact values.

## Installation

  * Python ≥ 3.8 and `pip install biopython numpy matplotlib`
  * A working [EvoEF](https://github.com/tommyhuangthu/EvoEF) or [EvoEF2](https://github.com/tommyhuangthu/EvoEF2) binary (pass its location with `--EvoEFSuffix`)
  * Clone this repository; the scripts are in [`Program/`](Program) (`function.py` must stay next to them)

## Usage

**1. Screening** – [`Mutation_Screening.py`](Program/Mutation_Screening.py)

```bash
# stability + binding between chain A and chains B+C (default mode: both)
python Program/Mutation_Screening.py --EvoEFSuffix /path/to/EvoEF --PDBFile complex.pdb --split A,BC --outdir results

# several interfaces in one run
python Program/Mutation_Screening.py --PDBFile complex.pdb --split A,BC --split AB,C

# stability only (no --split needed)
python Program/Mutation_Screening.py --PDBFile protein.pdb --mode stability
```

| Option | Meaning |
|---|---|
| `--PDBFile` | structure of the protein or complex (required) |
| `--mode` | `stability`, `binding` or `both` (default). `binding`/`both` need at least one `--split` |
| `--split` | two chain groups, e.g. `A,BC` = chain A versus chains B+C; can be repeated |
| `--MutChain` | chains to mutate (default: all). Identical chains that are all listed are mutated together |
| `--EvoEFSuffix` | EvoEF executable (name on PATH or full path; default `EvoEF`) |
| `--cpus` | parallel EvoEF processes (default: all CPUs available) |
| `--timeout` | seconds allowed per EvoEF call, 0 = unlimited (default 1800) |
| `--outdir` | output directory (default `.`) |

It writes `wt_mutant_stability_file.txt` and/or `wt_mutant_binding_result_<group1>_<group2>.txt` (raw EvoEF energies of the wild type and of every mutant), the repaired structure `<name>_Repair.pdb`, and, only if something failed, `failed_mutations.txt`. A failed mutant never stops the run; the exit status is 2 in that case.

**2. Analysis** – [`Analyze_Results.py`](Program/Analyze_Results.py)

```bash
python Program/Analyze_Results.py --PDBFile results/complex_Repair.pdb \
       --EnergyInput results/wt_mutant_stability_file.txt results/wt_mutant_binding_result_A_BC.txt \
       --output analysis.zip
```

The archive contains, for every energy file (`<tag>` is `stability` or `binding_<group1>_<group2>`):

| File | Content |
|---|---|
| `ddG_<tag>.txt` | ΔΔG = E(mutant) − E(wild-type) for every mutation |
| `ddG_matrix_<tag>.csv` | matrix with the residues as rows and the mutated amino acids as columns (each cell is a ΔΔG) |
| `ddG_heatmap_<tag>.png` | mutational-landscape heatmap |
| `ddG_<tag>_bfactor.pdb`, `view_<tag>.pml` | per-residue ΔΔG summary stored in the B-factor column, with a PyMOL script that colors the structure (blue = stabilising, red = destabilising, grey = not screened) |
| `residue_summary_<tag>.csv` | mean, median, minimum and maximum ΔΔG per residue |
| `interactive_viewer.html` | heatmap and 3D structure side by side |

The analysis delivers **one file**, `analysis.zip` (or the path given with `--output`; `.zip` is added if missing), and nothing else: everything is created in a temporary folder and only the finished, verified archive is written. It unpacks into a single folder named after the archive. Unzip it before opening `interactive_viewer.html`; the page and the PyMOL scripts need the files next to each other. An existing archive is replaced only when the new one is complete.

Useful options: `--metric {mean,median,min,max}` (per-residue summary used for the 3D colours), `--clip` (colour range in energy units, default 5; steric clashes can reach tens or hundreds), `--unit` (unit label in figures, default `EvoEF units`), `--hotspot`, `--per-row`, `--no-png`. The interactive viewer loads 3Dmol.js from a CDN; add `--embed-3dmol 3Dmol-min.js` to make the page fully self-contained.

### Multimeric proteins

Identical chains are treated as one molecule. Because a mutation is applied to all copies at once, there is one ΔΔG per position and substitution: the matrix, the heatmap and the viewer have **one row per position of the molecule**, labelled with all of its copies (for example `Y61 (A61;B61;C61)`), and the value is written to every copy in the 3D outputs. Chains of different sequences (for example HA1 and HA2 of hemagglutinin) form separate blocks. Copies may be numbered differently. With `--MutChain A` only one copy is mutated.

## Case study: Large-scale mutation screening on leptin protein

Below is a case study of investigating the effect of all possible single point mutations on the structural stability of a human hormone called leptin. The amino acid sequence length of the protein is 146, which results in a total of 2774 possibilities for single-point mutations (19 possibilities per amino acid).

<p align="center">
  <img src="CaseStudy_leptin_mutation_screening/LeptinStructure.png">
  <br><em><strong>Fig. 1.</strong> Illustration of leptin protein structure</em>
</p>
<br>

Screening (requires EvoEF):

```bash
python Program/Mutation_Screening.py --mode stability --EvoEFSuffix /path/to/EvoEF \
       --PDBFile CaseStudy_leptin_mutation_screening/Leptin_structure_noH.pdb --outdir leptin_results
```

The outcome is a text file, [wt_mutant_stability_file.txt](https://github.com/quocbaongo/EvoEF-mutation-scanner/blob/main/CaseStudy_leptin_mutation_screening/wt_mutant_stability_file.txt), containing the raw stability energy in EvoEF units for each WT and MT leptin structure. The follow-up analysis can then be performed:

```bash
python Program/Analyze_Results.py --PDBFile CaseStudy_leptin_mutation_screening/Leptin_structure_noH.pdb \
       --EnergyInput CaseStudy_leptin_mutation_screening/wt_mutant_stability_file.txt --output leptin_analysis.zip
```

Unzip `leptin_analysis.zip` and open `leptin_analysis/interactive_viewer.html` in a browser.

### Results

**[▶ Explore the result interactively](https://quocbaongo.github.io/Leptin_mutation_screening_outcome/)** (Fig. 2).
Click any cell of the heatmap to see the substitution in the structure; hover to read its ΔΔG.

<p align="center">
  <a href="https://quocbaongo.github.io/Automated_mutation_screening_with_EvoEF/">
    <img src="CaseStudy_leptin_mutation_screening/interactive_viewer.png" width="900">
  </a>
  <br><em><strong>Fig. 2</strong> Interactive viewer (<a href="https://github.com/quocbaongo/EvoEF-mutation-scanner/blob/main/CaseStudy_leptin_mutation_screening/interactive_viewer.html"><code>interactive_viewer.html</code></a>): the ΔΔG matrix of leptin linked to its structure. Selected: Y61→D, ΔΔG = 3.97 kcal/mol</em>
</p>

<br>

<p align="center">
  <img src="CaseStudy_leptin_mutation_screening/leptin_heatmap.png" width="900">
  <br><em><strong>Fig. 3.</strong> Mutational landscape (<a href="https://github.com/quocbaongo/EvoEF-mutation-scanner/blob/main/CaseStudy_leptin_mutation_screening/leptin_heatmap.png"><code>ddG_heatmap_stability.png</code></a>): the dot marks the wild-type residue, rows are the mutant amino acids</em>
</p>
