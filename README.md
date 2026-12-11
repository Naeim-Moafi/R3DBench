<h1>
  <img src="logo/r3dbench_logo.png" alt="R3DBench logo" width="80" align="absmiddle">
  R3DBench
</h1>

# Benchmarking Pipeline for RNA/DNA Structure Predictions

This repository contains a benchmarking pipeline for comparing predicted RNA/DNA structures against native/reference structures. It is designed to help you evaluate whether predicted 3D structures reproduce the native structure and its secondary-structure/contact pattern.

The pipeline can be used by wet-lab researchers who only want to run the analysis from the command line, and also by programmers who want to call the pipeline classes/functions from Python code.

---

# Table of Contents

- [1. What this program does](#1-what-this-program-does)
- [2. Main files in this repository](#2-main-files-in-this-repository)
- [3. Input files expected by the pipeline](#3-input-files-expected-by-the-pipeline)
  - [Important naming rule](#important-naming-rule)
- [4. Installation for non-programmers](#4-installation-for-non-programmers)
  - [Step 1: Go to the project folder](#step-1-go-to-the-project-folder)
  - [Step 2: Install Python packages](#step-2-install-python-packages)
  - [Step 3: Install a C++ compiler](#step-3-install-a-c-compiler)
  - [Step 4: Build the C/C++ libraries](#step-4-build-the-cc-libraries)
- [5. Basic run examples](#5-basic-run-examples)
  - [Example A: RNA structures (default mode)](#example-a-rna-structures-default-mode)
  - [Example B: DNA structures (default mode)](#example-b-dna-structures-default-mode)
  - [Example C: RNA or DNA with permutation mode](#example-c-rna-or-dna-with-permutation-mode)
- [6. Meaning of command-line options](#6-meaning-of-command-line-options)
- [7. What permutation mode means](#7-what-permutation-mode-means)
- [8. Output files and folders](#8-output-files-and-folders)
  - [Failure log naming](#failure-log-naming)
- [9. Understanding the final results table](#9-understanding-the-final-results-table)
  - [RMSD](#rmsd)
  - [TM-score](#tm-score)
  - [MCC can](#mcc-can)
  - [MCC noncan](#mcc-noncan)
  - [MCC all](#mcc-all)
  - [What does `-` mean?](#what-does--mean)
- [10. Progress bars](#10-progress-bars)
- [11. Common problems and solutions](#11-common-problems-and-solutions)
  - [Problem: libraries directory not found](#problem-libraries-directory-not-found)
  - [Problem: Permission denied](#problem-permission-denied)
  - [Problem: No such file or directory](#problem-no-such-file-or-directory-for-a-library-executable)
  - [Problem: USalign binary not found](#problem-usalign-binary-not-found)
  - [Problem: ClaRNA crashes with AssertionError](#problem-clarna-crashes-with-assertionerror)
  - [Problem: NMR structures have many models](#problem-nmr-structures-have-many-models)
  - [Problem: final table contains many `-` values](#problem-final-table-contains-many--values)
- [12. Recommended workflow for wet-lab users](#12-recommended-workflow-for-wet-lab-users)
  - [Step 1: Prepare folders](#step-1-prepare-folders)
  - [Step 2: Enter the pipeline folder](#step-2-enter-the-pipeline-folder)
  - [Step 3: Build tools once](#step-3-build-tools-once)
  - [Step 4: Run the benchmark](#step-4-run-the-benchmark)
  - [Step 5: Open the final result table](#step-5-open-the-final-result-table)
  - [Step 6: Check failures only if needed](#step-6-check-failures-only-if-needed)
- [13. Developer usage: using the pipeline from Python](#13-developer-usage-using-the-pipeline-from-python)
  - [Run the full comparison from Python](#run-the-full-comparison-from-python)
  - [Process only RNA structures](#process-only-rna-structures)
  - [Process only DNA structures](#process-only-dna-structures)
- [14. Important classes and methods for programmers](#14-important-classes-and-methods-for-programmers)
  - [`Comparing`](#comparing)
  - [`RNAStructure`](#rnastructure)
  - [`DNAStructure`](#dnastructure)
  - [Utility functions](#utility-functions)
- [15. How failures are handled internally](#15-how-failures-are-handled-internally)
- [16. Notes for HPC/cluster users](#16-notes-for-hpccluster-users)
- [17. Checklist before running](#17-checklist-before-running)
- [18. Minimal test command](#18-minimal-test-command)
- [19. Contact and maintenance notes](#19-contact-and-maintenance-notes)
- [20. Python Dependencies](#20-python-dependencies)
  - [Install all dependencies](#install-all-dependencies)
  - [Required Packages](#required-packages)
  - [Conda Installation](#conda-installation)
  - [requirements.txt](#requirementstxt)
  - [Verify Installation](#verify-installation)

---

## 1. What this program does

For each native PDB structure and each matching predicted/model PDB structure, the pipeline can:

1. Read native/reference PDB files.
2. Read predicted/model/cluster PDB files.
3. If the structures are DNA, convert them to RNA-like PDB files using the included `DNA2RNA` tool.
4. Run ClaRNA to detect base-pairing and stacking interactions.
5. Parse ClaRNA output into secondary-structure/contact files.
6. Superimpose native and predicted structures with **USalign** to get RMSD and **TM-score**.
7. Optionally (with `--per`) calculate RMSD over all chain/permutation possibilities, select the minimum-RMSD model, and compute a chain-mapping (permutation-aware) TM-score.
8. Calculate similarity scores (MCC) between native and predicted contact/secondary-structure patterns.
9. Write a final CSV table containing RMSD, TM-score and MCC values for up to 5 models per native structure.
10. Continue running if some structures fail, write failures to a log file, and write `-` in the final result table when information is missing.

In simple terms: **you give the program native structures and predicted structures; it produces a table telling you how close the predictions are to the native structures.**

---

## 2. Main files in this repository

| File or folder | Purpose |
|---|---|
| `CompareStructurs.py` | Main command-line program. Most users run this file. |
| `Comparing.py` | High-level orchestration class that coordinates the whole benchmark. |
| `DNAStructures.py` | Functions/classes for DNA inputs, including DNA-to-RNA conversion. |
| `RNAStructures.py` | Functions/classes for RNA inputs. |
| `benchmarking_utils.py` | Shared helper functions: running external commands, creating directories, progress bars. |
| `setup_libraries.sh` | Builds the C/C++ tools inside `libraries/`. Run this before the first benchmark. |
| `libraries/` | External/helper tools used by the pipeline: ClaRNA, DNA2RNA, USalign, RMSD tools, SimScore tools, parsers. |
| `libraries/USalign/` | USalign source and binary, used for RMSD and TM-score. Built by `setup_libraries.sh`. |
| `logo/` | Project logo. |
| `Results/` | Default output directory created by the pipeline. |
| `finalResults.csv` | Default final results table. |

---

## 3. Input files expected by the pipeline

You need two folders:

1. A folder containing native/reference PDB files.
2. A folder containing predicted/model/cluster PDB files.

Example:

```text
project/
├── native/
│   ├── 103d.pdb
│   ├── 104d.pdb
│   └── 105d.pdb
│
├── clusters/
│   ├── 103d_clust01.pdb
│   ├── 103d_clust02.pdb
│   ├── 104d_clust01.pdb
│   └── 105d_clust01.pdb
│
├── CompareStructurs.py
├── Comparing.py
├── DNAStructures.py
├── RNAStructures.py
├── benchmarking_utils.py
└── libraries/
```

### Important naming rule

The first 4 characters of each predicted/model PDB filename must match the native PDB ID.

For example:

```text
native/103d.pdb
clusters/103d_clust01.pdb
clusters/103d_clust02.pdb
```

These match because all start with `103d`.

This file would **not** match:

```text
clusters/my_prediction_for_103d.pdb
```

because the first 4 characters are `my_p`, not `103d`.

> **DNA note:** the `DNA2RNA` tool writes temporary `*_new.pdb` and `*_RNA.pdb` files next to the input PDBs before they are moved into the output folder, so the native and cluster folders must be writable.

---

## 4. Installation for non-programmers

These steps assume Linux, because the bundled C/C++ tools and shell scripts are Linux-style. The same steps are usually valid on HPC clusters.

### Step 1: Go to the project folder

Open a terminal and move into the folder containing the pipeline:

```bash
cd /path/to/benchmarking_pipeline
```

### Step 2: Install Python packages

The pipeline uses Python 3 (3.8 or newer). Install all required packages (full list in [section 20](#20-python-dependencies)):

```bash
pip install colorama tqdm numpy scipy biopython networkx simplejson pandas openpyxl requests
```

`colorama` is required (it is imported by `benchmarking_utils.py`). `tqdm` is used for progress bars; if it is not installed, the pipeline still runs but shows plain step names instead of progress bars. The other packages are used by ClaRNA and helper scripts.

### Step 3: Install a C++ compiler

The external tools in `libraries/` need to be compiled. On Ubuntu/Debian:

```bash
sudo apt-get update
sudo apt-get install build-essential g++ make
```

On a cluster, you may need something like:

```bash
module load gcc
```

The exact module command depends on your cluster.

### Step 4: Build the C/C++ libraries

Run:

```bash
bash setup_libraries.sh
```

This builds all Makefile-based tools under `libraries/`:

| Tool | Executable |
|---|---|
| `libraries/RMSDwithAllPermutations` | `RMSDwithAllPermutations` |
| `libraries/1D2DSimScore/2D_01` | `2D_01` |
| `libraries/1D2DSimScore/2D_N` | `2D_N` |
| `libraries/ExtractSeqFromPDB` | `extractSeqFromPDB` |
| `libraries/DNA2RNA` | `DNA2RNA_pdb` |
| `libraries/Parser_libraries_2/SS_consensus` | `find_SS_consensus` |
| `libraries/USalign` | `USalign` |

The `1D2DSimScore` tools need a C++20 compiler (the script prefers `g++-13`, `g++-12` or `g++-11` when available); the others need C++17.

If you want to rebuild everything cleanly:

```bash
bash setup_libraries.sh --clean
```

If you want faster compilation using 8 CPU cores:

```bash
bash setup_libraries.sh --jobs 8
```

If you want the setup to stop at the first error:

```bash
bash setup_libraries.sh --stop-on-error
```

If you only want to remove build products:

```bash
bash setup_libraries.sh --clean-only
```

Build logs are written to:

```text
build_logs/
```

If setup fails, open the relevant log file in `build_logs/` and check the compiler error.

---

## 5. Basic run examples

Permutation mode is **off by default**. Add `--per` to turn it on.

### Example A: RNA structures (default mode)

```bash
python3 CompareStructurs.py \
  --pdbDirectory native \
  --clusterDirectory clusters \
  --typeOfStructures RNA \
  --outputPath Results \
  --finalResults finalResults.csv
```

### Example B: DNA structures (default mode)

```bash
python3 CompareStructurs.py \
  --pdbDirectory native \
  --clusterDirectory clusters \
  --typeOfStructures DNA \
  --outputPath Results \
  --finalResults finalResults.csv
```

### Example C: RNA or DNA with permutation mode

Use this when chains or equivalent residues may be ordered differently in native and predicted structures:

```bash
python3 CompareStructurs.py \
  --pdbDirectory native \
  --clusterDirectory clusters \
  --typeOfStructures DNA \
  --per \
  --outputPath Results \
  --finalResults finalResults.csv
```

---

## 6. Meaning of command-line options

| Option | Required? | Example | Meaning |
|---|---:|---|---|
| `--pdbDirectory` | Yes | `native` | Folder containing native/reference PDB files. |
| `--clusterDirectory` | Yes | `clusters` | Folder containing predicted/model/cluster PDB files. |
| `--typeOfStructures` | Yes | `DNA` or `RNA` | Tells the pipeline whether the input structures are DNA or RNA. |
| `--per` | No | `--per` | Flag (no value). Turns on permutation mode. Off by default. |
| `--outputPath` | No | `Results` | Folder for intermediate output files. Default is `Results`. |
| `--finalResults` | No | `finalResults.csv` | Final output CSV table. Default is `finalResults.csv`. The failure log is written next to it with a `.log` extension. |
| `-h`, `--help` | No | `--help` | Show all options and exit. |

---

## 7. What permutation mode means

### Default mode (no `--per`)

The pipeline compares each native/model pair directly, assuming residue *i* in the native corresponds to residue *i* in the model:

1. Runs ClaRNA and the parser on native and model structures.
2. Runs USalign in residue-order mode (`-TMscore 1 -ter 0`) and reports **USalign RMSD** and **TM-score**.
3. Calculates MCC values with SimScore.

### Permutation mode (`--per`)

Useful when chains or equivalent residues may be ordered differently in native and predicted structures:

1. Runs `RMSDwithAllPermutations` for each native/model pair.
2. Finds the permutation with the lowest RMSD and uses that structure for the next steps.
3. Runs USalign separately in chain-mapping mode (`-TMscore 6 -ter 0`) to get the **TM-score**. In this mode only the USalign TM-score is used; the RMSD in the table is the minimum permutation RMSD.
4. Runs ClaRNA and similarity scoring on the minimum-RMSD structure.
5. Writes RMSD, TM-score and MCC values to the table.

Permutation mode is slower, because every permutation is evaluated.

---

## 8. Output files and folders

A typical output directory looks like this:

```text
Results/
├── 103d/
│   ├── 103d_RNA.pdb
│   ├── ClaRNA_outputs/
│   │   ├── 103d_RNA.json
│   │   └── 103d_clust01_1_RNA.json
│   ├── ClaRNA_parser_outputs/
│   │   ├── 103d_RNA_contact_type.out
│   │   ├── 103d_RNA.SS
│   │   └── ...
│   ├── AllRMSDs/                 # only with --per
│   │   ├── 103d_clust01_RNA.rmsd
│   │   └── 103d_clust01_RNA_1.pdb
│   ├── USalign_outputs/
│   │   └── 103d_vs_103d_clust01.txt
│   └── SimScores/
│       └── 103d_vs_103d_clust01_1.csv
│
├── 104d/
│   └── ...
```

The main final files are:

| Output | Meaning |
|---|---|
| `finalResults.csv` | Final table with RMSD and MCC values. |
| `finalResults.log` | Failure log if something failed. The log has the same base name as the final results file. |
| `Results/` | Intermediate files from DNA2RNA, ClaRNA, parsers, RMSD, USalign, and SimScore. |
| `Results/<PDB ID>/USalign_outputs/` | Raw USalign output for every native/model pair, useful for checking the RMSD/TM-score values. |

### Failure log naming

If you run:

```bash
--finalResults finalResults.csv
```

then failures are written to:

```text
finalResults.log
```

If you run:

```bash
--finalResults experiment_01.csv
```

then failures are written to:

```text
experiment_01.log
```

At the end of the run, the program prints a summary like:

```text
FAILED ANALYSES: 3, check the log file: finalResults.log
```

The program does not print every failure to the terminal. This keeps the progress bars readable.

---

## 9. Understanding the final results table

The final CSV table has two header rows and one row per native PDB ID. Each row has a block of five columns for each matching model (1st to 5th cluster), separated by an empty column:

```text
,,,1st Cluster,,,,,,2nd Cluster,...
PDB ID,,RMSD,TM-score,MCC can,MCC noncan,MCC all,,RMSD,TM-score,MCC can,MCC noncan,MCC all,,...
103d,,2.31,0.71,0.88,0.40,0.80,,3.05,0.62,0.79,0.25,0.70,,...
```

Models are listed in alphabetical order of their file names (e.g. `103d_clust01`, `103d_clust02`, ...). The header has five cluster blocks; if a native has more than five models, the extra values are still written but have no header label.

### RMSD

RMSD describes the 3D structural difference between native and predicted structures, in Å. Lower is better.

- Default mode: RMSD reported by USalign.
- Permutation mode: minimum RMSD over all permutations from `RMSDwithAllPermutations`.

### TM-score

The TM-score (Template Modeling score) is a standard metric in bioinformatics used to measure the structural similarity between two macrobiomolecules 3D structures. It is specifically designed to evaluate how closely a predicted structure matches a known, native structure, or to compare two different structures with each other.

It ranges from 0 to 1; higher is better. The value is calculated by USalign (`-mol RNA`). USalign reports two TM-scores; the table uses the first one, normalized by the length of the native structure.

### MCC can

Matthews Correlation Coefficient for canonical interactions.

### MCC noncan

Matthews Correlation Coefficient for non-canonical interactions.

### MCC all

Matthews Correlation Coefficient using all requested interaction types.

### What does `-` mean?

A dash means the pipeline could not calculate that value. Common reasons are:

- ClaRNA failed on that structure.
- The PDB file was malformed or incomplete.
- A required intermediate file was missing.
- RMSD calculation failed.
- USalign failed or was not built.
- The predicted structure did not have a matching native PDB ID.
- The relevant external executable was not compiled.

Check the log file for details.

---

## 10. Progress bars

The pipeline uses progress bars instead of long repeated terminal messages.

You may see progress bars for:

```text
Native structures
Cluster structures
RMSD calculations
Similarity calculations
```

If a structure fails, the progress bar continues. The error is written to the log file.

---

## 11. Common problems and solutions

### Problem: `libraries directory not found`

Make sure you are running from the project root, where `CompareStructurs.py` and `libraries/` are located.

Correct:

```bash
cd /path/to/benchmarking_pipeline
python3 CompareStructurs.py ...
```

Wrong:

```bash
cd /some/other/folder
python3 /path/to/CompareStructurs.py ...
```

Many library paths are relative, so the safest approach is to run commands from the project root.

### Problem: `Permission denied`

Some compiled tools may not be executable. Try:

```bash
bash setup_libraries.sh
```

or:

```bash
chmod +x libraries/DNA2RNA/DNA2RNA_pdb
chmod +x libraries/RMSDwithAllPermutations/RMSDwithAllPermutations
chmod +x libraries/ExtractSeqFromPDB/extractSeqFromPDB
chmod +x libraries/USalign/USalign
```

### Problem: `No such file or directory` for a library executable

Run:

```bash
bash setup_libraries.sh
```

Then check that these files exist:

```text
libraries/DNA2RNA/DNA2RNA_pdb
libraries/RMSDwithAllPermutations/RMSDwithAllPermutations
libraries/ExtractSeqFromPDB/extractSeqFromPDB
libraries/1D2DSimScore/2D_01/2D_01
libraries/1D2DSimScore/2D_N/2D_N
libraries/USalign/USalign
```

### Problem: `USalign binary not found`

The pipeline expects the executable at `libraries/USalign/USalign`. Build it with:

```bash
bash setup_libraries.sh
```

If it still fails, check `build_logs/libraries_USalign.log`. Without USalign, the RMSD (default mode) and TM-score columns will contain `-`.

### Problem: ClaRNA crashes with `AssertionError`

This usually means ClaRNA found problematic geometry in a structure, such as overlapping or degenerate points. The pipeline should continue and write `-` for that failed structure. Check the failure log to see which PDB failed.

If many structures fail in ClaRNA, inspect your PDB files for:

- missing atoms,
- incomplete residues,
- duplicate atoms,
- multiple NMR models,
- non-standard residue names,
- unusual chain names.

### Problem: NMR structures have many models

Many downstream tools work better if each PDB contains only one model. If your downloaded PDBs contain multiple `MODEL`/`ENDMDL` blocks, save only the first model before running the benchmark.

### Problem: final table contains many `-` values

Open the log file, for example:

```bash
less finalResults.log
```

The log format is:

```text
PDB_ID    pipeline_step    error_message
```

This tells you which step failed and why.

---

## 12. Recommended workflow for wet-lab users

### Step 1: Prepare folders

```text
my_project/
├── native/
│   ├── 103d.pdb
│   └── 104d.pdb
├── clusters/
│   ├── 103d_clust01.pdb
│   ├── 103d_clust02.pdb
│   └── 104d_clust01.pdb
└── benchmarking_pipeline/
```

### Step 2: Enter the pipeline folder

```bash
cd benchmarking_pipeline
```

### Step 3: Build tools once

```bash
bash setup_libraries.sh
```

### Step 4: Run the benchmark

For DNA:

```bash
python3 CompareStructurs.py \
  --pdbDirectory ../native \
  --clusterDirectory ../clusters \
  --typeOfStructures DNA \
  --outputPath Results \
  --finalResults finalResults.csv
```

For RNA:

```bash
python3 CompareStructurs.py \
  --pdbDirectory ../native \
  --clusterDirectory ../clusters \
  --typeOfStructures RNA \
  --outputPath Results \
  --finalResults finalResults.csv
```

Add `--per` to either command if you need permutation mode (see [section 7](#7-what-permutation-mode-means)).

### Step 5: Open the final result table

Open:

```text
finalResults.csv
```

in Excel, LibreOffice Calc, R, Python, or another spreadsheet/statistics tool.

### Step 6: Check failures only if needed

If the program says:

```text
FAILED ANALYSES: 0
```

then no failures were recorded.

If it says:

```text
FAILED ANALYSES: 3, check the log file: finalResults.log
```

open:

```text
finalResults.log
```

---

## 13. Developer usage: using the pipeline from Python

Programmers can import and use the classes directly.

### Run the full comparison from Python

```python
from pathlib import Path
from Comparing import Comparing
from CompareStructurs import HEADER_1, HEADER_2  # table headers incl. TM-score

comparing = Comparing(
    inputPath_natives=Path("native"),
    inputPath_clusters=Path("clusters"),
    outputPath=Path("Results"),
    RNA=False,              # False for DNA, True for RNA
    permutation=False,      # True = permutation mode (same as --per)
    ss_request="all",       # "all" or "dot_bracket"
    failure_log_path=Path("finalResults.log"),
)

comparing.pipeline()

with open("finalResults.csv", "w", encoding="utf-8") as table:
    table.write(HEADER_1)
    table.write(HEADER_2)
    comparing.makeTable(table)

comparing.print_failure_summary()
```

### Process only RNA structures

```python
from RNAStructures import RNAStructure

rna_structures = RNAStructure("native", "Results", threshold=0.5)  # ClaRNA parser threshold

for pdb_id in rna_structures.extractPdbIDs():
    rna_structures.ClaRNA(pdb_id)
    rna_structures.ClaRNA_parser(pdb_id)
    rna_structures.extractSequence(pdb_id)
```

### Process only DNA structures

```python
from DNAStructures import DNAStructure

dna_structures = DNAStructure("native", "Results")

for pdb_id in dna_structures.extractPdbIDs():
    dna_structures.convertDNA2RNA(pdb_id)
    dna_structures.moveFiles(pdb_id)
    dna_structures.ClaRNA(pdb_id)
    dna_structures.ClaRNA_parser(pdb_id)
    dna_structures.extractSequence(pdb_id)
```

---

## 14. Important classes and methods for programmers

### `Comparing`

Defined in:

```text
Comparing.py
```

Main high-level class.

Constructor:

```python
Comparing(
    inputPath_natives,
    inputPath_clusters,
    outputPath,
    RNA=False,
    permutation=False,
    ss_request="all",          # "all" (2D_N, contact types) or "dot_bracket" (2D_01)
    failure_log_path=None,     # default: <outputPath>/pipeline_failures.log
)
```

Important methods:

| Method | Purpose |
|---|---|
| `pipeline()` | Runs the full benchmark workflow. |
| `pipeline_natives()` | Processes native structures only. |
| `pipeline_clusters()` | Processes cluster/model structures only. |
| `calcAllRMSDsForAll()` | Runs permutation RMSD calculations for all matched native/model pairs. |
| `calcUSalign(native_id, cluster_id, native_file, cluster_file, key, use_permutation=False)` | Runs USalign for one pair and stores RMSD/TM-score. |
| `calcUSalignForAll(use_permutation=False)` | Runs USalign for all matched native/model pairs. |
| `getUSalignMetrics(key)` | Returns the stored `(RMSD, TM-score)` for a model, or `("-", "-")`. |
| `SimScoreForAll()` | Runs similarity scoring for all matched native/model pairs. |
| `makeListOfScores()` | Returns a sorted list of result rows. |
| `makeTable(file_handle)` | Writes final table rows to an open file. |
| `print_failure_summary()` | Prints number of failed analyses and log path. |

### `RNAStructure`

Defined in:

```text
RNAStructures.py
```

Important methods:

| Method | Purpose |
|---|---|
| `extractPdbIDs()` | Returns PDB IDs from the input directory. |
| `ClaRNA(pdb_id)` | Runs ClaRNA for one RNA PDB. |
| `ClaRNA2(inputPath, outputPath, currentID)` | Runs ClaRNA for a chosen/minimum-RMSD structure. |
| `ClaRNA_parser(pdb_id)` | Parses ClaRNA JSON output, using the `threshold` given to the constructor (default `0.5`). |
| `extractSequence(pdb_id)` | Extracts sequence from PDB. |
| `pipeline()` | Runs ClaRNA and parser for all RNA PDBs. |

### `DNAStructure`

Defined in:

```text
DNAStructures.py
```

Important methods:

| Method | Purpose |
|---|---|
| `extractPdbIDs()` | Returns PDB IDs from the input directory. |
| `convertDNA2RNA(pdb_id)` | Converts DNA PDB to RNA-like PDB. |
| `moveFiles(pdb_id)` | Moves converted files into the output directory. |
| `ClaRNA(pdb_id)` | Runs ClaRNA on the converted RNA-like PDB. |
| `ClaRNA_parser(pdb_id)` | Parses ClaRNA JSON output. |
| `extractSequence(pdb_id)` | Extracts sequence from converted PDB. |
| `firstPipeline()` | Runs DNA-to-RNA conversion for all PDBs. |
| `pipeline()` | Runs full DNA processing. |

### Utility functions

Defined in:

```text
benchmarking_utils.py
```

| Function | Purpose |
|---|---|
| `as_dir(path)` | Creates a directory if it does not exist and returns it as a `Path`. |
| `pdb_ids(directory)` | Returns sorted PDB IDs from a directory. |
| `run_command(args, cwd=None)` | Runs an external command safely and raises an error if it fails. |
| `progress_bar(iterable, description, total=None)` | Wraps an iterable in a progress bar using `tqdm` if available. |

---

## 15. How failures are handled internally

The `Comparing` class has a method:

```python
def mark_failed(self, pdb_id, step, error):
    ...
```

When a structure fails, the pipeline records:

1. the PDB ID or cluster ID,
2. the step that failed,
3. the error message.

The pipeline then continues with the next structure.

The final table uses:

```text
-
```

when values are missing.

The failure log is controlled by:

```python
failure_log_path
```

Example:

```python
comparing = Comparing(
    "native",
    "clusters",
    "Results",
    RNA=False,
    permutation=False,
    failure_log_path="my_results.log",
)
```

---

## 16. Notes for HPC/cluster users

This pipeline calls external binaries and Python scripts. It is safest to:

1. build the libraries on the same machine/cluster where you will run the benchmark,
2. run the benchmark from the project root,
3. use absolute paths for input/output folders when running batch jobs,
4. activate the same Python environment in your batch script.

Example SLURM-style script:

```bash
#!/bin/bash
#SBATCH --job-name=benchmark
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00

cd /path/to/benchmarking_pipeline

python3 CompareStructurs.py \
  --pdbDirectory /path/to/native \
  --clusterDirectory /path/to/clusters \
  --typeOfStructures DNA \
  --outputPath /path/to/Results \
  --finalResults /path/to/finalResults.csv
```

---

## 17. Checklist before running

Before starting a large benchmark, check:

- [ ] You are in the project root directory.
- [ ] `libraries/` exists.
- [ ] You ran `bash setup_libraries.sh` successfully.
- [ ] Native PDB files are in one folder.
- [ ] Predicted/cluster PDB files are in another folder.
- [ ] Cluster files start with the same 4-character PDB ID as the native file.
- [ ] You chose the correct structure type: `DNA` or `RNA`.
- [ ] You decided whether to add `--per` (permutation mode, off by default).
- [ ] `libraries/USalign/USalign` exists.
- [ ] You know where `finalResults.csv` and the `.log` file will be written.

---

## 18. Minimal test command

If the repository includes a small `native/` folder and a matching cluster folder, test with a small dataset first:

```bash
python3 CompareStructurs.py \
  --pdbDirectory native \
  --clusterDirectory clusters \
  --typeOfStructures DNA \
  --outputPath test_Results \
  --finalResults test_finalResults.csv
```

Only run a large benchmark after the small test finishes successfully.

---

## 19. Contact and maintenance notes

When reporting a problem, include:

1. the command you ran,
2. the final `.log` file,
3. the relevant PDB ID,
4. the first few lines of the PDB file if the failure looks structure-specific,
5. the relevant build log if the problem happened during setup.

This makes debugging much faster.


## 20. Python Dependencies

### Install all dependencies

```bash
pip install -U \
    colorama \
    tqdm \
    numpy \
    pandas \
    scipy \
    biopython \
    networkx \
    simplejson \
    requests \
    openpyxl
```

### Required Packages

| Package | Purpose |
|----------|----------|
| colorama | Colored terminal output |
| tqdm | Progress bars |
| numpy | Numerical calculations used by ClaRNA |
| scipy | Geometry and scientific calculations |
| biopython | Reading and manipulating PDB structures |
| networkx | Graph-based interaction analysis in ClaRNA |
| simplejson | JSON support for older ClaRNA components |
| pandas | Reading benchmark spreadsheets |
| openpyxl | Excel (.xlsx) support |
| requests | Downloading structures from RCSB PDB |

### Conda Installation

```bash
conda install numpy pandas scipy biopython networkx requests openpyxl
pip install colorama tqdm simplejson
```

### requirements.txt

```text
colorama
tqdm
numpy
scipy
biopython
networkx
simplejson
pandas
openpyxl
requests
```

### Verify Installation

```bash
python -c "
import colorama
import tqdm
import numpy
import scipy
import Bio
import networkx
import simplejson
import pandas
import requests
import openpyxl
print('All Python dependencies installed successfully')
"
```