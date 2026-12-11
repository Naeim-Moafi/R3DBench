#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Command-line entry point for comparing native and predicted structures."""
from __future__ import annotations

import argparse
from pathlib import Path

import Comparing as comp

# Five cluster blocks by default, matching the original output layout.
# Each cluster now has: RMSD, TM-score, MCC can, MCC noncan, MCC all.
HEADER_1 = ",,,1st Cluster,,,,,,2nd Cluster,,,,,,3rd Cluster,,,,,,4th Cluster,,,,,,5th Cluster\n"
HEADER_2 = "PDB ID,,RMSD,TM-score,MCC can,MCC noncan,MCC all,,RMSD,TM-score,MCC can,MCC noncan,MCC all,,RMSD,TM-score,MCC can,MCC noncan,MCC all,,RMSD,TM-score,MCC can,MCC noncan,MCC all,,RMSD,TM-score,MCC can,MCC noncan,MCC all\n"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compare native and predicted RNA/DNA structures",
        epilog="Take rest and let us take care of your results :)",
    )
    parser.add_argument("--pdbDirectory", required=True, help="PDB folder containing native structures")
    parser.add_argument("--clusterDirectory", required=True, help="Folder containing predicted/clustered structures")
    parser.add_argument("--typeOfStructures", choices=["RNA", "DNA"], required=True, help="Structure type")
    parser.add_argument(
        "--per",
        action="store_true",
        help="Enable permutation-aware mode (RMSD over all permutations + USalign chain-mapping TM-score). Off by default.",
    )
    parser.add_argument("--outputPath", default="Results", help="Output directory; defaults to ./Results")
    parser.add_argument("--finalResults", default="finalResults.csv", help="Final CSV path; defaults to ./finalResults.csv")
    return parser.parse_args()


def checking_arguments():
    args = parse_args()
    inputPath_natives = Path(args.pdbDirectory)
    inputPath_clusters = Path(args.clusterDirectory)
    outputPath = Path(args.outputPath)
    RNA = args.typeOfStructures == "RNA"
    permutation = args.per

    print(f"Input path for native structures: {inputPath_natives}")
    print(f"Input path for predicted structures: {inputPath_clusters}")
    print(f"Type of structures: {'RNA' if RNA else 'DNA'}")
    print(f"Permutation mode: {'on' if permutation else 'off'}")
    print(f"Output path: {outputPath}")
    return inputPath_natives, inputPath_clusters, outputPath, RNA, permutation, Path(args.finalResults)


def final_pipeline(inputPath_natives, inputPath_clusters, outputPath, RNA, permutation, final_results):
    final_results = Path(final_results)
    failure_log = final_results.with_suffix(".log")

    comparing = comp.Comparing(
        inputPath_natives,
        inputPath_clusters,
        outputPath,
        RNA=RNA,
        permutation=permutation,
        failure_log_path=failure_log,
    )

    comparing.pipeline()

    with open(final_results, "w", encoding="utf-8", newline="") as tableFile:
        tableFile.write(HEADER_1)
        tableFile.write(HEADER_2)
        comparing.makeTable(tableFile)

    comparing.print_failure_summary()


if __name__ == "__main__":
    final_pipeline(*checking_arguments())
