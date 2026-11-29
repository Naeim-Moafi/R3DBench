#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DNA structure processing steps for the benchmarking pipeline."""
from __future__ import annotations

import shutil
from pathlib import Path

from benchmarking_utils import as_dir, done, pdb_ids, run_command


class DNAStructure:
    def __init__(self, inputPath, outputPath):
        self.inputPath = Path(inputPath)
        self.outputPath = Path(outputPath)

    def makeListOfPdbFiles(self):
        """Compatibility wrapper returning a single list of PDB filenames."""
        return [[f"{pdb_id}.pdb" for pdb_id in self.extractPdbIDs()]]

    def extractPdbIDs(self):
        return pdb_ids(self.inputPath)

    def convertDNA2RNA(self, currentID):
        path = self.inputPath / f"{currentID}.pdb"
        run_command(["./libraries/DNA2RNA/DNA2RNA_pdb", path])
        done()

    def moveFiles(self, currentID):
        outputPath = as_dir(self.outputPath / currentID[:4])

        for suffix in ("_new.pdb", "_RNA.pdb"):
            src = self.inputPath / f"{currentID}{suffix}"
            dst = outputPath / f"{currentID}{suffix}"
            if not src.exists():
                raise FileNotFoundError(f"Expected generated file is missing: {src}")
            if dst.exists():
                src.unlink()
            else:
                shutil.move(str(src), str(dst))
        done()

    def ClaRNA(self, currentID):
        inputPath = self.outputPath / currentID[:4]
        inputPath_clarna = inputPath / f"{currentID}_RNA.pdb"
        clarnaOutputPath = as_dir(inputPath / "ClaRNA_outputs")
        clarnaOutputName = clarnaOutputPath / f"{currentID}_RNA.json"

        run_command([
            "python3",
            "libraries/clarna-master/clarna.py",
            "-i",
            inputPath_clarna,
            f"--save-graph={clarnaOutputName}",
            # "--ignore-bad-doublets"
        ])
        done()

    def ClaRNA2(self, inputPath, outputPath, currentID):
        as_dir(Path(outputPath).parent)
        run_command([
            "python3",
            "libraries/clarna-master/clarna.py",
            "-i",
            inputPath,
            f"--save-graph={outputPath}",
            # "--ignore-bad-doublets"
        ])
        done()

    def ClaRNA_parser(self, currentID):
        inputPath_clarnaParser = self.outputPath / currentID[:4] / "ClaRNA_outputs" / f"{currentID}_RNA.json"
        outputPath_clarnaParser = as_dir(self.outputPath / currentID[:4] / "ClaRNA_parser_outputs")
        run_command([
            "python3",
            "libraries/Parser_libraries_2/ClaRNAParser.py",
            "-i",
            inputPath_clarnaParser,
            "-o",
            f"{outputPath_clarnaParser}/",
        ])
        done()

    def extractSequence(self, currentID):
        inputPath = self.outputPath / currentID[:4] / f"{currentID}_RNA.pdb"
        outputDir = as_dir(self.outputPath / currentID[:4] / "ClaRNA_parser_outputs")
        outputPath = outputDir / f"{currentID}_RNA.seq"
        run_command(["./libraries/ExtractSeqFromPDB/extractSeqFromPDB", inputPath, outputPath])
        done()

    def extractSequenceForAll(self):
        for pdb_id in self.extractPdbIDs():
            self.extractSequence(pdb_id)

    def firstPipeline(self):
        for pdb_id in self.extractPdbIDs():
            self.convertDNA2RNA(pdb_id)
            self.moveFiles(pdb_id)

    def secondPipeline(self):
        for pdb_id in self.extractPdbIDs():
            self.ClaRNA(pdb_id)
            self.ClaRNA_parser(pdb_id)

    def pipeline(self):
        self.firstPipeline()
        self.secondPipeline()


if __name__ == "__main__":
    dna = DNAStructure("samplePDBS/", "sampleResults/")
    dna.pipeline()
