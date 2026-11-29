# -*- coding: utf-8 -*-
"""RNA structure processing steps for the benchmarking pipeline."""
from __future__ import annotations

from pathlib import Path

from benchmarking_utils import as_dir, done, pdb_ids, run_command


class RNAStructure:
    def __init__(self, inputPath, outputPath, threshold=0.5):
        self.inputPath = Path(inputPath)
        self.outputPath = Path(outputPath)
        self.threshold = threshold

    def makeListOfPdbFiles(self):
        """Compatibility wrapper returning a single list of PDB filenames."""
        return [[f"{pdb_id}.pdb" for pdb_id in self.extractPdbIDs()]]

    def extractPdbIDs(self):
        return pdb_ids(self.inputPath)

    def ClaRNA(self, currentID):
        as_dir(self.outputPath)

        inputPath_clarna = self.inputPath / f"{currentID}.pdb"
        pdbIdDirPath = as_dir(self.outputPath / currentID[:4])
        clarnaOutputPath = as_dir(pdbIdDirPath / "ClaRNA_outputs")
        clarnaOutputName = clarnaOutputPath / f"{currentID}.json"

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
        inputPath_clarnaParser = self.outputPath / currentID[:4] / "ClaRNA_outputs" / f"{currentID}.json"
        outputPath_clarnaParser = as_dir(self.outputPath / currentID[:4] / "ClaRNA_parser_outputs")

        cmd = [
            "python3",
            "libraries/Parser_libraries_2/ClaRNAParser.py",
            "-i",
            inputPath_clarnaParser,
        ]
        if self.threshold != 0.5:
            cmd.extend(["-t", str(self.threshold)])
        cmd.extend(["-o", f"{outputPath_clarnaParser}/"])
        run_command(cmd)
        done()

    def extractSequence(self, currentID):
        inputPath = self.inputPath / f"{currentID}.pdb"
        outputDir = as_dir(self.outputPath / currentID[:4] / "ClaRNA_parser_outputs")
        outputPath = outputDir / f"{currentID}.seq"
        run_command(["./libraries/ExtractSeqFromPDB/extractSeqFromPDB", inputPath, outputPath])
        done()

    def extractSequenceForAll(self):
        for pdb_id in self.extractPdbIDs():
            self.extractSequence(pdb_id)

    def ClaRNAForAll(self):
        for pdb_id in self.extractPdbIDs():
            self.ClaRNA(pdb_id)

    def pipeline(self):
        for pdb_id in self.extractPdbIDs():
            self.ClaRNA(pdb_id)
            self.ClaRNA_parser(pdb_id)


if __name__ == "__main__":
    rna = RNAStructure("samplePDBS/", "sampleResults/", threshold=0.1)
    rna.pipeline()
