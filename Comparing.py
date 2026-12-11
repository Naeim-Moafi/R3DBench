# -*- coding: utf-8 -*-
"""High-level orchestration for native/model structure comparison.

This version adds USalign-derived RMSD/TM-score values.

Behavior:
- permutation=True:
  * keeps the old RMSD-with-all-permutations workflow for selecting the best model
    and reporting the minimum permutation RMSD.
  * calculates TM-score in a separate USalign workflow; USalign does not select
    the model and its RMSD is not used.
- permutation=False:
  * does not use RMSDwithAllPermutations.
  * runs USalign in residue-order mode and reports the USalign RMSD and TM-score.
"""
from __future__ import annotations

from pathlib import Path
import re

import DNAStructures as dna
import RNAStructures as rna
from benchmarking_utils import as_dir, progress_bar, run_command


class Comparing:
    def __init__(
        self,
        inputPath_natives,
        inputPath_clusters,
        outputPath,
        RNA=False,
        permutation=False,
        ss_request="all",
        failure_log_path=None,
    ):
        self.inputPath_natives = Path(inputPath_natives)
        self.inputPath_clusters = Path(inputPath_clusters)
        self.outputPath = Path(outputPath)
        self.RNA = RNA
        self.permutation = permutation
        self.ss_request = ss_request
        self.fileNames: list[str] = []

        # key -> {"rmsd": value, "tm_score": value, "output": path}
        self.usalign_metrics: dict[str, dict[str, str]] = {}

        self.failed_analyses: list[tuple[str, str, str]] = []
        self.failure_log = Path(failure_log_path) if failure_log_path is not None else self.outputPath / "pipeline_failures.log"
        self.failure_log.parent.mkdir(parents=True, exist_ok=True)
        self.failure_log.write_text("", encoding="utf-8")

    def mark_failed(self, pdb_id, step, error):
        pdb_id = str(pdb_id)
        error_text = str(error).replace("\n", " | ")
        self.failed_analyses.append((pdb_id, step, error_text))

        self.failure_log.parent.mkdir(parents=True, exist_ok=True)

        with self.failure_log.open("a", encoding="utf-8") as f:
            f.write(f"{pdb_id}\t{step}\t{error_text}\n")

    @property
    def failed_count(self):
        return len(self.failed_analyses)

    def print_failure_summary(self):
        if self.failed_count:
            print(f"FAILED ANALYSES: {self.failed_count}, check the log file: {self.failure_log}")
        else:
            print("FAILED ANALYSES: 0")

    def placeholder_score(self, pdb_id):
        # cluster_id, RMSD, TM-score, MCC_all, MCC_can, MCC_noncan
        return [pdb_id, "-", "-", "-", "-", "-"]

    def _structure(self, path):
        return rna.RNAStructure(path, self.outputPath) if self.RNA else dna.DNAStructure(path, self.outputPath)

    def _matching_pairs(self):
        pdbIDs_natives, pdbIDs_clusters = self.extractPdbIDs_natives_clusters()
        return [
            (nativePdbId, clusterPdbId)
            for nativePdbId in pdbIDs_natives
            for clusterPdbId in pdbIDs_clusters
            if nativePdbId == clusterPdbId[:4]
        ]

    def pipeline_natives(self):
        """Process native structures with one progress bar."""
        structure = self._structure(self.inputPath_natives)
        pdb_ids = structure.extractPdbIDs()

        for pdb_id in progress_bar(pdb_ids, "Native structures"):
            try:
                if self.RNA:
                    structure.ClaRNA(pdb_id)
                    structure.ClaRNA_parser(pdb_id)
                    structure.extractSequence(pdb_id)
                else:
                    structure.convertDNA2RNA(pdb_id)
                    structure.moveFiles(pdb_id)
                    structure.ClaRNA(pdb_id)
                    structure.ClaRNA_parser(pdb_id)
                    structure.extractSequence(pdb_id)
            except Exception as e:
                self.mark_failed(pdb_id, "pipeline_natives", e)
                continue

    def pipeline_clusters(self):
        """Process cluster/model structures with one progress bar."""
        structure = self._structure(self.inputPath_clusters)
        pdb_ids = structure.extractPdbIDs()

        for pdb_id in progress_bar(pdb_ids, "Cluster structures"):
            try:
                if self.RNA:
                    structure.ClaRNA(pdb_id)
                    structure.ClaRNA_parser(pdb_id)
                else:
                    structure.convertDNA2RNA(pdb_id)
                    structure.moveFiles(pdb_id)
                    structure.ClaRNA(pdb_id)
                    structure.ClaRNA_parser(pdb_id)
            except Exception as e:
                self.mark_failed(pdb_id, "pipeline_clusters", e)
                continue

    def pipeline_cluster_DNA(self):
        """Convert DNA cluster/model structures to RNA with one progress bar."""
        structure = dna.DNAStructure(self.inputPath_clusters, self.outputPath)
        pdb_ids = structure.extractPdbIDs()

        for pdb_id in progress_bar(pdb_ids, "Cluster structures"):
            try:
                structure.convertDNA2RNA(pdb_id)
                structure.moveFiles(pdb_id)
            except Exception as e:
                self.mark_failed(pdb_id, "pipeline_cluster_DNA", e)
                continue

    def pipeline_natives_clusters(self):
        self.pipeline_natives()
        self.pipeline_clusters()

    def extractPdbIDs_natives_clusters(self):
        structure_natives = self._structure(self.inputPath_natives)
        structure_clusters = self._structure(self.inputPath_clusters)
        return structure_natives.extractPdbIDs(), structure_clusters.extractPdbIDs()

    def _native_cluster_files(self, nativePdbId, clusterPdbId):
        """Return the files that should be compared structurally."""
        if self.RNA:
            nativeFile = self.inputPath_natives / f"{nativePdbId}.pdb"
            clusterFile = self.inputPath_clusters / f"{clusterPdbId}.pdb"
        else:
            nativeFile = self.outputPath / nativePdbId / f"{nativePdbId}_RNA.pdb"
            clusterFile = self.outputPath / nativePdbId / f"{clusterPdbId}_RNA.pdb"
        return nativeFile, clusterFile

    # ------------------------------------------------------------------
    # USalign support
    # ------------------------------------------------------------------
    def _usalign_binary(self) -> Path:
        candidates = [
            Path("./libraries/USalign/USalign"),
            Path("./libraries/USalign"),
        ]
        for candidate in candidates:
            if candidate.exists() and candidate.is_file():
                return candidate
        raise FileNotFoundError(
            "USalign binary not found. Expected libraries/USalign/USalign. "
            "Please put the USalign executable there and run setup_libraries.sh."
        )

    @staticmethod
    def _parse_usalign_output(text: str) -> tuple[str, str]:
        """Return RMSD and TM-score from USalign output text."""
        rmsd = "-"
        tm_score = "-"

        # Common USalign line contains: RMSD=   2.34
        rmsd_match = re.search(r"RMSD\s*=\s*([0-9]+(?:\.[0-9]+)?)", text)
        if rmsd_match:
            rmsd = rmsd_match.group(1)

        # USalign usually reports two TM-score values, normalized by structure 1
        # and structure 2. We use the first one to keep one scalar in the table.
        tm_match = re.search(r"TM-score\s*=\s*([0-9]+(?:\.[0-9]+)?)", text)
        if tm_match:
            tm_score = tm_match.group(1)

        return rmsd, tm_score

    def calcUSalign(self, nativePdbId, clusterPdbId, nativeFile, clusterFile, key, use_permutation=False):
        """Run USalign and store RMSD/TM-score for one pair.

        use_permutation=False: residue-order superposition (-TMscore 1).
        use_permutation=True: complex chain-mapping/permutation-style TM-score (-TMscore 6).
        """
        outputDir = as_dir(self.outputPath / nativePdbId / "USalign_outputs")
        outputFile = outputDir / f"{nativePdbId}_vs_{key}.txt"

        cmd = [
            self._usalign_binary(),
            nativeFile,
            clusterFile,
            "-mol",
            "RNA",
        ]

        if use_permutation:
            # TMscore 6 derives an optimal chain mapping for complexes before
            # TM-score superposition. This is the closest USalign analogue to
            # chain/permutation-aware comparison.
            cmd.extend(["-ter", "0", "-TMscore", "6"])
        else:
            # TMscore 1 assumes residue i in structure 1 corresponds to residue i
            # in structure 2, i.e. no chain/permutation search.
            cmd.extend(["-ter", "0", "-TMscore", "1"])

        output = run_command(cmd)
        outputFile.write_text(output, encoding="utf-8")

        rmsd, tm_score = self._parse_usalign_output(output)
        self.usalign_metrics[str(key)] = {
            "rmsd": rmsd,
            "tm_score": tm_score,
            "output": str(outputFile),
        }
        return rmsd, tm_score

    def getUSalignMetrics(self, key):
        metrics = self.usalign_metrics.get(str(key))
        if not metrics:
            return "-", "-"
        return metrics.get("rmsd", "-"), metrics.get("tm_score", "-")

    def calcUSalignForAll(self, use_permutation=False):
        """Run USalign separately for every matching native/cluster pair.

        With permutation enabled, only the TM-score is used. Permutation RMSD and
        minimum-model selection remain exclusively in calcAllRMSDsForAll.
        """
        pairs = self._matching_pairs()
        for nativePdbId, clusterPdbId in progress_bar(pairs, "USalign TM-score calculations"):
            try:
                nativeFile, clusterFile = self._native_cluster_files(nativePdbId, clusterPdbId)
                self.calcUSalign(
                    nativePdbId,
                    clusterPdbId,
                    nativeFile,
                    clusterFile,
                    key=clusterPdbId,
                    use_permutation=use_permutation,
                )
            except Exception as e:
                self.mark_failed(clusterPdbId, "calcUSalignForAll", e)

    # ------------------------------------------------------------------
    # RMSD/permutation workflow
    # ------------------------------------------------------------------
    def calcAllRMSDs(self, nativePdbId, clusterPdbId):
        nativeFile, clusterFile = self._native_cluster_files(nativePdbId, clusterPdbId)
        outputPath = as_dir(self.outputPath / nativePdbId / "AllRMSDs")

        run_command([
            "./libraries/RMSDwithAllPermutations/RMSDwithAllPermutations",
            nativeFile,
            clusterFile,
            f"{outputPath}/",
        ])

    def calcAllRMSDsForAll(self):
        pairs = self._matching_pairs()
        pdbIDs_natives, _ = self.extractPdbIDs_natives_clusters()

        filePaths = []
        fileNames = []
        outputPathsForClarna = []
        matched_native_ids = set()

        for nativePdbId, clusterPdbId in progress_bar(pairs, "Permutation RMSD calculations"):
            matched_native_ids.add(nativePdbId)
            try:
                self.calcAllRMSDs(nativePdbId, clusterPdbId)
                filePath, fileName, outputPathForClarna = self.findminRmsdPdbFile(clusterPdbId)

                fileNames.append(fileName)
                filePaths.append(filePath)
                outputPathsForClarna.append(outputPathForClarna)

            except Exception as e:
                self.mark_failed(clusterPdbId, "calcAllRMSDsForAll", e)
                continue

        for nativePdbId in pdbIDs_natives:
            if nativePdbId not in matched_native_ids:
                self.mark_failed(nativePdbId, "calcAllRMSDsForAll", "no matching cluster PDB found")

        self.fileNames = fileNames
        return filePaths, fileNames, outputPathsForClarna

    def findminRmsdPdbFile(self, clusterPdbId):
        inputPath = self.outputPath / clusterPdbId[:4] / "AllRMSDs"
        inputFile = inputPath / (f"{clusterPdbId}.rmsd" if self.RNA else f"{clusterPdbId}_RNA.rmsd")

        fileNumber = run_command([
            "bash",
            "libraries/FindminRMSD_PDBFile.bash",
            inputFile,
        ]).splitlines()[0]

        if self.RNA:
            filePath = inputPath / f"{clusterPdbId}_{fileNumber}.pdb"
            fileName = f"{clusterPdbId}_{fileNumber}"
            outputPathForClarna = self.outputPath / clusterPdbId[:4] / "ClaRNA_outputs" / f"{fileName}.json"
        else:
            filePath = inputPath / f"{clusterPdbId}_RNA_{fileNumber}.pdb"
            fileName = f"{clusterPdbId}_{fileNumber}"
            outputPathForClarna = self.outputPath / clusterPdbId[:4] / "ClaRNA_outputs" / f"{fileName}_RNA.json"

        return filePath, fileName, outputPathForClarna

    # ------------------------------------------------------------------
    # Similarity score workflow
    # ------------------------------------------------------------------
    def SimScore(self, nativePdbId, clusterPdbId):
        outputDir = as_dir(self.outputPath / nativePdbId / "SimScores")
        outputPath = outputDir / f"{nativePdbId}_vs_{clusterPdbId}.csv"

        if self.RNA:
            inputPath_reference = self.outputPath / nativePdbId / "ClaRNA_parser_outputs" / nativePdbId
            inputPath_target = self.outputPath / nativePdbId / "ClaRNA_parser_outputs" / clusterPdbId
            inputPath_pdb = self.inputPath_natives / f"{nativePdbId}.pdb"
        else:
            inputPath_reference = self.outputPath / nativePdbId / "ClaRNA_parser_outputs" / f"{nativePdbId}_RNA"
            inputPath_target = self.outputPath / nativePdbId / "ClaRNA_parser_outputs" / f"{clusterPdbId}_RNA"
            inputPath_pdb = self.outputPath / nativePdbId / f"{nativePdbId}_RNA.pdb"

        if self.ss_request == "dot_bracket":
            run_command([
                "./libraries/1D2DSimScore/2D_01/2D_01",
                f"-r{inputPath_reference}.SS",
                "-q",
                f"{inputPath_target}.SS",
                "-o",
                outputPath,
                "-d",
                "a",
                "--1D",
            ])
        elif self.ss_request == "all":
            run_command([
                "./libraries/1D2DSimScore/2D_N/2D_N",
                f"-r{inputPath_reference}_contact_type.out",
                "-p",
                inputPath_pdb,
                "-q",
                f"{inputPath_target}_contact_type.out",
                "-o",
                outputPath,
                "-c",
                "eansb",
                "--1D",
                "5",
            ])
        else:
            raise ValueError(f"Unsupported ss_request: {self.ss_request}")

    def SimScoreForAll(self):
        pairs = self._matching_pairs()
        pdbIDs_natives, _ = self.extractPdbIDs_natives_clusters()
        matched_native_ids = set()

        for nativePdbId, clusterPdbId in progress_bar(pairs, "Similarity/TM-score calculations"):
            matched_native_ids.add(nativePdbId)
            try:
                # No permutation: use USalign for both RMSD and TM-score.
                nativeFile, clusterFile = self._native_cluster_files(nativePdbId, clusterPdbId)
                self.calcUSalign(
                    nativePdbId,
                    clusterPdbId,
                    nativeFile,
                    clusterFile,
                    key=clusterPdbId,
                    use_permutation=False,
                )
                self.SimScore(nativePdbId, clusterPdbId)
            except Exception as e:
                self.mark_failed(clusterPdbId, "SimScoreForAll/USalign", e)
                continue

        for nativePdbId in pdbIDs_natives:
            if nativePdbId not in matched_native_ids:
                self.mark_failed(nativePdbId, "SimScoreForAll", "no matching cluster PDB found")

    def piplineWithPermutation(self):
        filePaths, fileNames, outputPathsForClarna = self.calcAllRMSDsForAll()
        self.calcUSalignForAll(use_permutation=True)
        structure = self._structure(self.inputPath_clusters)

        jobs = list(zip(filePaths, fileNames, outputPathsForClarna))
        for filePath, fileName, outputPathForClarna in progress_bar(jobs, "Similarity calculations"):
            try:
                structure.ClaRNA2(filePath, outputPathForClarna, fileName)
                structure.ClaRNA_parser(fileName)
                self.SimScore(fileName[:4], fileName)
            except Exception as e:
                self.mark_failed(fileName, "ClaRNA2/ClaRNA_parser/SimScore", e)
                continue

    def SimScoreForAll_separetly(self):
        if self.permutation:
            for fileName in progress_bar(self.fileNames, "Similarity calculations"):
                try:
                    self.SimScore(fileName[:4], fileName)
                except Exception as e:
                    self.mark_failed(fileName, "SimScoreForAll_separetly", e)
        else:
            self.SimScoreForAll()

    def extractMCC_minRMSD(self, input_path_SimScore, input_path_AllRMSDs, interaction_t):
        MCC = run_command([
            "bash",
            "libraries/mccAll_extractor.sh",
            input_path_SimScore,
            interaction_t,
        ]).splitlines()

        minRMSD = run_command([
            "bash",
            "libraries/FindminRMSD.sh",
            input_path_AllRMSDs,
        ]).splitlines()

        return MCC, minRMSD

    def extractMCC(self, input_path_SimScore, interaction_t):
        MCC = run_command([
            "bash",
            "libraries/mccAll_extractor.sh",
            input_path_SimScore,
            interaction_t,
        ]).splitlines()
        return MCC

    def pipeline(self):
        if self.permutation:
            self.pipeline_natives()
            if not self.RNA:
                self.pipeline_cluster_DNA()
            self.piplineWithPermutation()
        else:
            self.pipeline_natives_clusters()
            self.SimScoreForAll()

    def makeListOfScores(self):
        pdbIDs_natives, pdbIDs_clusters = self.extractPdbIDs_natives_clusters()
        listOfScores = []

        if self.permutation:
            for nativePdbId in pdbIDs_natives:
                matched = False

                for fileName in self.fileNames:
                    if nativePdbId == fileName[:4]:
                        matched = True
                        display_id = fileName[:-3]

                        try:
                            input_path_SimScore = (
                                self.outputPath / nativePdbId / "SimScores" /
                                f"{nativePdbId}_vs_{fileName}.csv"
                            )
                            suffix = ".rmsd" if self.RNA else "_RNA.rmsd"
                            input_path_AllRMSDs = (
                                self.outputPath / nativePdbId / "AllRMSDs" /
                                f"{display_id}{suffix}"
                            )

                            MCC_all, minRMSD = self.extractMCC_minRMSD(input_path_SimScore, input_path_AllRMSDs, "All")
                            MCC_can, _ = self.extractMCC_minRMSD(input_path_SimScore, input_path_AllRMSDs, "Cans")
                            MCC_noncan, _ = self.extractMCC_minRMSD(input_path_SimScore, input_path_AllRMSDs, "Non")
                            _, tm_score = self.getUSalignMetrics(display_id)

                            listOfScores.append([
                                display_id,
                                minRMSD[0] if minRMSD else "-",
                                tm_score,
                                MCC_all[0] if MCC_all else "-",
                                MCC_can[0] if MCC_can else "-",
                                MCC_noncan[0] if MCC_noncan else "-",
                            ])
                        except Exception as e:
                            self.mark_failed(fileName, "makeListOfScores", e)
                            listOfScores.append(self.placeholder_score(display_id))

                if not matched:
                    listOfScores.append(self.placeholder_score(nativePdbId))
        else:
            for nativePdbId in pdbIDs_natives:
                matched = False

                for clusterPdbId in pdbIDs_clusters:
                    if nativePdbId == clusterPdbId[:4]:
                        matched = True

                        try:
                            input_path_SimScore = (
                                self.outputPath / nativePdbId / "SimScores" /
                                f"{nativePdbId}_vs_{clusterPdbId}.csv"
                            )

                            rmsd, tm_score = self.getUSalignMetrics(clusterPdbId)
                            MCC_all = self.extractMCC(input_path_SimScore, "All")
                            MCC_can = self.extractMCC(input_path_SimScore, "Cans")
                            MCC_noncan = self.extractMCC(input_path_SimScore, "Non")

                            listOfScores.append([
                                clusterPdbId,
                                rmsd,
                                tm_score,
                                MCC_all[0] if MCC_all else "-",
                                MCC_can[0] if MCC_can else "-",
                                MCC_noncan[0] if MCC_noncan else "-",
                            ])
                        except Exception as e:
                            self.mark_failed(clusterPdbId, "makeListOfScores", e)
                            listOfScores.append(self.placeholder_score(clusterPdbId))

                if not matched:
                    listOfScores.append(self.placeholder_score(nativePdbId))

        return sorted(listOfScores, key=lambda x: x[0])

    def makeTable(self, outputFileForTable):
        sortedListOfScores = self.makeListOfScores()
        pdbIDs_natives, _ = self.extractPdbIDs_natives_clusters()

        output = ""
        for nativePdbId in sorted(pdbIDs_natives):
            started = False
            for clusterID, RMSD, TMscore, mccAll, mccCan, mccNoncan in sortedListOfScores:
                if clusterID[:4] == nativePdbId:
                    if not started:
                        output += f"{nativePdbId},,"
                    output += f"{RMSD},{TMscore},{mccCan},{mccNoncan},{mccAll},,"
                    started = True
            if not started:
                output += f"{nativePdbId},,-,-,-,-,-,,"
            output += "\n"

        outputFileForTable.write(output)


if __name__ == "__main__":
    comparing = Comparing("natives/", "models/", "Results_CASP/", RNA=True, permutation=True)
    comparing.pipeline()
    with open("finalResults.csv", "w", encoding="utf-8") as table:
        table.write("PDB ID,,RMSD,TM-score,MCC can,MCC noncan,MCC all\n")
        comparing.makeTable(table)
