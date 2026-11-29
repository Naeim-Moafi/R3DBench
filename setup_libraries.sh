#!/usr/bin/env bash
set -u

# Build/install all C/C++ programs under libraries/ for the benchmarking pipeline.
# Run from the project root:
#   bash setup_libraries.sh
# Optional:
#   bash setup_libraries.sh --clean
#   bash setup_libraries.sh --jobs 8
#   bash setup_libraries.sh --stop-on-error

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIB_DIR="$PROJECT_ROOT/libraries"
LOG_DIR="$PROJECT_ROOT/build_logs"
CLEAN=0
CLEAN_ONLY=0
STOP_ON_ERROR=0
JOBS="${MAKE_JOBS:-1}"

usage() {
    cat <<USAGE
Usage: bash setup_libraries.sh [options]

Options:
  --clean           Run 'make clean' before building each library.
  --clean-only      Only run 'make clean'.
  --jobs N          Use N parallel make jobs. Default: ${JOBS}.
  --stop-on-error   Stop immediately if one library fails. Default: continue.
  -h, --help        Show this help message.

This script builds all Makefile-based C/C++ tools used by the pipeline.
Logs are written to: build_logs/
USAGE
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --clean)
            CLEAN=1
            shift
            ;;
        --clean-only)
            CLEAN_ONLY=1
            shift;;
        --jobs)
            JOBS="$2"
            shift 2
            ;;
        --stop-on-error)
            STOP_ON_ERROR=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Unknown option: $1"
            usage
            exit 2
            ;;
    esac
done

if [[ ! -d "$LIB_DIR" ]]; then
    echo "ERROR: libraries directory not found: $LIB_DIR"
    exit 1
fi

mkdir -p "$LOG_DIR"

find_cxx17_compiler() {
    for cxx in g++ c++ clang++; do
        if command -v "$cxx" >/dev/null 2>&1; then
            echo "$cxx"
            return 0
        fi
    done
    return 1
}

find_cxx20_compiler() {
    # Prefer g++-11 because the 1D2DSimScore Makefiles originally use it.
    for cxx in g++-13 g++-12 g++-11 g++ c++ clang++; do
        if command -v "$cxx" >/dev/null 2>&1; then
            echo "$cxx"
            return 0
        fi
    done
    return 1
}

CXX17="$(find_cxx17_compiler || true)"
CXX20="$(find_cxx20_compiler || true)"

if [[ -z "$CXX17" || -z "$CXX20" ]]; then
    echo "ERROR: no C++ compiler found. Install g++ first."
    echo "Ubuntu/Debian: sudo apt-get install build-essential g++"
    exit 1
fi

# Directories with Makefiles found in this project.
# Kept explicit so the build order is stable and easy to edit.
BUILD_DIRS=(
    "libraries/RMSDwithAllPermutations"
    "libraries/1D2DSimScore/2D_01"
    "libraries/1D2DSimScore/2D_N"
    "libraries/ExtractSeqFromPDB"
    "libraries/DNA2RNA"
    "libraries/Parser_libraries_2/SS_consensus"
    "libraries/USalign"
)

# Expected executable after each build.
EXPECTED_TARGETS=(
    "RMSDwithAllPermutations"
    "2D_01"
    "2D_N"
    "extractSeqFromPDB"
    "DNA2RNA_pdb"
    "find_SS_consensus"
    "USalign"
)

FAILED=()
BUILT=()
CLEANED=()

build_one() {
    local rel_dir="$1"
    local target="$2"
    local abs_dir="$PROJECT_ROOT/$rel_dir"
    local safe_name
    safe_name="$(echo "$rel_dir" | tr '/ ' '__')"
    local log_file="$LOG_DIR/${safe_name}.log"
    local compiler="$CXX17"

    if [[ "$rel_dir" == libraries/1D2DSimScore/* ]]; then
        compiler="$CXX20"
    fi

    if [[ ! -f "$abs_dir/Makefile" ]]; then
        echo "[SKIP] $rel_dir has no Makefile"
        return 0
    fi

    echo "[BUILD] $rel_dir"
    echo "        compiler: $compiler"
    echo "        log:      $log_file"

    {
        echo "==== Building $rel_dir ===="
        echo "Date: $(date)"
        echo "Directory: $abs_dir"
        echo "Compiler: $compiler"
        echo
    } > "$log_file"

    if [[ "$CLEAN" -eq 1 || "$CLEAN_ONLY" -eq 1 ]]; then
        if make -C "$abs_dir" clean >> "$log_file" 2>&1; then
            CLEANED+=("$rel_dir")
        else
            echo "[FAIL] clean failed for $rel_dir"
            FAILED+=("$rel_dir")
            return 1
        fi
    fi

    if [[ "$CLEAN_ONLY" -eq 0 ]]; then
        # LDFLAGS= disables the static linking requested by backbone_design, which is
        # often unavailable on clusters unless static libstdc++/libgcc are installed.
        if make -C "$abs_dir" -j "$JOBS" CXX="$compiler" LDFLAGS= >> "$log_file" 2>&1; then
            if [[ -x "$abs_dir/$target" || -f "$abs_dir/$target" ]]; then
                chmod +x "$abs_dir/$target" 2>/dev/null || true
                echo "[ OK ] $rel_dir -> $target"
                BUILT+=("$rel_dir")
                return 0
            else
                echo "[FAIL] $rel_dir built but expected target missing: $target"
                FAILED+=("$rel_dir")
                return 1
            fi
        else
            echo "[FAIL] $rel_dir"
            echo "       Check: $log_file"
            FAILED+=("$rel_dir")
            return 1
        fi
    fi
}


echo "Project root: $PROJECT_ROOT"
echo "Libraries:    $LIB_DIR"
echo "Logs:         $LOG_DIR"
echo "C++17:        $CXX17"
echo "C++20:        $CXX20"
echo "Make jobs:    $JOBS"
echo

for idx in "${!BUILD_DIRS[@]}"; do
    if ! build_one "${BUILD_DIRS[$idx]}" "${EXPECTED_TARGETS[$idx]}"; then
        if [[ "$STOP_ON_ERROR" -eq 1 ]]; then
            echo
            echo "Stopped because --stop-on-error was used."
            exit 1
        fi
    fi
    echo
done

echo "========== Build summary =========="
echo "Built:  ${#BUILT[@]}"
echo "Failed: ${#FAILED[@]}"
if [[ "$CLEAN_ONLY" -eq 1 ]]; then
    echo "Cleaned: ${#CLEANED[@]}"
fi

if [[ "${#FAILED[@]}" -gt 0 ]]; then
    echo
    echo "FAILED LIBRARIES:"
    for item in "${FAILED[@]}"; do
        echo "  - $item"
    done
    echo
    echo "Check log files in: $LOG_DIR"
    exit 1
fi

echo "All C/C++ libraries built successfully."
