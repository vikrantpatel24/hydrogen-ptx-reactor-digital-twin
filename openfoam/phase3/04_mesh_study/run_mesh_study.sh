#!/bin/bash

set -euo pipefail

# Project directories
study_directory="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

phase3_directory="$(dirname "$study_directory")"

baseline_case="$phase3_directory/02_isothermal_porous_300Lh"


# Check OpenFOAM environment
for command in blockMesh topoSet checkMesh simpleFoam python3
do
    command -v "$command" > /dev/null || {
        echo "Command not found: $command"
        exit 1
    }
done


# Execute OpenFOAM command and save its log
run_step()
{
    local log_file="$1"
    shift

    if ! "$@" > "$log_file" 2>&1
    then
        echo "Failed: $*"
        tail -n 40 "$log_file"
        return 1
    fi
}


# Verify mesh and packed-bed cell zone
verify_mesh()
{
    local log_file="$1"
    local expected_cells="$2"

    grep -Fq "Mesh OK." "$log_file" || {
        echo "Mesh quality check failed."
        return 1
    }

    awk -v expected="$expected_cells" '
        $1 == "packedBed" && $2 == expected {
            found = 1
        }
        END {
            exit !found
        }
    ' "$log_file" || {
        echo "Packed-bed cell zone count mismatch."
        return 1
    }
}


# Generate and solve individual mesh case
run_case()
{
    local case_name="$1"
    local radial_cells="$2"
    local axial_cells="$3"

    local case_directory="$study_directory/$case_name"

    local total_cells=$((radial_cells * axial_cells))

    echo
    echo "======================================"
    echo "Case: $case_name"
    echo "Radial cells: $radial_cells"
    echo "Axial cells: $axial_cells"
    echo "Total cells: $total_cells"
    echo "======================================"

    # Preserve previously completed cases
    if [[ -d "$case_directory" ]]
    then
        if [[ -f "$case_directory/log.simpleFoam" &&
              -f "$case_directory/log.checkMesh" ]] &&
           grep -q "SIMPLE solution converged" \
               "$case_directory/log.simpleFoam" &&
           verify_mesh "$case_directory/log.checkMesh" "$total_cells"
        then
            echo "Case already completed. Reusing results."
            return
        fi

        echo "An incomplete case already exists:"
        echo "$case_directory"
        echo "Inspect its logs before restarting."
        return 1
    fi

    # Create fresh simulation case
    mkdir -p "$case_directory/constant"

    cp -a "$baseline_case/0" "$case_directory/"
    cp -a "$baseline_case/system" "$case_directory/"

    # Copy physical model properties only
    for dictionary in transportProperties turbulenceProperties fvOptions
    do
        cp "$baseline_case/constant/$dictionary" \
           "$case_directory/constant/"
    done

    # Change mesh resolution
    sed -i \
        "s/(20 1 450)/($radial_cells 1 $axial_cells)/" \
        "$case_directory/system/blockMeshDict"

    grep -Fq "($radial_cells 1 $axial_cells)" \
        "$case_directory/system/blockMeshDict"

    # Run OpenFOAM utilities
    (
        cd "$case_directory"

        echo "Generating mesh..."
        run_step log.blockMesh blockMesh

        echo "Creating packed-bed cell zone..."
        run_step log.topoSet topoSet

        echo "Checking mesh quality..."
        run_step log.checkMesh checkMesh -allGeometry -allTopology

        verify_mesh log.checkMesh "$total_cells"

        echo "Solving isothermal porous flow..."
        run_step log.simpleFoam simpleFoam

        grep "SIMPLE solution converged" log.simpleFoam

        touch reactor.foam

        echo "Case completed successfully."
    )
}


# Verify existing baseline mesh
echo "Checking existing baseline case..."

(
    cd "$baseline_case"

    run_step "$study_directory/log.baseline.checkMesh" \
        checkMesh -allGeometry -allTopology
)

verify_mesh "$study_directory/log.baseline.checkMesh" 9000

grep -q "SIMPLE solution converged" "$baseline_case/log.simpleFoam"


# Radial mesh sensitivity
run_case radial_coarse 10 450
run_case radial_fine 40 450


# Axial mesh sensitivity
run_case axial_coarse 20 225
run_case axial_fine 20 900


# Combined mesh refinement
run_case combined_fine 40 900


echo
echo "ALL OPENFOAM MESH STUDY CASES COMPLETED"

