# Semi-supervised BASIS: the rules of BASIS (_segmentation/basis.smk), with the cell type annotation as another input.

_SEMI_BASIS_DIR: str = f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}'


def get_input2runSemiBasisPreprocess(wildcards) -> dict[str, str]:
    prefix: str = f'{config["output_path"]}/cell_type_annotation/{wildcards.compact_segmentation_id}/{wildcards.sample_id}/{wildcards.normalisation_id}/{wildcards.annotation_id}'
    ret: dict[str, str] = {
        "data_dir": get_input2runBasisPreprocess(wildcards),
        "labels": f"{prefix}/labels.parquet",
    }

    if get_basis_option(wildcards, "use_scores", False):
        ret["scores"] = f"{prefix}/scores.parquet"

    return ret


use rule runBasisPreprocess as runSemiBasisPreprocess with:
    input:
        unpack(get_input2runSemiBasisPreprocess)
    output:
        directory(f"{_SEMI_BASIS_DIR}/raw_results/preprocess.zarr")
    log:
        f"{_SEMI_BASIS_DIR}/logs/runSemiBasisPreprocess.log"
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"
    params:
        labels=lambda wildcards, input: f"--cell-labels {input.labels}" + (f" --scores-file {input.scores}" if "scores" in input.keys() else "")

use rule runBasisSegment as runSemiBasisSegment with:
    input:
        f"{_SEMI_BASIS_DIR}/raw_results/preprocess.zarr"
    output:
        directory(f"{_SEMI_BASIS_DIR}/raw_results/seg.zarr")
    log:
        f"{_SEMI_BASIS_DIR}/logs/runSemiBasisSegment.log"
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"

use rule checkBasis as checkSemiBasis with:
    input:
        preprocess=f"{_SEMI_BASIS_DIR}/raw_results/preprocess.zarr",
        seg=f"{_SEMI_BASIS_DIR}/raw_results/seg.zarr"
    output:
        f"{_SEMI_BASIS_DIR}/raw_results/checks.json"
    log:
        f"{_SEMI_BASIS_DIR}/logs/checkSemiBasis.log"
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"

use rule runBasis2Baysor as runSemiBasis2Baysor with:
    input:
        data_dir=get_input2runBasisPreprocess,
        seg=f"{_SEMI_BASIS_DIR}/raw_results/seg.zarr",
        checks=f"{_SEMI_BASIS_DIR}/raw_results/checks.json"
    output:
        temp(f"{_SEMI_BASIS_DIR}/processed_results/basis_transcripts.csv"),
        f"{_SEMI_BASIS_DIR}/processed_results/basis_cell_polygons.geojson",
        f"{_SEMI_BASIS_DIR}/processed_results/basis_cells.parquet"
    log:
        f"{_SEMI_BASIS_DIR}/logs/runSemiBasis2Baysor.log"
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"

use rule extractExpectedCountsFromBasis as extractExpectedCountsFromSemiBasis with:
    input:
        seg=f"{_SEMI_BASIS_DIR}/raw_results/seg.zarr",
        checks=f"{_SEMI_BASIS_DIR}/raw_results/checks.json"
    output:
        f"{_SEMI_BASIS_DIR}/processed_results/expected_counts.parquet"
    log:
        f"{_SEMI_BASIS_DIR}/logs/extractExpectedCountsFromSemiBasis.log"
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"

use rule normaliseBasis as normaliseSemiBasis with:
    input:
        data_dir=get_input2runBasisPreprocess,
        transcripts=f"{_SEMI_BASIS_DIR}/processed_results/basis_transcripts.csv",
        polygons=f"{_SEMI_BASIS_DIR}/processed_results/basis_cell_polygons.geojson"
    output:
        directory(f"{_SEMI_BASIS_DIR}/normalised_results")
    log:
        f"{_SEMI_BASIS_DIR}/logs/normaliseSemiBasis.log"
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"
