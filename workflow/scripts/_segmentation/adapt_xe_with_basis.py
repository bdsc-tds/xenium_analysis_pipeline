from pathlib import Path
import argparse
import sys
import subprocess
import os
from itertools import chain
import dask.dataframe as dd
import pandas as pd
import geopandas as gpd
import numpy as np
from shapely import Polygon

from bats.pp import load_zarr

sys.path.append(
    os.path.abspath(
        os.path.join(
            os.path.dirname(__file__),
            "..",
        ),
    ),
)
from utils import readwrite


required_files: tuple[tuple[str, ...], ...] = (
    ('experiment.xenium',),
    ('nucleus_boundaries.parquet',),
    ('cell_boundaries.parquet',),
)

optional_files: tuple[tuple[str, ...], ...] = (
    ('morphology_mip.ome.tif',),
)

fuzzy_files: tuple[tuple[tuple[str, ...], ...]] = (
    (
        ('morphology_focus', '*.ome.tif'),
        ('morphology_focus.ome.tif',),
    ),
)

adapt_files: tuple[tuple[str, ...], ...] = (
    ('cells.parquet',),
    ('transcripts.parquet',),
    ('cell_feature_matrix.h5',),
)


def _collect_partition_vertices(
    pdf: pd.DataFrame,
    partition_info=None,
) -> pd.DataFrame:
    part_no = -1 if partition_info is None else partition_info["number"]
    grouped = (
        pdf.groupby(
            "cell_id",
            sort=False,
        )[["vertex_x", "vertex_y"]]
        .agg(list)
        .reset_index()
    )
    grouped["partition_id"] = np.int32(part_no)
    return grouped


def _concat_vertex_lists(
    chunks: pd.Series,
) -> list:
    return list(chain.from_iterable(chunks))


def parse_args():
    sys_args_parser = argparse.ArgumentParser(
        description="Adapt Xenium data files from the results of BASIS."
    )

    sys_args_parser.add_argument(
        "--in_xe",
        required=True,
        type=str,
        help="path to the folder of Xenium data",
    )

    sys_args_parser.add_argument(
        "--in_basis",
        required=True,
        type=str,
        help="path to the folder of BASIS results",
    )

    sys_args_parser.add_argument(
        "--out",
        required=True,
        type=str,
        help="path to the output folder",
    )

    sys_args_parser.add_argument(
        "-l",
        type=str,
        default=None,
        help="path to the log file",
    )

    ret = sys_args_parser.parse_args()
    
    assert Path(ret.in_xe).exists() and Path(ret.in_basis).exists()

    Path(ret.out).mkdir(
        parents=True,
        exist_ok=True,
    )

    return ret


def create_in_out_paths(
    in_path: Path | None,
    out_path: Path | None,
    pat: tuple[str, ...],
    mkdir_out: bool = True,
) -> tuple[Path | None, Path | None]:
    assert not (in_path is None and out_path is None)
    assert len(pat) > 0
    
    ret_i: Path | None = in_path
    ret_o: Path | None = out_path
    
    for k in range(len(pat) - 1):
        if pat[k] is not None and len(pat[k]) > 0:
            if ret_i is not None:
                ret_i = ret_i / pat[k]
            if ret_o is not None:
                ret_o = ret_o / pat[k]
    
    if ret_o is not None and mkdir_out:
        ret_o.mkdir(
            parents=True,
            exist_ok=True,
        )
    return ret_i, ret_o


def cp_xe_files(
    xe_dir: Path,
    out_dir: Path,
    required_files: tuple[tuple[str, ...], ...],
    optional_files: tuple[tuple[str, ...], ...],
    fuzzy_files: tuple[tuple[tuple[str, ...], ...]],
) -> None:
    for i in required_files:
        p_i, p_o = create_in_out_paths(
            xe_dir,
            out_dir,
            i,
        )
        assert p_i is not None and p_o is not None
        _f = p_i / i[-1]
        assert _f.exists(), f"Error! File not found: {_f}"
        subprocess.run(["cp", _f, p_o])
    
    for i in optional_files:
        p_i, p_o = create_in_out_paths(
            xe_dir,
            out_dir,
            i,
            False,
        )
        assert p_i is not None and p_o is not None
        _f = p_i / i[-1]
        if _f.exists():
            p_o.mkdir(
                parents=True,
                exist_ok=True,
            )
            subprocess.run(["cp", _f, p_o])
    
    for i in fuzzy_files:
        matched: bool = False
        for j in i:
            if matched:
                break
            
            p_i, p_o = create_in_out_paths(
                xe_dir,
                out_dir,
                j,
                False,
            )
            assert p_i is not None and p_o is not None
            
            for k in p_i.glob(j[-1]):
                p_o.mkdir(
                    parents=True,
                    exist_ok=True,
                )
                subprocess.run(["cp", k, p_o])
                if not matched:
                    matched = True


def process_nuc_boundary(
    xe_dir: Path,
    required_files: tuple[tuple[str, ...], ...],
) -> gpd.GeoDataFrame:
    for i in required_files:
        if i[-1] == 'nucleus_boundaries.parquet':
            p_i, _ = create_in_out_paths(
                xe_dir,
                None,
                i,
                False,
            )
            assert p_i is not None
            
            ddf = dd.read_parquet(
                p_i / i[-1],
                columns=[
                    "cell_id",
                    "vertex_x",
                    "vertex_y",
                ],
            )

            grouped_meta = pd.DataFrame(
                {
                    "cell_id": pd.Series(dtype=object),
                    "vertex_x": pd.Series(dtype=object),
                    "vertex_y": pd.Series(dtype=object),
                    "partition_id": pd.Series(dtype=np.int32),
                },
            )
            grouped_vertices = ddf.map_partitions(
                _collect_partition_vertices,
                meta=grouped_meta,
            ).compute()

            grouped_vertices = grouped_vertices.sort_values(
                "partition_id",
                kind="stable",
            )
            merged_vertices = grouped_vertices.groupby(
                "cell_id",
                sort=False,
            ).agg(
                {
                    "vertex_x": _concat_vertex_lists,
                    "vertex_y": _concat_vertex_lists,
                },
            )

            nucleus_geometry = pd.Series(
                data=[
                    Polygon(
                        zip(
                            xs,
                            ys,
                            strict=True,
                        ),
                    )
                    for xs, ys in zip(
                        merged_vertices["vertex_x"],
                        merged_vertices["vertex_y"],
                        strict=True,
                    )
                ],
                index=merged_vertices.index,
                name="nucleus_geometry",
            )
            return gpd.GeoDataFrame(
                data={"nucleus_geometry": nucleus_geometry},
                geometry="nucleus_geometry",
            )
    
    raise RuntimeError(f"Error! Cannot find 'nucleus_boundaries.parquet' in {xe_dir}")


def adapt_cells_info(
    basis,
    xe_dir: Path,
    out_dir: Path,
    cells_info: tuple[str, ...],
) -> None:
    p_i, p_o = create_in_out_paths(
        xe_dir,
        out_dir,
        cells_info,
    )
    assert p_i is not None and p_o is not None
    
    basis_cnts = pd.DataFrame(
        data={
            "cell_id": basis.tables["probabilistic_adata"].obs["cell_id"].values,
            "cnt": basis.tables["probabilistic_adata"].layers["integer_counts"].sum(axis=1).astype(dtype=np.int32),
        },
    )
    
    c_info = pd.read_parquet(
        p_i / cells_info[-1],
    )
    
    c_info["transcript_counts"] = c_info["cell_id"].map(
        basis_cnts.set_index("cell_id")["cnt"]
    ).fillna(0)
    
    c_info["total_counts"] = c_info[
        [
            "transcript_counts",
            "control_probe_counts",
            "control_codeword_counts",
            "unassigned_codeword_counts",
            "deprecated_codeword_counts",
        ]
    ].sum(axis=1).astype(dtype=np.int32)
    
    c_info.to_parquet(
        p_o / cells_info[-1],
    )


def adapt_ts_info(
    basis,
    xe_dir: Path,
    out_dir: Path,
    ts_info: tuple[str, ...],
    nuc_boundary: gpd.GeoDataFrame,
) -> None:
    p_i, p_o = create_in_out_paths(
        xe_dir,
        out_dir,
        ts_info,
    )
    assert p_i is not None and p_o is not None
    
    ts2cell = pd.DataFrame(
        data={
            "transcript_id": basis["transcripts"]["transcript_id"],
            "cell_id": basis["probabilistic_adata"].obs["cell_id"].iloc[basis["probabilistic_adata"].uns["optimized_transcript2cell_assignments"]].reset_index(drop=True)
        }
    )
    
    t_info = pd.read_parquet(
        p_i / ts_info[-1],
    )
    
    t_info["cell_id"] = t_info["transcript_id"].map(ts2cell.set_index("transcript_id")["cell_id"]).fillna("UNASSIGNED")

    joint_df = pd.merge(
        t_info[
            [
                "transcript_id",
                "x_location",
                "y_location",
                "cell_id",
            ]
        ],
        nuc_boundary.reset_index()[["cell_id", "nucleus_geometry"]],
        how="inner",
        on="cell_id",
    )

    if len(joint_df) > 0:
        n_partitions = max(1, min(os.cpu_count() or 1, len(joint_df) // 200_000 + 1))
        joint_ddf = dd.from_pandas(joint_df, npartitions=n_partitions)

        def _calc_nucleus_distance(pdf: pd.DataFrame) -> pd.DataFrame:
            transcript_geometry = gpd.points_from_xy(
                pdf["x_location"],
                pdf["y_location"],
            )
            nucleus_distance = gpd.GeoSeries(
                transcript_geometry,
                index=pdf.index,
            ).distance(
                gpd.GeoSeries(
                    pdf["nucleus_geometry"],
                    index=pdf.index,
                ),
            )
            ret = pd.DataFrame(
                {
                    "transcript_id": pdf["transcript_id"],
                    "nucleus_distance_new": nucleus_distance.astype(np.float32),
                    "overlaps_nucleus_new": (nucleus_distance > 0.0).astype(np.int8),
                },
                index=pdf.index,
            )
            return ret

        joint_dist = joint_ddf.map_partitions(
            _calc_nucleus_distance,
            meta=pd.DataFrame(
                {
                    "transcript_id": pd.Series(dtype=t_info["transcript_id"].dtype),
                    "nucleus_distance_new": pd.Series(dtype=np.float32),
                    "overlaps_nucleus_new": pd.Series(dtype=np.int8),
                },
            ),
        ).compute()

        t_info = t_info.merge(
            joint_dist,
            on="transcript_id",
            how="left",
        )
        t_info["nucleus_distance"] = t_info["nucleus_distance_new"].fillna(t_info["nucleus_distance"])
        t_info["overlaps_nucleus"] = t_info["overlaps_nucleus_new"].fillna(t_info["overlaps_nucleus"])
        t_info = t_info.drop(
            columns=[
                "nucleus_distance_new",
                "overlaps_nucleus_new",
            ],
        )
    
    t_info.to_parquet(
        p_o / ts_info[-1],
    )


def export_cnt_mtx(
    basis,
    out_dir: Path,
    cnt_mtx_info: tuple[str, ...],
) -> None:
    _, p_o = create_in_out_paths(
        None,
        out_dir,
        cnt_mtx_info,
    )
    assert p_o is not None
    
    basis["probabilistic_adata"].X = basis["probabilistic_adata"].layers["integer_counts"]
    
    readwrite.write_10X_h5(
        basis["probabilistic_adata"],
        str(p_o / cnt_mtx_info[-1]),
    )


def adapt_xe_files(
    basis,
    xe_dir: Path,
    out_dir: Path,
    adapt_files: tuple[tuple[str, ...], ...],
    nuc_boundary: gpd.GeoDataFrame,
) -> None:
    for i in adapt_files:
        assert len(i) > 0
        if i[-1] == "cells.parquet":
            adapt_cells_info(
                basis,
                xe_dir,
                out_dir,
                i,
            )
        elif i[-1] == 'transcripts.parquet':
            adapt_ts_info(
                basis,
                xe_dir,
                out_dir,
                i,
                nuc_boundary,
            )
        elif i[-1] == 'cell_feature_matrix.h5':
            export_cnt_mtx(
                basis,
                out_dir,
                i,
            )


if __name__ == "__main__":
    args = parse_args()

    if args.l is not None:
        old_stdout = sys.stdout
        old_stderr = sys.stderr

        _log = open(args.l, "w", encoding="utf-8")

        sys.stdout = _log
        sys.stderr = _log

    cp_xe_files(
        Path(args.in_xe),
        Path(args.out),
        required_files,
        optional_files,
        fuzzy_files,
    )
    
    nuc_boundary = process_nuc_boundary(
        Path(args.in_xe),
        required_files,
    )
    
    adapt_xe_files(
        load_zarr(args.in_basis),
        Path(args.in_xe),
        Path(args.out),
        adapt_files,
        nuc_boundary,
    )

    if args.l is not None:
        _log.close()
        sys.stdout = old_stdout
        sys.stderr = old_stderr
