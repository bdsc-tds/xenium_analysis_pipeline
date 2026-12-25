"""
Utility functions for processing the configuration dictionary to prepare for the execution of the workflow. The configuration dictionary parsed automatically by Snakemake will be modified in place.
"""

from typing import Any, Callable

import re
import os
import yaml
import pandas as pd

import config_constants as cc


def extract_layers_from_experiments(
    experiments: list[str] | str,
    layers: list[int] | int,
    sep_in: str = os.path.sep,
    sep_out: str | None = os.path.sep,
    maxsplit: int = -1,
) -> list[Any]:
    """Extract layers from experiments.

    Args:
        experiments (list[str] | str): Input experiments.
        layers (list[int] | int): Layers to be extracted.
        sep_in (str, optional): Separator used in the input experiments. Defaults to os.path.sep.
        sep_out (str | None, optional): Separator to be used for the extracted layers. Defaults to os.path.sep.
        maxsplit (int, optional): Maximum number of splits. Defaults to -1.

    Returns:
        list[Any]: A list of extracted layers.
    """
    ret: list[Any] = []

    experiments = _convert2list(experiments, match_length=False)
    layers = sorted(_convert2list(layers, match_length=False))

    for i in experiments:
        j = i.split(
            sep_in,
            maxsplit=maxsplit,
        )
        assert max(layers) < len(j)

        vals: list[str] = [j[k] for k in layers]
        if sep_out is not None:
            ret.append(sep_out.join(vals))
        else:
            ret.append(vals)

    return ret


def set_dict_value(
    x: dict[str | int | float | tuple, Any],
    *keys: str | int | float | tuple,
    value: Any,
    force: bool = True,
):
    """Assign the value in a dictionary in place located by keys.

    Args:
        x (dict[str  |  int  |  float  |  tuple, Any]): A dictionary.
        *keys (str | int | float | tuple): Keys in the given dictionary to locate the value.
        value (Any): The value to be assigned.
        force (bool, optional): Whether to create an empty dictionary if certain keys are not found. Defaults to True.

    Raises:
        KeyError: If some keys are not found in the given dictionary and an empty dictionary will not be created.
    """
    for k in range(len(keys) - 1):
        if keys[k] not in x:
            if force:
                x[keys[k]] = {}
            else:
                raise KeyError(f"Error! {keys[k]} is not in {list(x.keys())}")

        x = x[keys[k]]

    x[keys[-1]] = value


def get_dict_value(
    x: dict[Any, Any] | None,
    *keys: str | int | float | tuple,
    replace_none: Any = None,
    inexist_key_ok: bool = False,
    regex: bool = False,
) -> Any:
    """Get a value from a given dictionary using given keys.

    Args:
        x (dict[Any, Any]): A dictionary from which a value is retrieved.
        replace_none (Any, optional): Replacement value if the retrieved value is `None`. Defaults to None.

    Raises:
        KeyError: When a given key is not in the dictionary.

    Returns:
        Any: Retrieved value.
    """
    if x is not None:
        for k in keys:
            matched_key: str = ""

            if regex:
                matched_keys: list[str] = [
                    i for i in x.keys() if re.match(k, i) is not None
                ]

                if len(matched_keys) > 1:
                    raise KeyError(f"Error! Multiple keys {k} found: {matched_keys}")

                if len(matched_keys) == 1:
                    matched_key = matched_keys[0]
            else:
                if k in x:
                    matched_key = k

            if matched_key != "":
                x = x[matched_key]
            elif inexist_key_ok:
                x = None
                break
            else:
                raise KeyError(f"Error! Key {k} is not in {list(x.keys())}")

    if x is None:
        return replace_none
    return x


def _convert2list(
    x: Any, length: int = 1, *, match_length: bool = True, convert2list: bool = True
) -> list | tuple | set:
    assert length > 0

    if not isinstance(x, (list, set, tuple)) or not match_length and length > 1:
        return [x] * length

    if match_length and len(x) == 1:
        return (x if isinstance(x, list) else list(x)) * length

    if (not match_length and length == 1) or (match_length and len(x) == length):
        return x if (isinstance(x, list) or not convert2list) else list(x)

    raise RuntimeError(f"Error! Cannot convert {x} to a list with length {length}.")


def _merge_flattened_lists(
    left: list,
    right: list,
    *,
    pad_layers: dict[int, int | float | str | None] | None = None,
) -> list:
    if len(left) < len(right):
        less = left
        more = right
    else:
        less = right
        more = left

    if len(less) == 0:
        return more

    ret: list = []

    if pad_layers is None:
        assert len(left) == len(right)
    else:
        if len(left) == len(right):
            pad_layers = None

    idx_less: int = 0
    for idx, e in enumerate(more):
        assert isinstance(e, list)

        if pad_layers is None or idx not in pad_layers:
            assert isinstance(less[idx_less], list)

            ret.append([*e, *less[idx_less]])
            idx_less += 1
        else:
            ret.append(
                [
                    *e,
                    *_convert2list(pad_layers[idx], len(less[0])),
                ]
            )

    return ret


def _merge_dicts(
    x: list[dict | None] | set[dict | None] | tuple[dict | None], exist_ok: bool = False
) -> dict | None:
    def __merge_to(keep: Any, add: Any, *, exist_ok: bool = False) -> dict | list:
        assert keep is not None and add is not None

        if add is None or isinstance(add, (dict, list)) and len(add) == 0:
            return keep

        if isinstance(keep, dict) + isinstance(add, dict) == 1:
            raise RuntimeError(
                f"Error! Cannot merge as at least one of the following is not a dictionary: {keep}, {add}"
            )

        if isinstance(keep, dict) + isinstance(add, dict) == 0:
            return [
                *_convert2list(keep, match_length=False),
                *_convert2list(add, match_length=False),
            ]

        for k, v in add.items():
            if k is None:
                continue

            if k in keep:
                if exist_ok:
                    keep[k] = __merge_to(keep[k], v, exist_ok=exist_ok)
                else:
                    raise RuntimeError(f"Error! Duplicate keys {k} found.")
            else:
                keep[k] = v

        return keep

    if len(x) == 0:
        return None

    ret: dict = {}

    for i in x:
        if i is None:
            continue

        ret = __merge_to(ret, i, exist_ok=exist_ok)

    return ret if len(ret) > 0 else None


def _flatten_struct(
    x: Any,
    *,
    layer: int = 0,
    key_layer2pat_include: dict[tuple[int, ...] | str, str | Callable] | None = None,
    key_layer2pat_exclude: dict[tuple[int, ...] | str, str | Callable] | None = None,
    pad_layers: dict[int, int | float | str | None] | None = None,
) -> tuple[list[Any], ...]:
    if key_layer2pat_include is None:
        key_layer2pat_include = {"_": r"^(?!_+).+"}

    def __is_key4layer(
        _key: str,
        _layer: int,
        key_layer2pat: dict[tuple[int, ...] | str, str | Callable],
    ) -> bool:
        assert key_layer2pat is not None
        for k, v in key_layer2pat.items():
            if k == "_" or _layer in k:
                if isinstance(v, str):
                    return re.match(v, _key) is not None
                return v(_key)
        return False

    ret: list = []

    if isinstance(x, dict):
        for key, value in x.items():
            if key_layer2pat_exclude is not None and __is_key4layer(
                key, layer, key_layer2pat_exclude
            ):
                continue

            if __is_key4layer(key, layer, key_layer2pat_include):
                flattened = _flatten_struct(
                    value,
                    layer=layer + 1,
                    key_layer2pat_include=key_layer2pat_include,
                    key_layer2pat_exclude=key_layer2pat_exclude,
                    pad_layers=pad_layers,
                )

                if len(flattened) == 0:
                    flattened = ([key],)
                else:
                    flattened = _convert2list(key, len(flattened[0])), *list(flattened)

                ret = _merge_flattened_lists(
                    ret, list(flattened), pad_layers=pad_layers
                )

        return tuple(ret)
    else:
        _ret = _convert2list(x, len(x) if isinstance(x, (list, set, tuple)) else 1)

        for i in _ret:
            if (
                i is not None
                and key_layer2pat_exclude is not None
                and __is_key4layer(i, layer, key_layer2pat_exclude)
            ):
                continue

            if i is None or __is_key4layer(i, layer, key_layer2pat_include):
                ret.append(i)

        return (ret,)


def _collect_experiments(
    flattened: tuple[list[str | int | float], ...],
    layer: int,
    *,
    drop_layers: tuple[int, ...] | None = None,
    key_func: Callable = os.path.sep.join,
    val_func: Callable | None = os.path.sep.join,
    key_val_func: Callable | None = lambda ks, vs: os.path.sep.join(ks + vs),
    vals_func: Callable | None = None,
    simplify: Callable | None = None,
) -> dict[str, Any]:
    assert 0 <= layer < len(flattened)

    for i in range(1, len(flattened)):
        assert len(flattened[0]) == len(flattened[i])

    ret: dict[str, Any] = {}

    for idx, _ in enumerate(flattened[0]):
        k: str = key_func(
            [
                flattened[i][idx]
                for i in range(layer + 1)
                if drop_layers is None or i not in drop_layers
            ]
        )

        if k == "":
            raise KeyError("Error! Invalid empty key generated.")

        v: tuple[str | int | float, ...] | str | int | float = ()
        for i in range(layer + 1, len(flattened)):
            if drop_layers is None or i not in drop_layers:
                v += (flattened[i][idx],)

        if val_func is not None:
            v = val_func(v)

        if key_val_func is not None:
            v = key_val_func(
                _convert2list(k, match_length=False),
                _convert2list(v, match_length=False, convert2list=False),
            )

        if isinstance(v, (list, tuple)) and len(v) == 1:
            v = v[0]

        if k not in ret:
            ret[k] = []
        ret[k].append(v)

    if vals_func is not None:
        for key, value in ret.items():
            ret[key] = vals_func(value)

    if simplify is not None:
        return simplify(ret)

    return ret


def _process_experiments(file_path: str, root_path: str) -> tuple[Any, ...]:
    if not os.path.isabs(file_path):
        file_path = os.path.join(root_path, file_path)

    if not os.path.isfile(file_path):
        raise FileNotFoundError(
            f"Error! File containing experiment information does not exist: {file_path}"
        )

    with open(file_path, "r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh)

    flattened = _flatten_struct(
        data,
        key_layer2pat_exclude={
            "_": "|".join(
                [
                    cc.EXPERIMENTS_CONFIG_PATH_NAME,
                    cc.EXPERIMENTS_BASE_PATH_NAME,
                    cc.EXPERIMENTS_COLLECTIONS_NAME,
                    cc.EXPERIMENTS_GENE_PANEL_FILES_NAME,
                    cc.EXPERIMENTS_GENE_PANEL_EXTRA_STAIN_NAME,
                    cc.EXPERIMENTS_GENE_PANEL_QC_NAME,
                    cc.EXPERIMENTS_GENE_PANEL_TARGET_COUNTS_NAME,
                    cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME,
                    cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_SEMI_BASIS_LEVELS_NAME,
                ]
            )
        },
    )

    conditions_level: dict[str, Any] = _collect_experiments(flattened, 0)
    gene_panels_level: dict[str, Any] = _collect_experiments(flattened, 1)
    donors_level: dict[str, Any] = _collect_experiments(flattened, 2)
    samples_level: dict[str, Any] = _collect_experiments(flattened, 3)

    wildcards: dict[str, Any] = {}
    wildcards[cc.WILDCARDS_CONDITIONS_NAME] = list(conditions_level.keys())
    wildcards[cc.WILDCARDS_GENE_PANELS_NAME] = list(gene_panels_level.keys())
    wildcards[cc.WILDCARDS_DONORS_NAME] = list(donors_level.keys())
    wildcards[cc.WILDCARDS_SAMPLES_NAME] = list(samples_level.keys())

    collections: dict[str, Any] = {}
    collections[cc.EXPERIMENTS_COLLECTIONS_CONDITIONS_NAME] = conditions_level
    collections[cc.EXPERIMENTS_COLLECTIONS_GENE_PANELS_NAME] = gene_panels_level
    collections[cc.EXPERIMENTS_COLLECTIONS_DONORS_NAME] = donors_level

    gene_panel_files: dict[str, Any] = _collect_experiments(
        _flatten_struct(
            data,
            key_layer2pat_include={
                (0, 1, 3): r"^(?!_+).+",
                (2,): cc.EXPERIMENTS_GENE_PANEL_FILES_NAME,
            },
            key_layer2pat_exclude={
                "_": "|".join(
                    [
                        cc.EXPERIMENTS_CONFIG_PATH_NAME,
                        cc.EXPERIMENTS_BASE_PATH_NAME,
                        cc.EXPERIMENTS_COLLECTIONS_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_EXTRA_STAIN_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_QC_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_TARGET_COUNTS_NAME,
                        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME,
                        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_SEMI_BASIS_LEVELS_NAME,
                    ]
                )
            },
        ),
        1,
        drop_layers=(2,),
        val_func=None,
        key_val_func=None,
        simplify=lambda x: {k: v[0] if len(v) == 1 else v for k, v in x.items()},
    )

    def extra_extra_sanity_check(x: dict[str, Any]) -> dict[str, Any]:
        values: tuple = ("boundary", "interior")

        for _, v in x.items():
            assert len(v) == len(values)

            for _k in v:
                assert _k in values

        return x

    extra_stains: dict[str, Any] = _collect_experiments(
        _flatten_struct(
            data,
            key_layer2pat_include={
                (0, 1): r"^(?!_+).+",
                (2,): cc.EXPERIMENTS_GENE_PANEL_EXTRA_STAIN_NAME,
                (3,): lambda v: v in ("boundary", "interior"),
                (4,): lambda v: isinstance(v, bool),
            },
            key_layer2pat_exclude={
                (0, 1, 2, 3): "|".join(
                    [
                        cc.EXPERIMENTS_CONFIG_PATH_NAME,
                        cc.EXPERIMENTS_BASE_PATH_NAME,
                        cc.EXPERIMENTS_COLLECTIONS_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_FILES_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_QC_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_TARGET_COUNTS_NAME,
                        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME,
                    ]
                )
            },
        ),
        1,
        drop_layers=(2,),
        val_func=lambda vs: {vs[0]: vs[1]},
        key_val_func=None,
        vals_func=_merge_dicts,
        simplify=extra_extra_sanity_check,
    )

    gene_panel_qc_thresholds = _collect_experiments(
        _flatten_struct(
            data,
            key_layer2pat_include={
                (0, 1, 3): r"^(?!_+).+",
                (2,): cc.EXPERIMENTS_GENE_PANEL_QC_NAME,
                (4,): lambda v: (
                    v == "Inf" if isinstance(v, str) else isinstance(v, (int, float))
                ),
            },
            key_layer2pat_exclude={
                (0, 1, 2, 3): "|".join(
                    [
                        cc.EXPERIMENTS_CONFIG_PATH_NAME,
                        cc.EXPERIMENTS_BASE_PATH_NAME,
                        cc.EXPERIMENTS_COLLECTIONS_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_FILES_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_EXTRA_STAIN_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_TARGET_COUNTS_NAME,
                        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME,
                    ]
                ),
            },
            pad_layers={3: None},
        ),
        1,
        drop_layers=(2,),
        val_func=lambda vs: (
            None if vs[0] is None else ({vs[0]: vs[1]} if len(vs) > 1 else vs[0])
        ),
        key_val_func=None,
        vals_func=_merge_dicts,
        simplify=lambda x: {k: v for k, v in x.items() if v is not None and len(v) > 0},
    )

    gene_panel_target_counts = _collect_experiments(
        _flatten_struct(
            data,
            key_layer2pat_include={
                (0, 1): r"^(?!_+).+",
                (2,): cc.EXPERIMENTS_GENE_PANEL_TARGET_COUNTS_NAME,
                (3,): lambda v: isinstance(v, (int, float, list)),
            },
            key_layer2pat_exclude={
                (0, 1, 2): "|".join(
                    [
                        cc.EXPERIMENTS_CONFIG_PATH_NAME,
                        cc.EXPERIMENTS_BASE_PATH_NAME,
                        cc.EXPERIMENTS_COLLECTIONS_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_FILES_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_EXTRA_STAIN_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_QC_NAME,
                        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME,
                    ]
                ),
            },
        ),
        1,
        drop_layers=(2,),
        val_func=None,
        key_val_func=None,
        vals_func=lambda v: (
            None
            if v is None or (isinstance(v, (list, tuple)) and all(i is None for i in v))
            else v
        ),
        simplify=None,
    )

    cell_type_annotation = _collect_experiments(
        _flatten_struct(
            data,
            key_layer2pat_include={
                (0, 2, 3, 4): r"^(?!_+).+",
                (1,): cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME,
                (5,): lambda v: isinstance(v, (int, str)),
            },
            key_layer2pat_exclude={
                (0, 1, 2, 3, 4): "|".join(
                    [
                        cc.EXPERIMENTS_CONFIG_PATH_NAME,
                        cc.EXPERIMENTS_BASE_PATH_NAME,
                        cc.EXPERIMENTS_COLLECTIONS_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_FILES_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_EXTRA_STAIN_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_QC_NAME,
                        cc.EXPERIMENTS_GENE_PANEL_TARGET_COUNTS_NAME,
                        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_SEMI_BASIS_LEVELS_NAME,
                    ]
                ),
            },
        ),
        0,
        drop_layers=(1,),
        val_func=lambda v: ({os.path.join(v[0], v[1]): {v[2]: v[3]}}),
        key_val_func=None,
        vals_func=lambda x: _merge_dicts(x, exist_ok=True),
    )

    # Annotation levels given to semi-supervised BASIS, as {condition: {"approach/reference": levels}}
    semi_basis_levels: dict[str, Any] = {}
    for cond in [k for k in data if not k.startswith("_")]:
        for approach, refs in (data[cond].get(cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME) or {}).items():
            for name, ref in refs.items():
                levels: list[str] = [i for i in ref.get(cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_SEMI_BASIS_LEVELS_NAME) or [] if i is not None]
                if not set(levels) <= set(ref.get(cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_LEVELS_NAME) or []):
                    raise RuntimeError(f"Error! Unknown level in {levels} for semi-supervised BASIS ({cond}, {name}).")
                semi_basis_levels.setdefault(cond, {})[os.path.join(approach, name)] = levels

    return (
        wildcards,
        data[cc.EXPERIMENTS_BASE_PATH_NAME],
        collections,
        gene_panel_files,
        extra_stains,
        gene_panel_qc_thresholds,
        gene_panel_target_counts,
        cell_type_annotation,
        semi_basis_levels,
    )


def _process_basis(
    opts: dict[str, Any],
    methods: list[str],
    name: str,
) -> tuple[list[str], list[str], dict[str, Any]]:
    """Expand the methods `{name}_expected` and `{name}_mode` into the BASIS versions in `_config`.

    Args:
        opts (dict[str, Any]): Options of BASIS (`name` is `basis`) or semi-supervised BASIS (`semi_basis`).
        methods (list[str]): Methods in the config.
        name (str): `basis` or `semi_basis`.

    Returns:
        tuple[list[str], list[str], dict[str, Any]]: Methods, runs (`{name}` for one config file, otherwise
        `{name}_{version}`; expected and mode counts share a run), and the options of each run.
    """
    kinds: list[str] = [m.removeprefix(f"{name}_") for m in methods if m.startswith(f"{name}_")]
    if len(kinds) == 0:
        return [], [], {}

    cfg: str | dict[str, str] = opts["_config"]
    runs: dict[str, Any] = {name: opts} if isinstance(cfg, str) else {f"{name}_{k}": opts | {"_config": v} for k, v in cfg.items()}

    return [f"{r}_{k}" for r in runs for k in kinds], list(runs), runs


def _process_segmentation(
    data: dict[str, Any],
) -> tuple[list[str], list[str], dict[str, Any]]:
    methods: list[str] = []
    compact_methods: list[str] = []
    ret: dict[str, Any] = {}

    _methods: list[str] = get_dict_value(data, "methods")

    if len(_methods) == 0:
        raise RuntimeError("Error! At least one segmentation method should be used.")

    for m in _methods:
        if m in ["10x_mm", "10x"]:
            exp_vals: list[int] = _convert2list(
                get_dict_value(data, m, "expansion-distance"), match_length=False
            )

            if len(exp_vals) == 0:
                raise RuntimeError(
                    "Error! At least one value for 'expansion-distance' in the config file must be specified."
                )

            methods_ext = ["_".join([m, "".join([str(i), "um"])]) for i in exp_vals]
            methods.extend(methods_ext)
            compact_methods.extend(methods_ext)

            tmp = {}
            for k, v in get_dict_value(data, m).items():
                assert k not in tmp

                _v = _convert2list(v, len(exp_vals), match_length=len(exp_vals) != 1)

                if len(exp_vals) != len(_v):
                    raise ValueError(
                        f"Error! Extra elements specified for segmentation method {m}: {k}. Expect {len(exp_vals)} elements, while {len(_v)} provided."
                    )

                if k in ["boundary-stain", "interior-stain"]:
                    continue

                if k == "_other_options":
                    _tmp: list[str | None] = []

                    for __v in _v:
                        __tmp: list[str] = []

                        if (
                            re.match(
                                r"^10x.*",
                                m,
                                flags=re.IGNORECASE,
                            )
                            is not None
                        ):
                            if __v is not None:
                                prev_kept: bool = False

                                for elem in __v.split():
                                    if elem.startswith("--"):
                                        if elem in [
                                            "--boundary-stain",
                                            "--interior-stain",
                                        ]:
                                            prev_kept = False
                                        else:
                                            prev_kept = True
                                            __tmp.append(elem)
                                    elif prev_kept:
                                        __tmp.append(elem)

                        if m == "10x":
                            __tmp.extend(
                                [
                                    "--boundary-stain",
                                    "disable",
                                    "--interior-stain",
                                    "disable",
                                ]
                            )

                        if len(__tmp) > 0:
                            _tmp.append(" ".join(__tmp))
                        else:
                            _tmp.append(None)

                    tmp[k] = _tmp
                else:
                    tmp[k] = _v

            for idx, val in enumerate(methods_ext):
                ret[val] = {}

                for k, v in tmp.items():
                    ret[val][k] = v[idx]
        elif not m.startswith("basis_"):
            methods.append(m)

            if m.startswith("proseg"):
                if "proseg" not in compact_methods:
                    compact_methods.append("proseg")
            else:
                compact_methods.append(m)

    # BASIS starts from one of the segmentations above
    _basis = _process_basis(data.get("basis"), data["methods"], "basis")
    if len(_basis[0]) > 0:
        assert data["basis"]["load_from"] in ["raw", *compact_methods], f'Error! BASIS starts from {data["basis"]["load_from"]}, which will not be run.'

    return methods + _basis[0], compact_methods + _basis[1], ret | _basis[2]


def _process_seurat_norm(methods: str | list[str]) -> list[str]:
    _methods: list[str] = _convert2list(methods, match_length=False)

    if len(_methods) == 0:
        raise RuntimeError(
            "Error! At least one Seurat normalisation method should be used."
        )

    return _methods


def _process_coexpression(
    data_from_experiments: dict[str, Any], data_from_config: dict[str, Any]
) -> dict[str, list[str]]:
    wildcards: dict[str, list[str]] = {}

    for k, v in data_from_experiments.items():
        assert k not in wildcards

        if v is None:
            v = _convert2list(
                get_dict_value(data_from_config, "target_counts"),
                match_length=False,
            )
        assert isinstance(v, list) and len(v) > 0

        methods: list[str] = _convert2list(
            get_dict_value(data_from_config, "methods"),
            match_length=False,
        )

        wildcards[k] = [f"{i}_{j}" for i in methods for j in v]

    return wildcards


def _process_cell_type_annotation(
    data_from_experiments: dict[str, Any], data_from_config: dict[str, Any]
) -> tuple[
    dict[str, dict[str, str]],
    dict[str, dict[str, str]],
    dict[str, dict[str, str]],
    dict[str, list[str]],
]:
    paths: dict[str, dict[str, str]] = {}
    levels: dict[str, dict[str, str]] = {}
    cell_min_instances: dict[str, dict[str, str]] = {}
    wildcards: dict[str, list[str]] = {}

    for k_1, v_1 in data_from_experiments.items():
        _per_condition_path: list[str] = []

        for k_2, v_2 in list(v_1.items()):
            if "path" not in v_2 or v_2["path"] is None or v_2["path"] == "":
                del data_from_experiments[k_1][k_2]
                continue

            if (
                "levels" not in v_2
                or v_2["levels"] is None
                or (isinstance(v_2["levels"], list) and len(v_2["levels"]) == 0)
            ):
                raise RuntimeError(
                    f"Error! Entry 'levels' of {k_1}'s {k_2} should be specified."
                )

            if v_2["path"] in _per_condition_path:
                raise RuntimeError(
                    f"Warning! Multiple references with the same path are specified for condition {k_1}."
                )
            _per_condition_path.append(v_2["path"])

            # Collect paths to reference.
            if k_1 not in paths:
                paths[k_1] = {}
            assert k_2 not in paths[k_1]
            paths[k_1][k_2] = v_2["path"]

            # Collect levels for reference.
            if k_1 not in levels:
                levels[k_1] = {}
            assert k_2 not in levels[k_1]
            levels[k_1][k_2] = _convert2list(v_2["levels"], match_length=False)

            # Collect cell min instances for reference.
            if k_1 not in cell_min_instances:
                cell_min_instances[k_1] = {}
            assert k_2 not in cell_min_instances[k_1]
            cell_min_instances[k_1][k_2] = v_2["cell_min_instance"]

            # Generate wildcards.
            approach: str = extract_layers_from_experiments(k_2, 0)[0]

            _wildcards = [
                os.path.join(i[0], j, i[1], m)
                for i in [
                    [k_2, str(_v)]
                    for _v in _convert2list(v_2["levels"], match_length=False)
                ]
                for j in data_from_config[approach]["methods"]
                for m in data_from_config[approach]["modes"]
            ]

            if k_1 not in wildcards:
                wildcards[k_1] = _wildcards
            else:
                wildcards[k_1].extend(_wildcards)

        if len(v_1) == 0:
            raise RuntimeError(
                f"Error! At least one reference type among 'matched_reference' and 'external_reference' should be provided for condition {k_1}."
            )

    for k_1, v_1 in data_from_config.items():
        for k_2, v_2 in v_1.items():
            if k_2 in ["methods", "modes"]:
                continue

            updated_method: dict = {}

            for k_3, v_3 in v_2.items():
                tmp = _convert2list(
                    v_3, len(v_1["modes"]), match_length=len(v_1["modes"]) != 1
                )

                for idx, _v in enumerate(v_1["modes"]):
                    if _v not in updated_method:
                        updated_method[_v] = {}

                    assert k_3 not in updated_method[_v]

                    updated_method[_v][k_3] = tmp[idx]

            set_dict_value(data_from_config, k_1, k_2, value=updated_method)

    return paths, levels, cell_min_instances, wildcards


def _process_count_correction(
    segmentation_methods: list[str],
    data: dict[str, Any],
) -> tuple[list[str], dict[str, Any] | None]:
    assert len(segmentation_methods) > 0

    seg_methods4ovrlpy: list[str] = []
    if any(
        re.match(
            r"^proseg.+",
            i,
            flags=re.IGNORECASE,
        )
        is not None
        for i in segmentation_methods
    ):
        seg_methods4ovrlpy.append("proseg")

    if any(
        re.match(
            r"(?<!^proseg).+",
            i,
            flags=re.IGNORECASE,
        )
        is not None
        for i in segmentation_methods
    ):
        seg_methods4ovrlpy.append("raw")

    _methods: list[str] = [
        i
        for i in _convert2list(
            get_dict_value(
                data,
                "methods",
            ),
            match_length=False,
        )
        if (
            re.match(
                r"^resolvi.*",
                i,
                flags=re.IGNORECASE,
            )
            is not None
        )
    ]

    if len(_methods) == 0:
        return (seg_methods4ovrlpy, None)

    ret: dict[str, Any] = {}

    assert "resolvi" in data
    assert "train" in data["resolvi"]
    assert "predict" in data["resolvi"]

    for m in _methods:
        assert m not in ret
        ret[m] = {}

    for k, v in data["resolvi"].items():

        for m in _methods:
            assert k not in ret[m]
            ret[m][k] = {}

        for _k, _v in v.items():
            __v = _convert2list(
                _v,
                length=len(_methods),
                match_length=len(_methods) != 1,
            )

            for idx, m in enumerate(_methods):
                ret[m][k][_k] = __v[idx]

    return (seg_methods4ovrlpy, ret)


def _process_doublet_finding(data: dict[str, Any]) -> list[str]:
    _methods: list[str] = _convert2list(
        get_dict_value(data, "methods"),
        match_length=False,
    )

    return _methods


def _process_marker_genes(data: dict[str, Any] | None) -> list[str]:
    # No methods are used if the section or its `methods` is missing or left blank.
    _methods: Any = get_dict_value(
        data,
        "methods",
        inexist_key_ok=True,
    )

    return [
        i
        for i in _convert2list(
            _methods,
            match_length=False,
        )
        if i is not None and str(i).strip() != ""
    ]


def _process_geo_sub(
    samples: list[str],
    data: dict[str, Any],
    root_path: str,
) -> dict[str, str]:
    """Build a mapping from GEO submission sample IDs to original sample IDs.

    Args:
        samples: Original sample IDs in ``condition/gene_panel/donor/sample`` format.
        data: The ``geo_sub`` section of the config dictionary.

    Returns:
        dict mapping geo_sub_id -> original sample id (slash-separated).
        Returns a default identity mapping (slash→underscore) if neither ``name_map`` nor ``geo_id_map`` is provided.
    """
    name_map_path: str | None = get_dict_value(data, "name_map", inexist_key_ok=True)
    geo_id_map_path: str | None = get_dict_value(
        data, "geo_id_map", inexist_key_ok=True
    )

    if name_map_path is None and geo_id_map_path is None:
        return {s.replace("/", "_"): s for s in samples}

    samples_set: set[str] = set(samples)

    # Build rename mapping: old slash-id -> new slash-id
    name_map: dict[str, str] = {}
    if name_map_path is not None:
        if not os.path.isabs(name_map_path):
            name_map_path = os.path.join(root_path, name_map_path)
            
        if not os.path.isfile(name_map_path):
            raise FileNotFoundError(
                f"Error! name_map file does not exist: {name_map_path}"
            )
        df_name = pd.read_csv(name_map_path, header=None, dtype=str)
        if df_name.shape[1] < 2:
            raise ValueError(
                f"Error! name_map CSV must have at least 2 columns: {name_map_path}"
            )
        _new_ids_seen: set[str] = set()
        for _, row in df_name.iterrows():
            old_id, new_id = row.iloc[0].strip(), row.iloc[1].strip()
            if old_id in name_map:
                raise RuntimeError(
                    f"Error! Duplicate old sample ID in name_map: {old_id}"
                )
            if new_id in _new_ids_seen:
                raise RuntimeError(
                    f"Error! Duplicate new sample ID in name_map: {new_id}"
                )
            if old_id not in samples_set:
                raise KeyError(
                    f"Error! Old sample ID '{old_id}' in name_map is not a valid sample."
                )
            name_map[old_id] = new_id
            _new_ids_seen.add(new_id)

    # Reversed name_map: renamed slash-id -> original slash-id
    renamed_to_original: dict[str, str] = {v: k for k, v in name_map.items()}

    # Build geo_id_map: geo_id -> sample_id
    # (renamed slash-id if name_map is provided, original slash-id otherwise)
    geo_id_map: dict[str, str] = {}
    if geo_id_map_path is not None:
        if not os.path.isabs(geo_id_map_path):
            geo_id_map_path = os.path.join(root_path, geo_id_map_path)
            
        if not os.path.isfile(geo_id_map_path):
            raise FileNotFoundError(
                f"Error! geo_id_map file does not exist: {geo_id_map_path}"
            )
        df_geo = pd.read_csv(geo_id_map_path, header=None, dtype=str)
        if df_geo.shape[1] < 2:
            raise ValueError(
                f"Error! geo_id_map CSV must have at least 2 columns: {geo_id_map_path}"
            )
        for _, row in df_geo.iterrows():
            geo_id, sample_id = row.iloc[0].strip(), row.iloc[1].strip()
            if geo_id in geo_id_map:
                raise RuntimeError(
                    f"Error! Duplicate GEO ID in geo_id_map: {geo_id}"
                )
            if name_map:
                if sample_id not in renamed_to_original:
                    raise KeyError(
                        f"Error! Sample ID '{sample_id}' in geo_id_map not found among renamed samples."
                    )
            elif sample_id not in samples_set:
                raise KeyError(
                    f"Error! Sample ID '{sample_id}' in geo_id_map is not a valid sample."
                )
            geo_id_map[geo_id] = sample_id

    ret: dict[str, str] = {}

    if geo_id_map:
        for geo_id, sample_id in geo_id_map.items():
            original = renamed_to_original.get(sample_id, sample_id)
            geo_sub_id = f"{geo_id}_{sample_id.replace('/', '_')}"
            if geo_sub_id in ret:
                raise RuntimeError(
                    f"Error! GEO submission ID collision: {geo_sub_id}"
                )
            ret[geo_sub_id] = original
    else:
        for original, new_id in name_map.items():
            geo_sub_id = new_id.replace("/", "_")
            if geo_sub_id in ret:
                raise RuntimeError(
                    f"Error! GEO submission ID collision: {geo_sub_id}"
                )
            ret[geo_sub_id] = original

    # Add samples not covered by geo_id_map or name_map entries
    covered: set[str] = set(ret.values())
    uncovered = [s for s in samples if s not in covered]
    if uncovered:
        import warnings
        if geo_id_map:
            warnings.warn(
                f"geo_id_map does not cover all samples; adding uncovered samples with default IDs: {uncovered}",
                UserWarning,
                stacklevel=2,
            )
        elif name_map:
            warnings.warn(
                f"name_map does not cover all samples; adding uncovered samples with default IDs: {uncovered}",
                UserWarning,
                stacklevel=2,
            )
    for s in uncovered:
        new_id = name_map.get(s, s)
        geo_sub_id = new_id.replace("/", "_")
        if geo_sub_id in ret:
            raise RuntimeError(
                f"Error! GEO submission ID collision: {geo_sub_id}"
            )
        ret[geo_sub_id] = s

    return ret


def process_config(
    data: dict[str | int | float | tuple, Any], *, root_path: str
) -> None:
    """Process configuration dictionary parsed by Snakemake.

    Processed configuration will be saved in the same dictionary. The detailed steps are as follows:

    1. Process `experiments` section.

    The configuration file containing experiment information will be loaded. Those four layers (conditions, gene panels, donors, and samples) will be flattened under different levels, which can be used as wildcards in the workflow.

    Samples corresponding to the wildcards flattened from the first three layers are available under `_collections` of `experiments`.

    2. Process `segmentation` section.

    Different segmentation methods will be used as wildcards. Particularly, multiple expansion distances can be used for the 10x method (Xenium Ranger), and thus each of them is treated as an independend method for segmentation.

    Args:
        data (dict[str, Any]): Configuration dictionary parsed from an yaml file.
        root_path (str): The root path to the yaml file.
    """

    if cc.WILDCARDS_NAME in data:
        return None

    # Process `experiments` section.
    _experiments = _process_experiments(
        get_dict_value(
            data,
            "experiments",
        ),
        root_path,
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        value=_experiments[0],
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_WRAP_SAMPLES_NAME,
        value=extract_layers_from_experiments(
            get_dict_value(
                _experiments[0],
                cc.WILDCARDS_SAMPLES_NAME,
            ),
            [0, 1, 2, 3],
            sep_out="-",
        ),
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_WRAP_GENE_PANELS_NAME,
        value=extract_layers_from_experiments(
            get_dict_value(
                _experiments[0],
                cc.WILDCARDS_GENE_PANELS_NAME,
            ),
            [0, 1],
            sep_out="-",
        ),
    )

    set_dict_value(
        data,
        "experiments",
        value={
            cc.EXPERIMENTS_CONFIG_PATH_NAME: get_dict_value(data, "experiments"),
            cc.EXPERIMENTS_BASE_PATH_NAME: _experiments[1],
            cc.EXPERIMENTS_COLLECTIONS_NAME: _experiments[2],
            cc.EXPERIMENTS_GENE_PANEL_FILES_NAME: _experiments[3],
            cc.EXPERIMENTS_GENE_PANEL_EXTRA_STAIN_NAME: _experiments[4],
            cc.EXPERIMENTS_GENE_PANEL_QC_NAME: _experiments[5],
            cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_SEMI_BASIS_LEVELS_NAME: _experiments[8],
        },
    )

    # Process `segmentation` section.
    _segmentation = _process_segmentation(
        get_dict_value(
            data,
            "segmentation",
        ),
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_SEGMENTATION_NAME,
        value=_segmentation[0],
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_COMPACT_SEGMENTATION_NAME,
        value=_segmentation[1],
    )

    for k, v in _segmentation[2].items():
        set_dict_value(
            data,
            "segmentation",
            k,
            value=v,
        )

    # Process `standard_seurat_analysis`, `normalisation` section.
    _seurat_norm = _process_seurat_norm(
        get_dict_value(
            data,
            "standard_seurat_analysis",
            "normalisation",
            "methods",
        ),
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_SEURAT_NORM_NAME,
        value=_seurat_norm,
    )

    # Process `coexpression` section.
    _coexpression = _process_coexpression(
        _experiments[6],
        get_dict_value(
            data,
            "coexpression",
        ),
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_COEXPRESSION_NAME,
        value=_coexpression,
    )

    # Process `cell_type_annotation` section.
    _cell_type_annotation = _process_cell_type_annotation(
        _experiments[7],
        get_dict_value(
            data,
            "cell_type_annotation",
        ),
    )

    set_dict_value(
        data,
        "experiments",
        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME,
        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_REFERENCE_FILES_NAME,
        value=_cell_type_annotation[0],
    )

    set_dict_value(
        data,
        "experiments",
        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME,
        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_LEVELS_NAME,
        value=_cell_type_annotation[1],
    )

    set_dict_value(
        data,
        "experiments",
        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME,
        cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_CELL_MIN_INSTANCES_NAME,
        value=_cell_type_annotation[2],
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_CELL_TYPE_ANNOTATION_NAME,
        value=_cell_type_annotation[3],
    )

    # Process `count_correction` section.
    _count_correction = _process_count_correction(
        _segmentation[0],
        get_dict_value(
            data,
            "count_correction",
        ),
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_SEGMENTATION4OVRLPY_NAME,
        value=_count_correction[0],
    )

    # Semi-supervised BASIS; `load_from` and `_config` can be taken from BASIS
    _methods: list[str] = get_dict_value(data, "count_correction", "methods")
    _semi_basis_opts: dict[str, Any] = data["count_correction"].get("semi_basis") or {}
    for k in ("load_from", "_config"):
        if _semi_basis_opts.get(k) is None:
            _semi_basis_opts[k] = (data["segmentation"].get("basis") or {}).get(k)
    _semi_basis = _process_basis(_semi_basis_opts, _methods, "semi_basis")
    if len(_semi_basis[0]) > 0:
        assert _semi_basis_opts["load_from"] in _segmentation[1], f'Error! Semi-supervised BASIS starts from {_semi_basis_opts["load_from"]}, which will not be run.'
        assert _semi_basis_opts["annotation_from"] in [i for i in data["cell_type_annotation"]["reference_based"]["methods"] if i.startswith("rctd")], "Error! Semi-supervised BASIS needs an RCTD annotation (`annotation_from`)."
    _methods = [m for m in _methods if not m.startswith("semi_basis_")]

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_COUNT_CORRECTION_NAME,
        value=_methods + _semi_basis[0],
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_COMPACT_COUNT_CORRECTION_NAME,
        value=_methods + _semi_basis[1],
    )

    _count_correction = (_count_correction[0], (_count_correction[1] or {}) | _semi_basis[2])
    if len(_count_correction[1]) > 0:
        for k, v in _count_correction[1].items():
            set_dict_value(
                data,
                "count_correction",
                k,
                value=v,
            )

    # Process `doublet_finding` section.
    _doublet_finding = _process_doublet_finding(
        get_dict_value(
            data,
            "doublet_finding",
        ),
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_DOUBLET_FINDING_NAME,
        value=_doublet_finding,
    )

    # Process `marker_genes` section.
    _marker_genes = _process_marker_genes(
        get_dict_value(
            data,
            "marker_genes",
            inexist_key_ok=True,
        ),
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_MARKER_GENES_NAME,
        value=_marker_genes,
    )

    # Process `geo_sub` section.
    _geo_sub = _process_geo_sub(
        get_dict_value(
            _experiments[0],
            cc.WILDCARDS_SAMPLES_NAME,
        ),
        get_dict_value(
            data,
            "geo_sub",
        ),
        root_path,
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_GEO_SUB_SAMPLES_NAME,
        value=_geo_sub,
    )

    return None
