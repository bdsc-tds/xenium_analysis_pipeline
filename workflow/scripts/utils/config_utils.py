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
    """Assign a value into a nested dictionary, navigating via a sequence of keys.

    The insertion is done **in place**: intermediate sub-dicts that are missing
    can be created automatically when ``force=True``.  The final key is always
    written, overwriting any pre-existing value at that position.

    Args:
        x (dict[str | int | float | tuple, Any]): The target dictionary to
            modify in place.
        *keys (str | int | float | tuple): An ordered sequence of keys that
            define the path to the target location.  There must be at least one
            key.  All but the last key must point to nested dictionaries.
        value (Any): The value to store at the location identified by
            ``keys``.
        force (bool, optional): When ``True`` (default), any missing
            intermediate key is silently created as an empty dictionary.  When
            ``False``, a ``KeyError`` is raised if an intermediate key is
            absent.

    Raises:
        KeyError: If ``force=False`` and a required intermediate key is not
            present in the dictionary at that nesting level.

    Example::

        d = {}
        set_dict_value(d, "a", "b", value=42)
        # d == {"a": {"b": 42}}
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
    """Retrieve a value from a nested dictionary by traversing a sequence of keys.

    Each key in ``keys`` is applied in turn to descend one level into the
    dictionary.  Once the leaf value is reached it is returned, optionally
    substituting ``replace_none`` when the result is ``None``.

    Args:
        x (dict[Any, Any] | None): The dictionary to traverse.  If ``None``,
            the function immediately returns ``replace_none`` without raising.
        *keys (str | int | float | tuple): Ordered sequence of keys used to
            navigate from the outermost to the innermost level.
        replace_none (Any, optional): Value to return when the retrieved
            result is ``None`` (including the case where ``x`` itself is
            ``None`` or an intermediate key is absent and
            ``inexist_key_ok=True``).  Defaults to ``None``.
        inexist_key_ok (bool, optional): When ``True``, a missing key at any
            level is silently treated as if the sub-value were ``None``
            (which then triggers ``replace_none``).  When ``False`` (default)
            a ``KeyError`` is raised for missing keys.
        regex (bool, optional): When ``True``, each key is interpreted as a
            regular-expression pattern matched against the current level's
            keys via ``re.match``.  Exactly one match must exist; zero or
            multiple matches raise ``KeyError``.  When ``False`` (default),
            exact key look-up is used.

    Raises:
        KeyError: If a key is not found and ``inexist_key_ok=False``, or if
            ``regex=True`` and a pattern matches more than one key.

    Returns:
        Any: The value located at the path described by ``keys``, or
        ``replace_none`` if that value is ``None`` (or the key is absent and
        ``inexist_key_ok=True``).

    Example::

        d = {"a": {"b": 42}}
        get_dict_value(d, "a", "b")            # 42
        get_dict_value(d, "a", "c",
                       inexist_key_ok=True,
                       replace_none=0)          # 0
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
    """Coerce a scalar or collection ``x`` into a list of a requested length.

    The function handles four distinct scenarios:

    * **Scalar input** – any value that is not a ``list``, ``set``, or
      ``tuple`` is wrapped and repeated: ``[x] * length``.
    * **Singleton collection with** ``match_length=True`` – a one-element
      collection is broadcast to fill ``length`` slots.
    * **Length already matches** ``length`` – returned as-is (converted to a
      ``list`` when ``convert2list=True``).
    * ``match_length=False`` **and** ``length == 1`` – returns the collection
      unchanged (no broadcasting attempted).

    Args:
        x (Any): The value to convert.  Can be a scalar, list, set, or tuple.
        length (int, optional): Desired output length.  Must be ``>= 1``.
            Defaults to ``1``.
        match_length (bool, optional): When ``True`` (default), a single-
            element collection is broadcast to ``length`` elements.  When
            ``False``, broadcasting is skipped and the input is returned if
            possible.
        convert2list (bool, optional): When ``True`` (default), non-list
            collections (sets, tuples) are converted to ``list`` before
            returning.  When ``False``, the original type is preserved.

    Returns:
        list | tuple | set: The coerced sequence of the requested length.

    Raises:
        AssertionError: If ``length < 1``.
        RuntimeError: If the input cannot be coerced to the requested length
            (e.g., a 3-element list requested to become a 2-element list).
    """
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
    """Merge two lists of lists by element-wise concatenation.

    Each element of ``left`` and ``right`` is itself a list, corresponding to
    one path through a flattened hierarchy.  The merge concatenates the element
    from each side at the same index position, producing a longer inner list.

    When the two outer lists have different lengths (i.e. one side has more rows
    than the other), ``pad_layers`` must supply fill values for the rows that
    exist only in the longer list but have no counterpart in the shorter one.

    Args:
        left (list): A list of lists, where each inner list represents one
            record from the left side.
        right (list): A list of lists with the same structure as ``left``.
        pad_layers (dict[int, int | float | str | None] | None, optional):
            Mapping from row index (in the *longer* list) to a scalar fill
            value used when that row has no corresponding entry in the shorter
            list.  The fill value is broadcast via :func:`_convert2list` to
            match the width of the shorter list's records.  If both lists
            have equal length, this argument is ignored.  Defaults to
            ``None``.

    Returns:
        list: A merged list of lists where each element is the concatenation
        of the corresponding elements from ``left`` and ``right``.

    Raises:
        AssertionError: If the lists have different lengths and
            ``pad_layers`` is ``None``, or if any element of either list is
            not itself a ``list``.
    """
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
    x: list[dict | None] | set[dict | None] | tuple[dict | None],
    exist_ok: bool = False,
) -> dict | None:
    """Recursively merge a collection of dictionaries into a single dictionary.

    Dictionaries in ``x`` are merged left to right.  ``None`` entries are
    silently skipped.  For scalar (non-dict) values the merge produces a flat
    list of all encountered values.  If both operands are dicts, their keys
    are combined; the behaviour for duplicate keys depends on ``exist_ok``:

    * ``exist_ok=False`` – raises ``RuntimeError`` on first duplicate key.
    * ``exist_ok=True`` – recursively merges the values for duplicate keys.

    Args:
        x (list[dict | None] | set[dict | None] | tuple[dict | None]):
            An ordered or unordered collection of dictionaries (or ``None``
            values) to merge.
        exist_ok (bool, optional): Whether duplicate keys are allowed.  When
            ``True``, values for duplicate keys are recursively merged.  When
            ``False`` (default), a duplicate key causes a ``RuntimeError``.

    Returns:
        dict | None: The merged dictionary, or ``None`` if all inputs were
        ``None`` or the resulting dict is empty.

    Raises:
        RuntimeError: If a duplicate key is encountered and
            ``exist_ok=False``, or if one operand is a dict and the other is
            not (incompatible types cannot be merged).
    """
    def __merge_to(
        keep: Any,
        add: Any,
        *,
        exist_ok: bool = False,
    ) -> dict | list:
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
    """Recursively flatten a nested dictionary (or list) into a columnar tuple.

    The function walks the nested structure depth-first and collects one column
    per nesting level.  Each column is a list whose *i*-th element contains
    the key (or leaf value) at that level for the *i*-th root-to-leaf path.
    The result therefore looks like a transposed table of all paths.

    Keys and leaf values can be selectively included or excluded at each depth
    via regex patterns or callable predicates supplied through
    ``key_layer2pat_include`` and ``key_layer2pat_exclude``.

    Args:
        x (Any): The nested structure to flatten.  Typically a ``dict``
            loaded from a YAML file.  Scalars, lists, sets, and tuples are
            handled as leaf nodes.
        layer (int, optional): The current depth used internally during
            recursion.  Callers should always leave this at its default of
            ``0``.
        key_layer2pat_include (dict[tuple[int, ...] | str, str | Callable] | None,
            optional):
            Mapping that decides **which keys to include** at each layer.
            Dictionary keys are either:

            * A ``tuple`` of ``int`` layer indices to which the pattern
              applies, or
            * The special string ``"_"`` meaning *all* layers.

            Dictionary values are either:

            * A regex string matched against the key via ``re.match``, or
            * A ``Callable`` that receives the key and returns ``bool``.

            When ``None`` (default), the built-in default
            ``{"_": r"^(?!_+).+"}`` is applied, which includes any key that
            does not start with one or more underscores.
        key_layer2pat_exclude (dict[tuple[int, ...] | str, str | Callable] | None,
            optional):
            Same format as ``key_layer2pat_include``, but matching keys are
            **excluded** from the output.  Defaults to ``None`` (nothing
            excluded).
        pad_layers (dict[int, int | float | str | None] | None, optional):
            Forwarded to :func:`_merge_flattened_lists` to supply fill values
            for rows where one branch has no counterpart in another.
            Defaults to ``None``.

    Returns:
        tuple[list[Any], ...]: A tuple of lists, one per nesting depth
        encountered.  ``result[d][i]`` holds the key or leaf value at depth
        ``d`` for the *i*-th path.
    """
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
    """Convert a flattened columnar tuple (from :func:`_flatten_struct`) into a lookup dict.

    The columnar tuple produced by :func:`_flatten_struct` is essentially a
    table of paths through a hierarchy.  This function groups those paths into
    a dictionary keyed by the first ``layer + 1`` columns (the *key columns*)
    and collects all remaining columns as the associated values.

    Transformation pipeline per record:

    1. **Key construction** – Columns ``0..layer`` (excluding ``drop_layers``)
       are concatenated by ``key_func``.
    2. **Value construction** – Columns ``layer+1..end`` (excluding
       ``drop_layers``) are assembled into a tuple, then optionally
       transformed by ``val_func``.
    3. **Key+value post-processing** – If ``key_val_func`` is provided, the
       key and value are fused into a new value (e.g., to prepend the key path
       to the leaf value).
    4. **Singleton unwrapping** – Single-element value tuples are unwrapped.
    5. **Per-key aggregation** – All values for the same key are accumulated
       in a list, then optionally reduced by ``vals_func``.
    6. **Final simplification** – The completed dictionary is optionally
       transformed by ``simplify``.

    Args:
        flattened (tuple[list[str | int | float], ...]):
            The columnar representation returned by :func:`_flatten_struct`.
            ``flattened[d][i]`` holds the value at depth ``d`` for record
            ``i``.  All inner lists must have equal length.
        layer (int): The depth index (0-based) separating *key* columns
            (``0..layer``) from *value* columns (``layer+1..``).  Must
            satisfy ``0 <= layer < len(flattened)``.
        drop_layers (tuple[int, ...] | None, optional): Column indices to
            omit from both key and value construction.  Useful when a
            structural-only column (e.g., a reserved key) should be navigated
            through but not appear in the output.  Defaults to ``None``.
        key_func (Callable, optional): Function receiving a list of key-column
            values and returning the final key string.  Defaults to joining
            parts with ``os.path.sep``.
        val_func (Callable | None, optional): Function applied to the raw
            tuple of value-column values to produce the per-record value.
            ``None`` keeps the raw tuple.  Defaults to joining with
            ``os.path.sep``.
        key_val_func (Callable | None, optional): Function called with
            ``(key_parts_list, value_list)`` to produce the final per-record
            value, applied *after* ``val_func``.  ``None`` skips this step.
            Defaults to joining key parts and value with ``os.path.sep``.
        vals_func (Callable | None, optional): Function applied to the list of
            all values collected under the same key after all per-record
            transformations.  Useful for aggregation such as
            :func:`_merge_dicts`.  Defaults to ``None``.
        simplify (Callable | None, optional): A final transformation applied
            to the complete result dictionary (e.g., for validation or
            filtering).  Defaults to ``None``.

    Returns:
        dict[str, Any]: Mapping from each unique key (derived from key columns)
        to its aggregated, transformed value.

    Raises:
        KeyError: If the key constructed for any record is the empty string.
        AssertionError: If inner lists of ``flattened`` have different lengths
            or if ``layer`` is out of range.
    """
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
    """Load and parse the experiments YAML file into structured data used by the workflow.

    The experiments file describes the four-layer hierarchy
    (conditions -> gene panels -> donors -> samples) together with per-gene-panel
    and per-condition metadata such as QC thresholds, gene panel files, extra
    stain availability, coexpression target counts, cell type annotation
    references, and semi-BASIS annotation levels.

    The function:

    1. Resolves ``file_path`` relative to ``root_path`` if it is not absolute.
    2. Loads the YAML file with ``yaml.safe_load``.
    3. Calls :func:`_flatten_struct` and :func:`_collect_experiments` multiple
       times with different inclusion / exclusion patterns to extract each
       type of metadata from the same YAML structure.
    4. Validates the extracted data (e.g., ``_semi_basis_levels`` values must
       be a subset of the annotation levels defined for the same reference).

    Args:
        file_path (str): Path to the experiments YAML file.  May be absolute
            or relative to ``root_path``.
        root_path (str): Base directory used to resolve a relative
            ``file_path``.  Typically the directory containing ``config.yml``.

    Returns:
        tuple[Any, ...]: A 9-element tuple:

        0. **wildcards** (dict[str, list[str]]): Snakemake wildcard lists
           keyed by category (conditions, gene panels, donors, samples).
        1. **base_path** (str): Value of the ``_base_path`` key in the
           experiments file – the parent directory of all raw data.
        2. **collections** (dict): Per-level sample lookups:
           ``{conditions: ..., gene_panels: ..., donors: ...}``.
        3. **gene_panel_files** (dict[str, Any]): Mapping from gene-panel ID
           to the corresponding gene-panel file path/name.
        4. **extra_stains** (dict[str, dict]): Mapping from gene-panel ID to
           a dict ``{"boundary": bool, "interior": bool}``.
        5. **gene_panel_qc_thresholds** (dict[str, dict]): Per-gene-panel QC
           threshold overrides (e.g., ``min_counts``, ``max_counts``, ...).
        6. **gene_panel_target_counts** (dict[str, Any]): Per-gene-panel
           coexpression target counts.
        7. **cell_type_annotation** (dict[str, Any]): Nested mapping of
           condition -> reference name -> annotation config (path, levels,
           cell_min_instance).
        8. **semi_basis_anno** (dict[str, Any]): Mapping of condition ->
           reference name -> list of annotation levels to use as supervision
           for semi-BASIS count correction.

    Raises:
        FileNotFoundError: If the resolved ``file_path`` does not exist.
        RuntimeError: If ``_semi_basis_levels`` contains level names not
            declared in the corresponding reference's ``levels`` list.
    """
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
    
    def semi_basis_anno_sanity_check(
        x: dict[str, Any],
        cell_type_anno: dict[str, Any],
    ) -> dict[str, Any]:
        ret: dict[str, Any] = dict()
        
        for k, v in x.items():
            for _k, _v in v.items():
                if _v is not None:
                    __v = _convert2list(
                        _v,
                        match_length=False,
                    )
                    
                    anno = _convert2list(
                        get_dict_value(
                            cell_type_anno,
                            k,
                            _k,
                            cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_LEVELS_NAME,
                            replace_none=None,
                        ),
                        match_length=False,
                    )
                    
                    for i in __v:
                        if i not in anno:
                            raise RuntimeError(f"Error! Unknown level {i} specified to run BASIS under semi-supervised mode for condition {k} and reference {_k}")
                    
                    if k not in ret.keys():
                        ret[k] = dict()
                    
                    assert _k not in ret[k].keys()
                    ret[k][_k] = __v
        
        return ret
    
    semi_basis_anno = _collect_experiments(
        _flatten_struct(
            data,
            key_layer2pat_include={
                (0, 2, 3): r"^(?!_+).+",
                (1,): cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_NAME,
                (4,): cc.EXPERIMENTS_CELL_TYPE_ANNOTATION_SEMI_BASIS_LEVELS_NAME,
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
                    ]
                ),
            },
        ),
        0,
        drop_layers=(1, 4),
        val_func=lambda v: ({os.path.join(v[0], v[1]): v[2]}),
        key_val_func=None,
        vals_func=lambda x: _merge_dicts(x, exist_ok=True),
        simplify=lambda x: semi_basis_anno_sanity_check(x, cell_type_annotation),
    )

    return (
        wildcards,
        data[cc.EXPERIMENTS_BASE_PATH_NAME],
        collections,
        gene_panel_files,
        extra_stains,
        gene_panel_qc_thresholds,
        gene_panel_target_counts,
        cell_type_annotation,
        semi_basis_anno,
    )


def _process_segmentation(
    data: dict[str, Any],
) -> tuple[list[str], list[str], dict[str, Any]]:
    """Parse the ``segmentation`` configuration block and expand it into wildcard lists.

    Segmentation methods that accept multiple ``expansion-distance`` values
    (``10x`` and ``10x_mm``) are expanded into one independent method ID per
    distance value – e.g. ``"10x_5um"``, ``"10x_15um"``.  The BASIS method is
    expanded according to its ``_config`` dictionary: a single TOML config
    file produces one method while a dict of config files produces one method
    per entry.  For Proseg (``proseg_expected`` / ``proseg_mode``), a single
    compact ID ``"proseg"`` is shared to avoid running Proseg twice.

    Additionally, the function validates that the ``load_from`` dependency of
    BASIS (if enabled) refers to a segmentation method that will actually run.

    Args:
        data (dict[str, Any]): The value of the ``segmentation`` key in the
            configuration dictionary, as parsed by Snakemake / ``yaml``.
            Expected to contain at least a ``methods`` list and per-method
            parameter sub-dicts.

    Returns:
        tuple[list[str], list[str], dict[str, Any]]: A 3-element tuple:

        0. **methods** (list[str]): Full list of unique segmentation method
           IDs used as Snakemake wildcards in downstream rules (e.g.
           ``"10x_5um"``, ``"basis_test_expected"``).
        1. **compact_methods** (list[str]): Deduplicated list of *compact*
           method IDs used for rules that run once per method family (e.g.
           segmentation normalisation).  ``"proseg_expected"`` and
           ``"proseg_mode"`` both collapse to ``"proseg"``; multiple BASIS
           configs collapse to separate ``"basis_{name}"`` entries.
        2. **method_options** (dict[str, Any]): Method-specific parameter dict
           keyed by expanded method ID.  For ``10x``/``10x_mm``, per-distance
           values are unpacked; user-supplied ``--boundary-stain`` /
           ``--interior-stain`` flags are filtered from ``_other_options``,
           and for plain ``10x`` those flags are appended with value
           ``disable``.

    Raises:
        RuntimeError: If no methods are specified, if ``expansion-distance``
            is empty for ``10x``/``10x_mm``, if the length of a per-method
            option list does not match the number of expansion distances, or
            if an unsupported format is encountered for the ``_config`` key
            of BASIS.
        AssertionError: If the BASIS ``load_from`` dependency refers to a
            method that will not be run, or is incorrectly set to another
            BASIS variant.
    """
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
        elif m.startswith("basis"):
            opts: dict[str, Any] = get_dict_value(
                data,
                "basis",
            )
            cfg = get_dict_value(
                opts,
                "_config",
            )
            
            if isinstance(cfg, str):
                methods.append(m)
                
                if "basis" not in compact_methods:
                    compact_methods.append("basis")
            elif isinstance(cfg, dict):
                __m = extract_layers_from_experiments(
                    m,
                    [0, 1],
                    "_",
                    None,
                )[0]
                
                for k, v in cfg.items():
                    md = '_'.join([__m[0], k])
                    
                    methods.append('_'.join([md, __m[1]]))
                    if md not in compact_methods:
                        compact_methods.append(md)
                        
                        ret[md] = {}
                        for _k, _v in opts.items():
                            if _k != "_config":
                                ret[md][_k] = _v
                            else:
                                ret[md][_k] = v
            else:
                raise RuntimeError("Error! Unknown format for `_config` values of `basis`.")
        else:
            methods.append(m)

            if m.startswith("proseg"):
                if "proseg" not in compact_methods:
                    compact_methods.append("proseg")
            else:
                compact_methods.append(m)
    
    basis_dep = get_dict_value(
        data,
        "basis",
        "load_from",
        replace_none="raw",
    )
    if len([
        i
        for i in compact_methods
        if re.match(
            r"^basis.+",
            i,
            flags=re.IGNORECASE,
        )
    ]) > 0:
        assert basis_dep == "raw" or basis_dep in compact_methods, f"Running `BASIS` is dependent on {basis_dep}, which will not be run."
        assert re.match(
            r"^basis\w*",
            basis_dep,
            flags=re.IGNORECASE,
        ) is None, f"Running `BASIS` is improperly dependent on {basis_dep}"

    return methods, compact_methods, ret


def _process_seurat_norm(methods: str | list[str]) -> list[str]:
    """Validate and normalise the list of Seurat normalisation methods.

    Reads the ``standard_seurat_analysis.normalisation.methods`` entry from
    the config.  Ensures at least one method is provided and returns it as a
    plain ``list``.

    Args:
        methods (str | list[str]): A single method name or a list of method
            names.  Supported values are ``"lognorm"`` and
            ``"sctransform"``.

    Returns:
        list[str]: A non-empty list of normalisation method names to be used
        as the ``normalisation_id`` Snakemake wildcard.

    Raises:
        RuntimeError: If the provided value resolves to an empty list.
    """
    _methods: list[str] = _convert2list(methods, match_length=False)

    if len(_methods) == 0:
        raise RuntimeError(
            "Error! At least one Seurat normalisation method should be used."
        )

    return _methods


def _process_coexpression(
    data_from_experiments: dict[str, Any], data_from_config: dict[str, Any]
) -> dict[str, list[str]]:
    """Build the coexpression wildcard mapping for every gene panel.

    For each gene panel, the coexpression wildcard is the Cartesian product of
    all coexpression methods (e.g. ``"conditional"``, ``"jaccard"``) and all
    target count values (e.g. ``30``, ``50``, ``200``).  Each combination
    becomes a single wildcard string of the form ``"{method}_{target_count}"``.

    Per-gene-panel target counts from ``experiments.yml`` (``_target_counts``)
    take precedence over the global ``coexpression.target_counts`` list.  If
    no panel-specific counts are specified (i.e. the value is ``None``), the
    global defaults are used.

    Args:
        data_from_experiments (dict[str, Any]): Mapping from gene-panel ID to
            per-panel target count overrides (or ``None`` for the global
            default).  This is element index 6 of the tuple returned by
            :func:`_process_experiments`.
        data_from_config (dict[str, Any]): The ``coexpression`` section of
            ``config.yml``, expected to contain keys ``"methods"`` (list of
            method names) and ``"target_counts"`` (list of integer target
            counts).

    Returns:
        dict[str, list[str]]: Mapping from gene-panel ID to a list of
        coexpression wildcard strings used as the ``coexpression_id``
        Snakemake wildcard.

    Raises:
        AssertionError: If the resolved target count list for any gene panel
            is empty or not a list.
    """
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
    data_from_experiments: dict[str, Any],
    data_from_config: dict[str, Any],
) -> tuple[
    dict[str, dict[str, str]],
    dict[str, dict[str, str]],
    dict[str, dict[str, str]],
    dict[str, list[str]],
]:
    """Parse and validate the cell type annotation configuration for all conditions.

    This function:

    1. Validates each reference entry in ``data_from_experiments``: a
       reference without a ``path`` is silently dropped; a reference without
       ``levels`` raises an error; duplicate paths within a condition raise an
       error.
    2. Extracts reference paths, annotation level lists, and
       ``cell_min_instance`` values into separate per-condition dictionaries.
    3. Constructs the ``annotation_id`` Snakemake wildcard strings, one per
       combination of reference, annotation level, method, and mode:
       ``"<reference_name>/<method>/<level>/<mode>"``.
    4. Restructures the method-level configuration in ``data_from_config`` so
       that each method's parameters are split out per annotation mode (in
       place).

    Args:
        data_from_experiments (dict[str, Any]): Nested dict of condition ->
            reference name -> reference config (``path``, ``levels``,
            ``cell_min_instance``, ...).  This is element index 7 of the
            tuple returned by :func:`_process_experiments`.
        data_from_config (dict[str, Any]): The ``cell_type_annotation``
            section of ``config.yml``; expected to contain a
            ``reference_based`` key with ``methods`` and ``modes`` sub-keys,
            plus per-method parameter dicts.

    Returns:
        tuple of four dicts:

        0. **paths** (dict[str, dict[str, str]]): condition ->
           reference_name -> absolute path to reference dataset.
        1. **levels** (dict[str, dict[str, list[str]]]): condition ->
           reference_name -> list of annotation level names.
        2. **cell_min_instances** (dict[str, dict[str, int]]): condition ->
           reference_name -> minimum cells-per-type threshold.
        3. **wildcards** (dict[str, list[str]]): condition -> list of
           ``annotation_id`` wildcard strings used by Snakemake.

    Raises:
        RuntimeError: If a reference has no ``levels`` defined, if a
            condition has no valid references after filtering, or if duplicate
            reference paths are detected within the same condition.
    """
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


def _get_basis_config(
    data: dict[str, Any],
    pat: str = r"^basis.*",
) -> tuple[str, dict[str, str]]:
    """Extract the ``load_from`` source and ``_config`` mapping from the segmentation data.

    Scans all entries in ``data`` whose keys match the regex ``pat`` (default:
    any key starting with ``"basis"``) and collects:

    * The ``load_from`` field (taken from the first matching entry), which
      specifies the segmentation result used to initialise BASIS.
    * A mapping from a config variant name to its TOML configuration file
      path.  The variant name is derived from the suffix of the method key:
      ``"basis"`` maps to ``"_"`` (no suffix); ``"basis_test"`` maps to
      ``"test"``.

    When only a single config with the implicit name ``"_"`` exists, it is
    kept as-is.  If additional named configs are present alongside ``"_"``,
    the unnamed entry is dropped to avoid ambiguity.

    Args:
        data (dict[str, Any]): The processed segmentation configuration dict
            (element index 2 of the tuple returned by
            :func:`_process_segmentation`), already keyed by expanded method
            IDs such as ``"basis_test_expected"``.
        pat (str, optional): Regular expression matched (case-insensitively)
            against segmentation method keys to identify BASIS variants.
            Defaults to ``r"^basis.*"``.

    Returns:
        tuple[str, dict[str, str]]: A 2-element tuple:

        0. **load_from** (str): The segmentation method whose output is used
           to initialise BASIS (e.g. ``"10x_5um"``).
        1. **configs** (dict[str, str]): Mapping from config variant name to
           TOML file path.  Key ``"_"`` is used when there is only one
           unnamed config.

    Raises:
        AssertionError: If no matching entry is found (``load_from`` remains
            ``None``) or if the first component of a method key is not
            ``"basis"``.
    """
    load_from: str | None = None
    ret: dict[str, str] = dict()
    
    for k, v in data.items():
        if re.match(
            pat,
            k,
            flags=re.IGNORECASE,
        ) is not None:
            if load_from is None:
                load_from = get_dict_value(
                    v,
                    "load_from",
                )
            
            comp = re.split(
                "_",
                k,
            )
            assert comp[0] == "basis"
            
            ret["_" if len(comp) == 1 else "_".join(comp[1:])] = get_dict_value(
                v,
                "_config",
            )
    
    if len(ret) > 1 and "_" in ret.keys():
        del ret["_"]
    
    assert load_from is not None
    return load_from, ret


def _process_count_correction(
    segmentation_methods: list[str],
    segmentation_data: dict[str, Any],
    annotation_methods: list[str],
    data: dict[str, Any],
) -> tuple[list[str], list[str], list[str], dict[str, Any]]:
    """Parse the ``count_correction`` configuration block and expand it into wildcard lists.

    Processes each family of count-correction methods in turn:

    * **split** (``split_*``) – collected as-is; the method ID is used
      directly as a wildcard.
    * **ovrlpy** – enabled only when ``"ovrlpy"`` appears in the candidate
      methods list.  Determines which segmentation sources (``"proseg"``
      and/or ``"raw"``) are available for Ovrlpy to operate on.
    * **resolvi** (``resolvi_unsupervised`` / ``resolvi_supervised``) –
      collected into per-method parameter dicts by unpacking the shared
      ``train`` and ``predict`` config keys.
    * **semi_basis** (``semi_basis_*``) – validated against the available
      segmentation and annotation methods.  Expanded similarly to the BASIS
      segmentation: a single TOML config produces one compact method
      (``"semi_basis"``); a dict of configs produces one per entry
      (``"semi_basis_{name}"``).  When ``load_from`` or ``_config`` are
      ``None``, they are inherited from the BASIS segmentation configuration.

    Args:
        segmentation_methods (list[str]): Compact segmentation method IDs
            that will actually be run (element index 1 from
            :func:`_process_segmentation`).  Used to validate the
            ``load_from`` dependency of ``semi_basis``.
        segmentation_data (dict[str, Any]): Full segmentation configuration
            dict (element index 2 from :func:`_process_segmentation`),
            queried to inherit BASIS ``load_from`` and ``_config`` values
            when they are not overridden in ``count_correction``.
        annotation_methods (list[str]): Cell type annotation method IDs
            derived from ``cell_type_annotation.reference_based.methods``.
            Used to validate the ``annotation_from`` field of ``semi_basis``.
        data (dict[str, Any]): The ``count_correction`` section of
            ``config.yml``, containing a ``methods`` list and per-method
            parameter dicts (``semi_basis``, ``ovrlpy``, ``resolvi``).

    Returns:
        tuple of four elements:

        0. **methods** (list[str]): Full list of count-correction method IDs
           for use as Snakemake wildcards (``count_correction_id``).
        1. **compact_methods** (list[str]): Deduplicated list of compact
           method IDs (``compact_count_correction_id``); semi-BASIS config
           variants produce separate compact IDs.
        2. **seg_methods4ovrlpy** (list[str]): Segmentation sources to supply
           to Ovrlpy (``["proseg"]``, ``["raw"]``, or both), or an empty
           list when Ovrlpy is not requested.
        3. **method_options** (dict[str, Any]): Method-specific parameter
           dict keyed by compact method ID, populated for resolvi and
           semi-BASIS methods.

    Raises:
        AssertionError: If ``semi_basis`` ``load_from`` is ``None`` or
            does not refer to a method in ``segmentation_methods``, if the
            ``annotation_from`` method is not in ``annotation_methods``, or
            if segmentation_methods is empty.
        RuntimeError: If the ``_config`` format for BASIS is unrecognised.
    """
    assert len(segmentation_methods) > 0
    
    methods: list[str] = []
    compact_methods: list[str] = []
    ret: dict[str, Any] = {}
    
    cand_methods = _convert2list(
        get_dict_value(
            data,
            "methods",
        ),
        match_length=False,
    )
    
    # split
    methods.extend(
        [
            i
            for i in cand_methods
            if (
                re.match(
                    r"^split.*",
                    i,
                    flags=re.IGNORECASE,
                )
                is not None
            )
        ]
    )

    # ovrlpy
    seg_methods4ovrlpy: list[str] = []
    if "ovrlpy" in cand_methods:
        if any(
            re.match(
                r"^proseg$",
                i,
                flags=re.IGNORECASE,
            )
            is not None
            for i in segmentation_methods
        ):
            seg_methods4ovrlpy.append("proseg")

        if any(
            re.match(
                r"(?<!proseg).*",
                i,
                flags=re.IGNORECASE,
            )
            is not None
            for i in segmentation_methods
        ):
            seg_methods4ovrlpy.append("raw")
        
        if len(seg_methods4ovrlpy) > 0:
            methods.append("ovrlpy")
    
    # resolvi
    resolvi_methods: list[str] = [
        i
        for i in cand_methods
        if (
            re.match(
                r"^resolvi.*",
                i,
                flags=re.IGNORECASE,
            )
            is not None
        )
    ]

    if len(resolvi_methods) > 0:
        assert "resolvi" in data
        assert "train" in data["resolvi"]
        assert "predict" in data["resolvi"]
        
        methods.extend(resolvi_methods)

        for m in resolvi_methods:
            assert m not in ret
            ret[m] = {}

        for k, v in data["resolvi"].items():
            for m in resolvi_methods:
                assert k not in ret[m]
                ret[m][k] = {}

            for _k, _v in v.items():
                __v = _convert2list(
                    _v,
                    length=len(resolvi_methods),
                    match_length=len(resolvi_methods) != 1,
                )

                for idx, m in enumerate(resolvi_methods):
                    ret[m][k][_k] = __v[idx]
    
    compact_methods.extend(methods)
    
    # basis
    basis_methods: list[str] = [
        i
        for i in cand_methods
        if (
            re.match(
                r"^semi_basis.*",
                i,
                flags=re.IGNORECASE,
            )
            is not None
        )
    ]
    
    if len(basis_methods) > 0:
        if any(
            True if re.match(
                r"basis.*",
                i,
                flags=re.IGNORECASE,
            ) else False
            for i in segmentation_methods
        ):
            _load_from, _basis_config = _get_basis_config(segmentation_data)
        else:
            _load_from, _basis_config = None, None
        
        opts = get_dict_value(
            data,
            "semi_basis",
        )
        
        for k, v in opts.items():
            if k == "load_from":
                if v is None:
                    v = _load_from
                    
                    set_dict_value(
                        opts,
                        k,
                        value=_load_from,
                    )
                
                assert v is not None, "Error! Empty value for `load_from` for semi-BASIS."
                assert v in segmentation_methods, f"Running `semi_BASIS` is dependent on {v}, which will not be run as a segmentation method."
                assert re.match(
                    r"^basis\w*",
                    v,
                    flags=re.IGNORECASE,
                ) is None, f"Running `semi_BASIS` is improperly dependent on {v}"
            elif k == "annotation_from":
                assert v is not None, "BASIS as a semi-supervising approach must have valid input from an annotation method."
                
                assert v in annotation_methods, f"Unknown annotation method for BASIS: {v}"
            elif k == "_config":
                if v is None:
                    assert _basis_config is not None, "Error! Empty value for `_config` for semi-BASIS."

                    set_dict_value(
                        opts,
                        k,
                        value=list(_basis_config.values())[0] if len(_basis_config) == 1 and list(_basis_config.keys())[0] == "_" else _basis_config,
                    )
                else:
                    _basis_config = v

        if isinstance(_basis_config, str):
            methods.extend(basis_methods)
            compact_methods.append("semi_basis")
        elif isinstance(_basis_config, dict):
            suf = [
                re.split(
                    "_",
                    i,
                    flags=re.IGNORECASE,
                )[-1]
                for i in basis_methods
            ]
            
            for k, v in _basis_config.items():
                md = "_".join(["semi_basis", k])
                
                methods.extend(["_".join([md, i]) for i in suf])
                compact_methods.append(md)
                
                ret[md] = {}
                
                for _k, _v in opts.items():
                    if _k == "_config":
                        ret[md][_k] = _basis_config[k]
                    else:
                        ret[md][_k] = _v
        else:
            raise RuntimeError("Error! Unknown format for `_config` values of `basis`.")

    return (methods, compact_methods, seg_methods4ovrlpy, ret)


def _process_doublet_finding(data: dict[str, Any]) -> list[str]:
    """Extract the list of doublet-finding method IDs from the configuration.

    Reads the ``doublet_finding.methods`` list from ``data`` and returns it
    as a plain list.  The result is used directly as the ``doublet_id``
    Snakemake wildcard.

    Supported method names: ``"scdblfinder_label_aware"`` and
    ``"scdblfinder_label_unaware"``.

    Args:
        data (dict[str, Any]): The ``doublet_finding`` section of
            ``config.yml``, expected to contain a ``"methods"`` key.

    Returns:
        list[str]: A list of doublet-finding method identifiers.  May be
        empty if no methods are configured.
    """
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
        _segmentation[1],
        get_dict_value(
            data,
            "segmentation",
        ),
        get_dict_value(
            data,
            "cell_type_annotation",
            "reference_based",
            "methods",
        ),
        get_dict_value(
            data,
            "count_correction",
        ),
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_COUNT_CORRECTION_NAME,
        value=_count_correction[0],
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_COMPACT_COUNT_CORRECTION_NAME,
        value=_count_correction[1],
    )

    set_dict_value(
        data,
        cc.WILDCARDS_NAME,
        cc.WILDCARDS_SEGMENTATION4OVRLPY_NAME,
        value=_count_correction[2],
    )

    if len(_count_correction[3]) > 0:
        for k, v in _count_correction[3].items():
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
