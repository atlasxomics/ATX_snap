"""Helpers for regenerating only the motif objects of a finished project.

Used by the motif-fix test workflow: it downloads the inputs it needs from a
previous project output, reruns the fixed motif deviation step, and compares
the regenerated motif AnnData against the previous one.
"""
import logging
import shutil

from pathlib import Path
from typing import List, Optional

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

from latch.types import LatchDir, LatchFile


def child_name(path: str) -> str:
    return path.rstrip("/").rsplit("/", 1)[-1]


def find_child(parent: LatchDir, name: str) -> Optional[LatchFile]:
    for child in parent.iterdir():
        if child_name(child.remote_path) == name:
            return child
    return None


def download_file(remote: LatchFile, dest_dir: Path) -> Path:
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / child_name(remote.remote_path)
    shutil.copy(remote.local_path, dest)
    return dest


def find_project_file(
    project_dir: LatchDir, subdirs: List[str], name: str
) -> Optional[LatchFile]:
    """Find a file in the first of subdirs (relative to project_dir) that
    holds it; '' means project_dir itself."""
    root = project_dir.remote_path.rstrip("/")
    for sub in subdirs:
        parent = LatchDir(f"{root}/{sub}") if sub else LatchDir(root)
        try:
            hit = find_child(parent, name)
        except ValueError:
            continue
        if hit is not None:
            return hit
    return None


def download_matching(
    project_dir: LatchDir, subdirs: List[str], suffix: str, dest_dir: Path
) -> List[Path]:
    """Download every file ending in suffix from the first subdir that has
    any."""
    root = project_dir.remote_path.rstrip("/")
    for sub in subdirs:
        parent = LatchDir(f"{root}/{sub}") if sub else LatchDir(root)
        try:
            hits = [
                c for c in parent.iterdir()
                if child_name(c.remote_path).endswith(suffix)
            ]
        except ValueError:
            continue
        if hits:
            return [download_file(h, dest_dir) for h in hits]
    return []


def adopt_previous_annotations(
    new: anndata.AnnData, old: anndata.AnnData
) -> anndata.AnnData:
    """Give the regenerated motif AnnData the previous object's obs, obsm and
    uns, so the two differ only in their motif values."""
    missing = new.obs_names.difference(old.obs_names)
    if len(missing) > 0:
        raise ValueError(
            f"{len(missing)} regenerated cells are absent from the previous "
            f"motif object, e.g. {list(missing[:5])}"
        )
    idx = old.obs_names.get_indexer(new.obs_names)
    new.obs = old.obs.iloc[idx].copy()
    new.obs.index = new.obs_names
    for key in old.obsm.keys():
        value = old.obsm[key]
        new.obsm[key] = (
            value.iloc[idx] if isinstance(value, pd.DataFrame) else value[idx]
        )
    new.uns = dict(old.uns)
    return new


def _stored_mask(X) -> np.ndarray:
    """True where a value is stored (structurally present)."""
    if sp.issparse(X):
        X = sp.csr_matrix(X)
        mask = sp.csr_matrix(
            (np.ones(X.data.shape, dtype=bool), X.indices, X.indptr),
            shape=X.shape,
        )
        return mask.toarray()
    return np.asarray(X) != 0


def _dense(X) -> np.ndarray:
    return (X.toarray() if sp.issparse(X) else np.asarray(X)).astype(np.float64)


def compare_motif_objects(
    old: anndata.AnnData, new: anndata.AnnData, sample_key: Optional[str]
) -> pd.DataFrame:
    """Per-sample metrics comparing the previous and regenerated motif
    matrices on their shared cells and motifs."""
    cells = new.obs_names.intersection(old.obs_names)
    motifs = new.var_names.intersection(old.var_names)
    logging.info(
        f"Comparing {len(cells)} shared cells x {len(motifs)} shared motifs "
        f"(old {old.shape}, new {new.shape})."
    )
    old_s = old[cells, motifs]
    new_s = new[cells, motifs]

    old_stored = _stored_mask(old_s.X)
    old_vals = _dense(old_s.X)
    new_stored = _stored_mask(new_s.X)
    new_vals = _dense(new_s.X)

    if sample_key and sample_key in new_s.obs.columns:
        groups = new_s.obs[sample_key].astype(str).to_numpy()
    else:
        groups = np.array(["all"] * len(cells))

    rows = []
    labels = list(pd.unique(groups)) + ["ALL"]
    for label in labels:
        sel = np.ones(len(cells), bool) if label == "ALL" else groups == label
        o_st, o_v = old_stored[sel], old_vals[sel]
        n_st, n_v = new_stored[sel], new_vals[sel]
        nan = np.isnan(n_v)
        with np.errstate(invalid="ignore", divide="ignore"):
            expected_old = np.log2(n_v + 1)
        both = o_st & ~nan
        diff = np.abs(o_v[both] - expected_old[both])
        holes = ~o_st
        below = (n_v < -1) & ~nan
        union = (holes | below).sum()
        rows.append({
            "sample": label,
            "n_cells": int(sel.sum()),
            "n_motifs": len(motifs),
            "old_fill_pct": 100 * o_st.mean(),
            "new_fill_pct": 100 * (n_st | nan).mean(),
            "new_nan_count": int(nan.sum()),
            "old_holes": int(holes.sum()),
            "new_below_minus1": int(below.sum()),
            "holes_vs_below_minus1_jaccard": (
                (holes & below).sum() / union if union else 1.0
            ),
            "max_abs_diff_old_vs_log2_new_plus_1": (
                float(np.nanmax(diff)) if diff.size else 0.0
            ),
            "old_min": float(np.nanmin(np.where(o_st, o_v, np.nan))),
            "old_max": float(np.nanmax(np.where(o_st, o_v, np.nan))),
            "new_min": float(np.nanmin(n_v)),
            "new_median": float(np.nanmedian(n_v)),
            "new_max": float(np.nanmax(n_v)),
        })

    df = pd.DataFrame(rows)
    df.attrs["motifs_only_old"] = list(old.var_names.difference(new.var_names))
    df.attrs["motifs_only_new"] = list(new.var_names.difference(old.var_names))
    return df
