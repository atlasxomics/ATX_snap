'''TEST WORKFLOW: regenerate only the motif objects of a finished atx_snap
project with the motif deviation fix.

This branch replaces snap_workflow with this one so that registering it cannot
publish a new version of the production workflow. The full workflow lives on
the main branch and on claude/project-thread-myxog5.
'''
import logging
import subprocess

from pathlib import Path

import anndata

from latch import message
from latch.resources.tasks import custom_task
from latch.resources.workflow import workflow
from latch.types import LatchDir
from latch.types.metadata import LatchAuthor, LatchMetadata, LatchParameter

import wf.features as ft
import wf.motif_fix as mf
import wf.plotting as pl
import wf.spatial as sp


logging.basicConfig(
    format="%(levelname)s - %(asctime)s - %(message)s", level=logging.INFO
)


@custom_task(cpu=16, memory=264, storage_gib=2000)
def motif_fix_task(
    project_dir: LatchDir,
    output_dir: LatchDir,
    output_suffix: str = "_motif_fix",
    svg_point_size: float = 2.0,
    motifs_to_plot: str = "",
) -> LatchDir:

    project_name = mf.child_name(project_dir.remote_path)
    out_name = f"{project_name}{output_suffix}"
    results = Path(f"/root/{out_name}")
    dirs = {
        "seurat": results / "seurat_objects",
        "anndata": results / "anndata",
        "tables": results / "tables",
        "figures": results / "figures",
    }
    for d in dirs.values():
        d.mkdir(parents=True, exist_ok=True)

    inputs = Path("/root/motif_fix_inputs")
    root = project_dir.remote_path.rstrip("/")

    logging.info("Downloading saved ArchRProject...")
    archr_remote = LatchDir(f"{root}/{project_name}_ArchRProject")
    archr_path = Path(archr_remote.local_path)
    if not (archr_path / "Save-ArchR-Project.rds").is_file():
        raise FileNotFoundError(
            f"No saved ArchRProject at {archr_remote.remote_path}"
        )

    logging.info("Downloading previous motif Seurat objects...")
    old_seurat = mf.download_matching(
        project_dir, ["seurat_objects", ""], "_SeuratObjMotif.rds",
        inputs / "old_seurat",
    )
    if not old_seurat:
        raise FileNotFoundError("No *_SeuratObjMotif.rds in previous output.")
    samples = sorted(
        p.name[: -len("_SeuratObjMotif.rds")] for p in old_seurat
    )

    old_combined = mf.find_project_file(
        project_dir, ["anndata", ""], "combined_motifs.h5ad"
    )
    if old_combined is None:
        raise FileNotFoundError(
            "Previous output needs anndata/combined_motifs.h5ad."
        )
    old_combined_path = mf.download_file(old_combined, inputs / "old_anndata")

    logging.info("Regenerating motif objects...")
    subprocess.run(
        [
            "Rscript", "/root/wf/R/motif_fix.R",
            str(archr_path), str(inputs / "old_seurat"),
        ],
        check=True,
    )

    logging.info("Combining regenerated motif AnnData...")
    adata_motif = ft.load_and_combine_data("m_converted")

    old_motif = anndata.read_h5ad(old_combined_path)
    adata_motif = mf.adopt_previous_annotations(adata_motif, old_motif)

    sample_key = "sample" if "sample" in adata_motif.obs.columns else (
        "Sample" if "Sample" in adata_motif.obs.columns else None
    )
    qc = mf.compare_motif_objects(old_motif, adata_motif, sample_key)
    qc.to_csv(dirs["tables"] / "motif_fix_qc.csv", index=False)
    logging.info(f"Motif fix QC:\n{qc.to_string()}")
    for key in ("motifs_only_old", "motifs_only_new"):
        if qc.attrs[key]:
            logging.warning(f"{key}: {qc.attrs[key]}")
    try:
        cluster_key = next(
            (k for k in ("cluster", "Clusters") if k in adata_motif.obs.columns),
            None,
        )
        requested = [m.strip() for m in motifs_to_plot.split(",") if m.strip()]
        mf.plot_motif_comparison(
            old_motif, adata_motif, dirs["figures"] / "motif_fix",
            sample_key, cluster_key, motifs=requested or None,
            flip_y=True,
        )
    except Exception as e:
        warning = f"Before/after motif plots failed: {e}"
        logging.warning(warning)
        message(typ="warning", data={"title": "Motif plots failed", "body": warning})
    del old_motif

    try:
        svg_df = sp.run_spatial_autocorr(adata_motif, n_jobs=4)
        svg_df.to_csv(dirs["tables"] / "svg_motifs.csv")
        pl.plot_svg_spatial(
            adata_motif,
            svg_df,
            samples,
            str(dirs["figures"] / "svg_spatial_motifs.png"),
            modality="Motifs",
            top_n=10,
            pt_size=svg_point_size,
            html_output_path=str(dirs["figures"] / "svg_spatial_motifs.html"),
        )
    except Exception as e:
        warning = f"Spatial autocorrelation (motifs) failed: {e}"
        logging.warning(warning)
        message(typ="warning", data={"title": "SVG motifs failed", "body": warning})

    logging.info("Saving combined motif AnnData...")
    ft.save_anndata_objects(adata_motif, "_motifs", dirs["anndata"])

    for f in Path(".").glob("*_m_converted.h5ad"):
        subprocess.run(["mv", str(f), str(dirs["anndata"])], check=True)
    for f in Path(".").glob("*_SeuratObjMotif.rds"):
        subprocess.run(["mv", str(f), str(dirs["seurat"])], check=True)

    out_remote = f"{output_dir.remote_path.rstrip('/')}/{out_name}"
    logging.info(f"Uploading results to {out_remote}...")
    return LatchDir(str(results), out_remote)


metadata = LatchMetadata(
    display_name="atx_snap motif fix (TEST)",
    author=LatchAuthor(
        name="James McGann",
        email="jamesm@atlasxomics.com",
        github="github.com/atlasxomics",
    ),
    repository="https://github.com/atlasxomics/ATX_snap",
    license="MIT",
    parameters={
        "project_dir": LatchParameter(
            display_name="previous project output",
            description="Output folder of a finished atx_snap run, e.g. "
                        "latch:///epi_analysis_snap/<project>. Must contain "
                        "<project>_ArchRProject, seurat_objects/ and anndata/.",
            batch_table_column=True,
        ),
        "output_dir": LatchParameter(
            display_name="output directory",
            description="Parent folder for the regenerated motif files; they "
                        "are written to <project><output suffix>/.",
            batch_table_column=True,
        ),
        "output_suffix": LatchParameter(
            display_name="output suffix",
            batch_table_column=True,
        ),
        "motifs_to_plot": LatchParameter(
            display_name="motifs to plot",
            description="Optional comma-separated motif names (as in the h5ad, "
                        "e.g. Sfpi1-265,Bhlha15-87). Empty: the 4 most affected "
                        "motifs plus the least affected one.",
        ),
        "svg_point_size": LatchParameter(
            display_name="SVG point size",
            hidden=True,
        ),
    },
)


@workflow(metadata)
def motif_fix_workflow(
    project_dir: LatchDir,
    output_dir: LatchDir = LatchDir("latch:///epi_analysis_snap/"),
    output_suffix: str = "_motif_fix",
    svg_point_size: float = 2.0,
    motifs_to_plot: str = "",
) -> LatchDir:
    """Regenerate the motif objects of a finished project with the motif
    deviation fix, without rerunning the full workflow.

    # atx_snap motif fix (TEST)

    Reads a previous atx_snap output and rewrites only the files built from
    the per-cell motif deviation matrix, using chromVAR z-scores without the
    old log2(x + 1) transform and without turning missing values into zeros.
    Motifs, cells, metadata, images, impute weights and `.uns` tables are
    taken from the previous output, so old and new files differ only in
    their motif values.

    ## Outputs (in `<output directory>/<project><output suffix>/`)
    * `seurat_objects/<run>_SeuratObjMotif.rds`
    * `anndata/<run>_m_converted.h5ad`, `combined_motifs.h5ad`,
      `combined_sm_motifs.h5ad`
    * `tables/svg_motifs.csv`, `figures/svg_spatial_motifs.*`
    * `figures/motif_fix/`: before/after spatial maps and per-cluster
      violins for selected motifs (PNGs plus `motif_fix_comparison.pdf`)
    * `tables/motif_fix_qc.csv`: per-sample comparison with the previous
      `combined_motifs.h5ad` (fill, NaNs, holes vs. z < -1 Jaccard, max
      |old - log2(new + 1)|, value ranges)
    """
    return motif_fix_task(
        project_dir=project_dir,
        output_dir=output_dir,
        output_suffix=output_suffix,
        svg_point_size=svg_point_size,
        motifs_to_plot=motifs_to_plot,
    )
