# Code-only build on top of the last registered atx_snap image.
#
# 0.32.5 (built from commit 3cf9e98) already contains R 4.3.0, the renv.lock
# packages, BPCells, seurat-disk, ArchR and the mm39 BSgenome/TxDb/org.Mm.eg.db,
# so this file only adds the rn8 BSgenome and refreshes the workflow code.
#
# If R/system dependencies change (renv.lock, renv/, the apt or R install lines),
# rebuild the full environment instead:
#   latch register . --dockerfile Dockerfile.full
# then point FROM below at the new image tag.
FROM 812206152185.dkr.ecr.us-west-2.amazonaws.com/13502_wf_init_snap_workflow:0.32.5-3cf9e9-wip-574485

# Drop the old image's workflow code so files deleted from wf/ don't linger.
# (/root/renv holds the installed R library; leave it alone.)
RUN rm -rf /root/wf

# Custom rn8 (GRCr8, Ensembl 116) BSgenome; UCSC and Bioconductor have none.
RUN R -e "options(timeout = 3600); utils::install.packages('https://github.com/atlasxomics/atx-common/releases/download/rn8-reference-v1.0.0/BSgenome.Rnorvegicus.ATX.rn8_1.0.0.tar.gz', repos = NULL, type = 'source'); stopifnot(requireNamespace('BSgenome.Rnorvegicus.ATX.rn8', quietly = TRUE))"

COPY . /root/

# Latch workflow registration metadata
# DO NOT CHANGE
RUN python3 -m pip install --upgrade latch
RUN pip install https://github.com/atlasxomics/atx-common/archive/refs/tags/v0.2.0.tar.gz
ARG tag
# DO NOT CHANGE
ENV FLYTE_INTERNAL_IMAGE $tag

WORKDIR /root
