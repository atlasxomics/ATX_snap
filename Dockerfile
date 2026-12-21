# Code-only build on top of the last registered atx_snap image.
#
# 0.32.5 (built from commit 3cf9e98) already contains R 4.3.0, the renv.lock
# packages, BPCells, seurat-disk, ArchR and the mm39 BSgenome/TxDb/org.Mm.eg.db,
# so this file only refreshes the workflow code. No R packages are compiled here.
#
# If R/system dependencies change (renv.lock, renv/, the apt or R install lines),
# rebuild the full environment instead:
#   latch register . --dockerfile Dockerfile.full
# then point FROM below at the new image tag.
FROM 812206152185.dkr.ecr.us-west-2.amazonaws.com/13502_wf_init_snap_workflow:0.32.5-3cf9e9-wip-574485

# Drop the old image's workflow code so files deleted from wf/ don't linger.
# (/root/renv holds the installed R library; leave it alone.)
RUN rm -rf /root/wf

COPY . /root/

# Latch workflow registration metadata
# DO NOT CHANGE
RUN python3 -m pip install --upgrade latch
RUN pip install https://github.com/atlasxomics/atx-common/archive/refs/tags/v0.1.0.tar.gz
ARG tag
# DO NOT CHANGE
ENV FLYTE_INTERNAL_IMAGE $tag

WORKDIR /root
