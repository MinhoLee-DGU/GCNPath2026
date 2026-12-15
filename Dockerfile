# GCNPath image: pip wheels + Debian's precompiled Bioconductor GSVA, no conda.
# CUDA-enabled (GPU) build.
#
# Why this shape:
#   - Debian bookworm (the base of python:3.8-slim) ships r-bioc-gsva 1.46.0 -- the exact version
#     the reference conda environment used -- as a binary package, so GSVA installs in seconds
#     instead of being compiled from source by BiocManager.
#   - python:3.8-slim is required rather than chosen: the saved weights were trained with
#     torch 1.11.0, which publishes wheels only up to Python 3.9, and the reference interpreter
#     for this model is Python 3.8. Python 3.8 is end-of-life, so the interpreter itself no longer
#     receives upstream security fixes; the platform runs offline, but this should be declared.
#
# R is only needed by the GSVA preprocessing step (process_cell_gsva.R); inference itself is pure
# Python, so a user who already has pathway scores never touches R.
#
# GPU notes:
#   - torch is the cu113 build, matching the CUDA version of the reference conda environment.
#     Its own CUDA code is self-contained (libtorch_cuda*.so resolves everything inside torch/lib).
#   - The PyTorch Geometric extensions are NOT: torch_sparse links the plain sonames
#     libcudart.so.11.0 and libcusparse.so.11, which torch does not expose (it bundles a hashed
#     libcudart and no cusparse at all). Without them "import torch_geometric" fails with
#     "libcusparse.so.11: cannot open shared object file". The two NVIDIA pip wheels below supply
#     exactly those two libraries (~273 MB) and LD_LIBRARY_PATH puts them on the loader path.
#     This keeps the bookworm base that r-bioc-gsva needs, unlike an nvidia/cuda base image.
#   - The image also runs on a host without a GPU: torch reports cuda unavailable and the model
#     falls back to CPU, while the extensions still load.
#   - Run with GPUs as:  docker run --gpus all ...
FROM python:3.8-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
    r-base-core \
    r-bioc-gsva \
    r-bioc-preprocesscore \
    libxrender1 \
    libxext6 \
    libgomp1 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# CUDA variant of the torch / PyG wheels. cpu is possible but then the model cannot use a GPU.
ARG TORCH_VARIANT=cu113

COPY requirements.txt /app/requirements.txt

RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir --index-url https://download.pytorch.org/whl/${TORCH_VARIANT} \
        torch==1.11.0+${TORCH_VARIANT} && \
    pip install --no-cache-dir \
        --find-links https://data.pyg.org/whl/torch-1.11.0+${TORCH_VARIANT}.html \
        torch-scatter==2.0.9 torch-sparse==0.6.15 && \
    pip install --no-cache-dir nvidia-cuda-runtime-cu11 nvidia-cusparse-cu11 && \
    pip install --no-cache-dir --find-links https://data.dgl.ai/wheels/repo.html dgl==1.1.0 && \
    pip install --no-cache-dir -r /app/requirements.txt

# The PyG extensions look for libcudart.so.11.0 / libcusparse.so.11 by their plain sonames
ENV LD_LIBRARY_PATH=/usr/local/lib/python3.8/site-packages/nvidia/cuda_runtime/lib:/usr/local/lib/python3.8/site-packages/nvidia/cusparse/lib

# dgllife imports dgl, which otherwise prints a backend-selection warning on every run
ENV DGLBACKEND=pytorch

# Optional R visualization packages for Procedure Step F (kept after pip install so dependency layers stay cached)
RUN apt-get update && apt-get install -y --no-install-recommends \
    r-cran-dplyr \
    r-cran-ggplot2 \
    r-cran-ggpubr \
    r-cran-ggrastr \
    r-cran-pheatmap \
    r-cran-data.table \
    && rm -rf /var/lib/apt/lists/*

# Non-root runtime user without a home directory (created before COPY so /app is writable by gcnpath)
RUN groupadd -g 10001 gcnpath && \
    useradd -u 10001 -g 10001 -M -d /tmp -s /usr/sbin/nologin gcnpath

# The image is self-contained: code, fixed inputs, the bundled GDSC/CCLE examples and
# pretrained weights. .dockerignore decides exactly what lands here, and this
# COPY comes last so that editing data never invalidates the dependency layers above.
COPY --chown=10001:10001 . /app
RUN mkdir -p /app/processed/cell_data_biocarta /app/processed/drug_data /app/results/IC50_GDSC/Normal/RGCN /app/exe /out && \
    chown -R 10001:10001 /app /out

CMD ["/bin/bash"]

# ---- Platform metadata and runtime hardening (kept after the last COPY so dependency layers stay cached) ----
ARG VCS_REF=uncommitted
LABEL org.opencontainers.image.title="gcnpath" \
      org.opencontainers.image.version="1.0.0" \
      org.opencontainers.image.revision="${VCS_REF}" \
      org.opencontainers.image.description="GCNPath: anticancer drug response (ln IC50) prediction from pathway-graph transcriptomics (GSVA BIOCARTA) and drug molecular graphs; batch CLI (process_cell.sh, process_drug.sh, predict.sh)"

# Redirect every runtime write (caches, temp files, bytecode) to /tmp so the root FS can be read-only
ENV HOME=/tmp \
    TMPDIR=/tmp \
    TMP=/tmp \
    TEMP=/tmp \
    R_USER=/tmp \
    R_LIBS_USER=/tmp/R \
    XDG_CACHE_HOME=/tmp/.cache \
    XDG_CONFIG_HOME=/tmp/.config \
    MPLCONFIGDIR=/tmp/matplotlib \
    DGLDEFAULTDIR=/tmp/.dgl \
    DGL_DOWNLOAD_DIR=/tmp/.dgl \
    TORCH_HOME=/tmp/.cache/torch \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONNOUSERSITE=1

USER 10001:10001
