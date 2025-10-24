# syntax=docker/dockerfile:1.7-labs
FROM mambaorg/micromamba:1.5.8
ARG MAMBA_DOCKERFILE_ACTIVATE=1
SHELL ["/bin/bash","-lc"]


RUN micromamba install -y -n base -c conda-forge -c bioconda \
    r-base=4.3.* \
    r-devtools r-optparse r-data.table r-matrix r-rcpp r-nnls r-ape \
    bioconductor-biobase bioconductor-biocgenerics bioconductor-annotationdbi \
    r-pkgmaker r-biocmanager r-checkmate \
    r-l1pack r-reshape r-reshape2 r-cowplot r-pheatmap \
    openjdk>=11 \
    git libxml2 libcurl openssl make gxx_linux-64 pkg-config \
 && micromamba clean -a -y



ENV PATH="/opt/conda/bin:${PATH}"


RUN micromamba run -n base bash -euxo pipefail -c \
  "which git && git --version && \
   git clone https://github.com/renozao/xbioc /tmp/xbioc && \
   cd /tmp/xbioc && \
   git checkout \"master\" && \
   which R && R --version && \
   R CMD INSTALL -l /opt/conda/lib/R/library --no-multiarch --no-test-load ."


ARG SCDC_GITHUB_REF=master

RUN micromamba run -n base bash -euxo pipefail -c \
  "which git && git --version && \
   git clone https://github.com/omnideconv/SCDC /tmp/SCDC && \
   cd /tmp/SCDC && \
   git checkout \"$SCDC_GITHUB_REF\" && \
   which R && R --version && \
   R CMD INSTALL -l /opt/conda/lib/R/library --no-multiarch --no-test-load ."


WORKDIR /app
USER root
COPY --chown=$MAMBA_USER:$MAMBA_USER method/ /app/method/
USER $MAMBA_USER

ENV OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
WORKDIR /work
ENTRYPOINT ["micromamba","run","-n","base","Rscript","/app/method/cli.R"]


LABEL org.opencontainers.image.title="omnideconv-method-scdc" \
org.opencontainers.image.source="https://github.com/LorenzoMerotto/omnideconv-method-scdc" \
org.opencontainers.image.licenses="MIT"