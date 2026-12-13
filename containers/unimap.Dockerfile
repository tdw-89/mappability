# Unified image for every process in the mappability pipeline:
# Julia + precompiled UniMap.jl + bowtie2 + samtools.
#
# Published as ghcr.io/tdw-89/unimap:0.3.0 (params.container_unimap).
#
# Build for linux/amd64 explicitly -- Unity and AWS Batch are x86_64:
#
#   docker buildx build --platform linux/amd64 \
#       -f containers/unimap.Dockerfile \
#       -t ghcr.io/tdw-89/unimap:0.3.0 --push .
#
# Bump UNIMAP_REF to the pushed UniMap.jl commit and tag together.

FROM julia:1.13.2-trixie

ARG UNIMAP_REPO=https://github.com/tdw-89/UniMap.jl.git
ARG UNIMAP_REF=c5bdca6100f68bbf63e3dc630d734f916d4ae3d8

# bowtie2 runs inside ALIGN_BATCH (streamed directly to/from UniMap.jl) and
# BOWTIE2_BUILD; samtools builds .fai indexes; procps provides ps for Nextflow.
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        bowtie2 \
        samtools \
        git \
        ca-certificates \
        procps \
        gawk \
        tar \
    && rm -rf /var/lib/apt/lists/*

ENV JULIA_CPU_TARGET="generic;sandybridge,-xsaveopt,clone_all;haswell,-rdrnd,base(1);x86-64-v4,-rdrnd,base(1)"

RUN git clone --quiet "${UNIMAP_REPO}" /opt/UniMap.jl \
    && git -C /opt/UniMap.jl checkout --quiet "${UNIMAP_REF}"

# Precompile UniMap explicitly (not CairoMakie/GLMakie, which only `unimap view` loads).
RUN export JULIA_DEPOT_PATH=/opt/julia_depot JULIA_PKG_PRECOMPILE_AUTO=0 \
           JULIA_NUM_THREADS=1,0 JULIA_PKG_CONCURRENT_DOWNLOADS=1 \
    && julia --project=/opt/UniMap.jl -e 'using Pkg; Pkg.instantiate(); \
           Base.compilecache(Base.identify_package("UniMap"))' \
    && chmod -R a+rX /opt/julia_depot /opt/UniMap.jl

ENV JULIA_DEPOT_PATH=/tmp/julia_depot:/opt/julia_depot
ENV UNIMAP_PROJECT=/opt/UniMap.jl

RUN bowtie2 --version | head -1 \
    && bowtie2-build --version | head -1 \
    && samtools --version | head -1 \
    && git --version \
    && su nobody -s /bin/bash -c 'cd /tmp && julia -t 1,0 --project=/opt/UniMap.jl -m UniMap --version' \
    && if [ -d /tmp/julia_depot/compiled ]; then \
           echo "precompiled caches were not reused:" >&2; ls -R /tmp/julia_depot/compiled >&2; exit 1; \
       fi \
    && rm -rf /tmp/julia_depot

CMD ["/bin/bash"]
