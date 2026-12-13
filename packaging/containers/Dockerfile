# MetaWrap2 container image.
#
# Ships the lightweight MetaWrap2 core (python3 + biopython + the metawrap2
# package). Heavy per-module tools live in the per-module conda environments
# under src/metawrap2/envs/ and can be layered on top as needed (see the build
# args below), which keeps the base image small for users who only need part of
# the pipeline.
#
# Build the core image, from the repository root:
#   docker build -t metawrap2:core -f packaging/containers/Dockerfile .
#
# Build with one or more module environments layered in. The yamls are named
# after the environment, not the module, so the binning tools come from
# bins.yaml:
#   docker build --build-arg MODULE_ENVS="src/metawrap2/envs/bins.yaml" \
#     -t metawrap2:binning -f packaging/containers/Dockerfile .

FROM mambaorg/micromamba:1.5-jammy

# Optional space-separated list of env YAMLs to install into the base env.
ARG MODULE_ENVS=""

USER root
WORKDIR /opt/metawrap2

# Copy the repository into the image.
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/metawrap2

# Core runtime, from conda rather than pip so the compiled stack comes from one solver. Every
# runtime dependency is listed with both bounds, so the `pip install` below has nothing left to
# fetch; pyrodigal and pyhmmer were missing, and pip pulled them from PyPI as wheels built against
# a different stack than the rest. Keep in step with [project].dependencies in pyproject.toml.
RUN micromamba install -y -n base -c conda-forge -c bioconda \
        "python>=3.10" "biopython>=1.79,<2" "numpy>=1.20,<3" "pandas>=1.3,<4" \
        "matplotlib-base>=3.5,<4" "seaborn>=0.11,<0.14" "scipy>=1.7,<2" "tqdm>=4.60,<5" \
        "pyrodigal>=3.0,<4" "pyhmmer>=0.10,<0.13" pip && \
    micromamba clean --all --yes

ARG MAMBA_DOCKERFILE_ACTIVATE=1
# Installs the metawrap2 package and its `metawrap2` console command on PATH.
RUN pip install --no-cache-dir /opt/metawrap2

# Optionally layer in per-module tool environments.
RUN if [ -n "$MODULE_ENVS" ]; then \
        for env_file in $MODULE_ENVS; do \
            echo "Installing $env_file into base env" && \
            micromamba install -y -n base -f "/opt/metawrap2/$env_file" ; \
        done && \
        micromamba clean --all --yes ; \
    fi

USER $MAMBA_USER
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh"]
CMD ["metawrap2", "--help"]
