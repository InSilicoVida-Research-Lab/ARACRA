# ARACRA container. Build from the repository root:
#   docker build -t aracra .
# Run (publishes to this machine only; Streamlit has no authentication):
#   docker run --rm -e ARACRA_BIND_ADDR=0.0.0.0 -p 127.0.0.1:8501:8501 \
#       -v /path/to/databases:/data/databases -v /path/to/work:/data/work aracra
#
# References are not baked into the image. Build or copy them into the
# /data/databases volume (same layout setup.sh produces).
# amd64 only: several bioconda packages have no ARM64 build.
FROM --platform=linux/amd64 condaforge/mambaforge:24.9.2-0

COPY ARACRA/environment.yml /tmp/environment.yml
RUN mamba env create -f /tmp/environment.yml \
    && mamba clean -afy \
    && rm /tmp/environment.yml

# DRomics comes from CRAN. library() makes the build fail if the install did.
RUN conda run --no-capture-output -n test_ARACRA Rscript -e \
    'options(timeout=1200); install.packages("DRomics", repos="https://cloud.r-project.org"); library(DRomics)'

# Copy named files only, so a local .env or run output never enters the image.
WORKDIR /opt/aracra
COPY ARACRA/aracra_star_app.py ARACRA/app_helpers.py ARACRA/aop_helpers.py ARACRA/aop_ui.py ARACRA/main.nf ARACRA/nextflow.config ARACRA/run_app.sh ARACRA/setup.sh ./
COPY ARACRA/lib ./lib
COPY ARACRA/scripts ./scripts
COPY ARACRA/aop_packs ./aop_packs

ENV PATH=/opt/conda/envs/test_ARACRA/bin:$PATH \
    ARACRA_DB_DIR=/data/databases \
    ARACRA_WORK_ROOT=/data/work \
    ARACRA_BIND_ADDR=127.0.0.1

EXPOSE 8501

# Loopback by default. With bridge networking set ARACRA_BIND_ADDR=0.0.0.0 as
# shown above, or use --network host and keep the default.
CMD ["bash", "-c", "source lib/aracra_common.sh && mkdir -p \"$ARACRA_WORK_ROOT/work\" \"$ARACRA_WORK_ROOT/results\" && aracra_write_env /opt/aracra /opt/conda /opt/conda/envs/test_ARACRA \"$ARACRA_DB_DIR\" docker && exec streamlit run aracra_star_app.py --server.address \"$ARACRA_BIND_ADDR\" --server.port \"$ARACRA_DEFAULT_PORT\" --server.headless true --server.fileWatcherType none"]
