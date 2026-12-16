FROM mambaorg/micromamba:2.10.0@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

COPY --chown=$MAMBA_USER:$MAMBA_USER runtime-linux-64.lock /tmp/runtime-linux-64.lock
COPY --chown=$MAMBA_USER:$MAMBA_USER dist/noarch/bisulfiteampliconseq-*.conda /tmp/package/

RUN micromamba install --yes --name base --file /tmp/runtime-linux-64.lock && \
    micromamba install --yes --offline --no-deps --name base /tmp/package/bisulfiteampliconseq-*.conda && \
    micromamba clean --all --yes

LABEL org.opencontainers.image.title="BSASPipeline" \
      org.opencontainers.image.version="0.1.0" \
      org.opencontainers.image.description="Bisulfite amplicon sequencing analysis with methylpy"

ENV PATH="/opt/conda/bin:${PATH}" \
    MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp/bsaspipeline-matplotlib

ENTRYPOINT ["/opt/conda/bin/BisulfiteAmpliconseq"]
CMD ["--help"]