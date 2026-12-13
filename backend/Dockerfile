FROM condaforge/miniforge3@sha256:006e761a6dcdb6e19e885c54616cad054c960a1191ce92fdf6fbbb9b34e9a279

RUN --mount=type=cache,target=/opt/conda/pkgs \
    conda create -y -n pgscatalog -c conda-forge -c bioconda pgscatalog.core=1.1.1 pgscatalog.match=0.4.0 pgscatalog.calc=0.3.1 zstandard

RUN --mount=type=cache,target=/opt/conda/pkgs \
    conda create -y -n fraposa -c conda-forge -c bioconda fraposa-pgsc=1.0.2

COPY backend/environment.yml /tmp/environment.yml
RUN --mount=type=cache,target=/opt/conda/pkgs \
    conda env update -n base -f /tmp/environment.yml

# Vendor binaries are checked against known SHA-256 sums (Round 71), so a wrong or
# changed file stops the build. PRSice-2 2.3.5 (PRSice_linux.zip from the GitHub release).
# Beagle 27Feb25.75f: the sum of vendor/beagle.27Feb25.75f.jar (sha256sum); another jar
# needs its own sum here, or the build stops.
ARG PRSICE_SHA256=81f7b40c5e096ef2ed60e872ea40d808990c0c474b1a6a0d19000609339fd8a1
ARG BEAGLE_SHA256=7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70
COPY vendor/PRSice_linux/PRSice_linux /opt/prsice/
COPY vendor/beagle.27Feb25.75f.jar /opt/beagle/beagle.jar
RUN test -n "$BEAGLE_SHA256" || { echo "set BEAGLE_SHA256 (sha256sum vendor/beagle.27Feb25.75f.jar)" >&2; exit 1; } \
 && echo "$PRSICE_SHA256  /opt/prsice/PRSice_linux" | sha256sum -c - \
 && echo "$BEAGLE_SHA256  /opt/beagle/beagle.jar" | sha256sum -c - \
 && chmod +x /opt/prsice/PRSice_linux

# runs as any user (run_case_v2.sh --as-me): tools that write to HOME write to /tmp
ENV HOME=/tmp MPLCONFIGDIR=/tmp

COPY backend/pipeline /app/pipeline
COPY tests /app/tests
