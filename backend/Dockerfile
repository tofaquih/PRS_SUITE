FROM condaforge/miniforge3@sha256:006e761a6dcdb6e19e885c54616cad054c960a1191ce92fdf6fbbb9b34e9a279

RUN --mount=type=cache,target=/opt/conda/pkgs \
    conda create -y -n pgscatalog -c conda-forge -c bioconda pgscatalog.core=1.1.1 pgscatalog.match=0.4.0 pgscatalog.calc=0.3.1 zstandard

RUN --mount=type=cache,target=/opt/conda/pkgs \
    conda create -y -n fraposa -c conda-forge -c bioconda fraposa-pgsc=1.0.2

COPY backend/environment.yml /tmp/environment.yml
RUN --mount=type=cache,target=/opt/conda/pkgs \
    conda env update -n base -f /tmp/environment.yml

COPY vendor/PRSice_linux/PRSice_linux /opt/prsice/
RUN chmod +x /opt/prsice/PRSice_linux

COPY vendor/beagle.27Feb25.75f.jar /opt/beagle/beagle.jar

COPY backend/pipeline /app/pipeline
COPY tests /app/tests
