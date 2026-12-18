# Docker image for MuPeXI2. Build from the repository root:
#
#     docker build -f containers/Dockerfile -t mupexi2:0.1.0 .
#
# Kept in step with containers/mupexi2.def through the shared containers/requirements.txt. The image
# carries the Python runtime, the pinned dependencies and MuPeXI2 itself; netMHCpan, VEP, the VEP
# cache and the sequence references are mounted at run time (see containers/README.md).
FROM python:3.13.5-slim

# Deliberately no apt layer, so this image and mupexi2.def install exactly the same things and the
# Apptainer recipe stays buildable on a cluster without real fakeroot. See containers/README.md if
# you use a tcsh netMHCpan.
COPY containers/requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir -r /tmp/requirements.txt

COPY . /opt/mupexi2
# --no-deps so pip cannot float the pins above while installing MuPeXI2 itself.
RUN pip install --no-cache-dir --no-deps /opt/mupexi2 && rm -rf /opt/mupexi2/.git

ENV LC_ALL=C.UTF-8 LANG=C.UTF-8

# No ENTRYPOINT on purpose: Nextflow and nf-core run their own command in the container.
# Invoke as `mupexi2 ...` or `python -m mupexi2.cli ...`.
CMD ["mupexi2", "--help"]

LABEL org.opencontainers.image.title="mupexi2" \
      org.opencontainers.image.description="Mutant Peptide Extractor and Informer (research tool)" \
      org.opencontainers.image.source="https://github.com/SRHgroup/mupexi2"
