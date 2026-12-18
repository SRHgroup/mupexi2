# Containers for MuPeXI2

Two recipes, one set of pins:

| File | Use |
| --- | --- |
| `requirements.txt` | The pinned Python dependencies. Both recipes install from it, so they cannot drift. |
| `mupexi2.def` | Apptainer/Singularity, which is what Computerome runs. |
| `Dockerfile` | Docker/Podman, and the route to a registry image if MuPeXI2 is ever published. |

These are *definitions*, not images. Nothing is pullable until someone builds and publishes one.

## Build

```bash
apptainer build --fakeroot mupexi2.sif containers/mupexi2.def
```

```bash
docker build -f containers/Dockerfile -t mupexi2:0.1.0 .
```

Both must be run from the repository root, because the recipes copy the working tree in.

On Computerome, two things about the Apptainer build are not obvious:

* **Build on local disk, not `/home/projects`.** That filesystem is mounted `nodev` and does not
  support xattrs, and extracting the base image onto it fails. Point Apptainer at a scratch
  directory first:

  ```bash
  export PATH=/services/tools/apptainer/1.5.3/bin:$PATH
  B=$(mktemp -d /tmp/mpxbuild.XXXXXX); export APPTAINER_TMPDIR=$B/tmp APPTAINER_CACHEDIR=$B/cache
  mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"
  apptainer build --fakeroot "$B/mupexi2.sif" containers/mupexi2.def
  ```

* **There is no real fakeroot.** The user is not in `/etc/subuid` and the `fakeroot` command is
  absent, so `--fakeroot` falls back to a root-mapped namespace in which `apt-get` cannot drop
  privileges and dies. `pip` is unaffected. This is why neither recipe has an apt layer.

Verified on 2026-12-18 with Apptainer 1.5.3: a 92 MB `.sif` carrying Python 3.13.5, pandas 2.3.2,
numpy 2.3.2, biopython 1.85, psutil 7.0.0 and MuPeXI2 on the console-script path.

## What the image does not contain

Only the Python side is baked in: Python 3.13.5, the pinned dependencies, and MuPeXI2 itself. Every
external tool stays outside and is named by path in your `config.ini`:

| Tool | Why it is not in the image |
| --- | --- |
| netMHCpan | Licensed, not redistributable. Mount it and point `[netMHC] MHC` at it. |
| VEP + cache | The cache is multi-GB. Mount both and point `[EnsemblVEP] VEP` / `VEPdir` at them. |
| cDNA / proteome / COSMIC | Reference data, multi-GB. Mount and set under `[References]`. |
| `pepmatch_db_x86_64` | Site-installed binary. Mount and set `[PeptideMatch] PM`. |

So a run binds the paths its config mentions, for example:

```bash
apptainer exec \
  -B /home/projects/SRHgroup/apps \
  -B /home/projects/SRHgroup/data \
  -B /home/projects/SRHgroup/projects \
  mupexi2.sif \
  mupexi2 -v input.vcf -a HLA-A02:01 -c /path/to/config.computerome.ini -o out.mupexi
```

## Two things that will bite you

**VEP runs from outside the image.** MuPeXI2 shells out to the `vep` script named in `config.ini`.
A host VEP mounted into the container needs its own Perl and CPAN dependencies *inside* the
container, which this image does not provide. Until VEP is either installed in the image or run as a
separate step, run MuPeXI2 in the container only where VEP is not invoked, or keep running it on the
host. This is the open question that decides whether the image is actually usable end to end.

**netMHCpan 4.0 wants tcsh and a path containing `4.0`.** The image has no tcsh, because the runs
here point at a bash launcher port under a directory named `4.0a` and because an unprivileged
Apptainer build cannot install one. Keep pointing at that port; the version check in netMHCpan's own
wrapper reads the version out of its path. If you must use the stock tcsh script, add

```
apt-get update && apt-get install -y --no-install-recommends tcsh
```

to the recipe and build somewhere with real root or fakeroot — Docker, or a machine where you are in
`/etc/subuid`.

**pytest is not in the image.** It is a dev dependency, so the runtime image does not carry it; run
the test suite on the host or in CI, against the same pinned versions.

## Versions

Pinned to what was verified working on Computerome (`anaconda3/2025.06-1`) on 2026-12-18:
Python 3.13.5, numpy 2.3.2, pandas 2.3.2, biopython 1.85, psutil 7.0.0, six 1.17.0.

The external tools in use there at that time, for the record, were netMHCpan 4.0a (bash port),
VEP release-95.1 with its own cache, Ensembl 95 cDNA and peptide references, and the COSMIC census
of 2019-02-05. Those are configuration, not image contents.
