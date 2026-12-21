# Containers for MuPeXI2

Four recipes, one set of pins:

| File | Use |
| --- | --- |
| `requirements.txt` | The pinned Python dependencies. Every recipe installs from it, so they cannot drift. |
| `mupexi2.def` | Apptainer/Singularity, Python side only. Smallest image; VEP stays on the host. |
| `Dockerfile` | The same image for Docker/Podman. |
| `mupexi2-vep.def` | Apptainer/Singularity **with Ensembl VEP 95.1 inside**. Use this one unless you have a reason not to. |
| `Dockerfile.vep` | The same image for Docker/Podman. |

These are *definitions*, not images. Nothing is pullable until someone builds and publishes one.

## Which one to use

`mupexi2-vep.def`, in almost all cases. VEP costs only ~15 MB on top of the Python-only image, and
it removes the pipeline's most fragile external dependency — the host VEP needs
`module load perl/5.36.1 ensembl-tools/90` to compile at all, and has been seen failing on
individual nodes whose perl could not load `libnsl.so.1` (six of eleven jobs in one cohort run,
same code and same data, succeeding elsewhere). A VEP inside the image does not care what a node's
system perl looks like.

Keep the Python-only image if you deliberately want the host's VEP to stay authoritative.

## Build

```bash
apptainer build --fakeroot mupexi2-vep.sif containers/mupexi2-vep.def
```

```bash
docker build -f containers/Dockerfile.vep -t mupexi2-vep:0.1.0 .
```

Both must be run from the repository root, because the recipes copy the working tree in. Swap in
`mupexi2.def` / `Dockerfile` for the Python-only image.

On Computerome, three things about the Apptainer build are not obvious:

* **Build on a compute node, not the login node.** The login node's memory cap kills the build part
  way through, usually during the VEP download, leaving `exit status 137`. Submit it instead:

  ```bash
  sbatch --account=srhgroup --partition=thinnode --cpus-per-task=4 --mem=16G --time=02:00:00 build.sh
  ```

* **Build on local disk, not `/home/projects`.** That filesystem is mounted `nodev` and does not
  support xattrs, and extracting the base image onto it fails. Point Apptainer at a scratch
  directory first, and keep the recipe somewhere the compute node can read:

  ```bash
  export PATH=/services/tools/apptainer/1.5.3/bin:$PATH
  B=$(mktemp -d /tmp/mpxbuild.XXXXXX); export APPTAINER_TMPDIR=$B/tmp APPTAINER_CACHEDIR=$B/cache
  mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"
  apptainer build --fakeroot "$B/mupexi2-vep.sif" containers/mupexi2-vep.def
  ```

* **There is no real fakeroot, but apt still works.** The user is not in `/etc/subuid` and the
  `fakeroot` command is absent, so `--fakeroot` falls back to a root-mapped namespace. A plain
  `apt-get` dies there because it cannot drop privileges to the `_apt` user
  (`E: setgroups 65534 failed`). Running apt *as root* skips that call and works fine:

  ```
  apt-get -o APT::Sandbox::User=root update
  ```

  This is what `mupexi2-vep.def` does. An earlier note here said an apt layer was impossible on this
  cluster; that was wrong, and it is why `mupexi2.def` has no apt layer — it does not need one, not
  because it could not have one.

Verified on 2026-12-21 with Apptainer 1.5.3:

| Image | Size |
| --- | --- |
| `mupexi2.sif` (Python only) | 92 MB |
| `mupexi2-vep.sif` (with VEP 95.1) | 107 MB |

Uncompressed inside the VEP image: Python site-packages 183 MB (numpy and pandas dominate), perl
~32 MB, the Ensembl API and VEP itself 24 MB. VEP is the *cheapest* major component in the image.

It is light for three reasons: the Ensembl API is pure Perl, every CPAN dependency VEP needs exists
as a prebuilt Debian package, and `--NO_HTSLIB` skips the `Bio::DB::HTS` bindings — MuPeXI2 runs VEP
`--offline` against a cache and never passes `--fasta`, so they are never loaded, and leaving them
out keeps a C toolchain out of the image entirely.

### Correctness check

The containerised VEP was run against the host's own 17 GB cache and compared with the host VEP on
the same input, using the exact argument list MuPeXI2 builds. The 46 annotation rows were
**identical**, both reporting API version 95. The container needed nothing from the host but the
cache bind mount; the host VEP needed its environment modules loaded.

## What the images do not contain

| Tool | `mupexi2` | `mupexi2-vep` | Why |
| --- | --- | --- | --- |
| VEP (the program) | mounted | **in the image** | Pure Perl, ~24 MB. |
| VEP cache | mounted | mounted | ~17 GB of reference data. Point `[EnsemblVEP] VEPdir` at it. |
| netMHCpan | mounted | mounted | Licensed, not redistributable. Point `[netMHC] MHC` at it. |
| cDNA / proteome / COSMIC | mounted | mounted | Reference data, multi-GB. Set under `[References]`. |
| `pepmatch_db_x86_64` | mounted | mounted | Site-installed binary. Set `[PeptideMatch] PM`. |

With `mupexi2-vep`, set `[EnsemblVEP] VEP` to `/opt/vep/vep` (the image also puts `vep` on `PATH`)
and leave `VEPdir` pointing at the mounted cache. A run binds the paths its config mentions:

```bash
apptainer exec \
  -B /home/projects/SRHgroup/apps \
  -B /home/projects/SRHgroup/data \
  -B /home/projects/SRHgroup/projects \
  mupexi2-vep.sif \
  mupexi2 -v input.vcf -a HLA-A02:01 -c /path/to/config.computerome.ini -o out.mupexi
```

## Two things that will bite you

**The VEP cache must match the VEP release.** The image pins VEP 95.1, so it needs a 95 cache. If
you ever move the image to a newer VEP, the mounted cache has to move with it; VEP will refuse a
mismatch rather than silently mis-annotate, but it will stop the run.

**netMHCpan 4.0 wants tcsh and a path containing `4.0`.** Neither image has tcsh, because the runs
here point at a bash launcher port under a directory named `4.0a`. Keep pointing at that port; the
version check in netMHCpan's own wrapper reads the version out of its path. If you must use the
stock tcsh script, add `tcsh` to the apt list in `mupexi2-vep.def` — as above, apt does work.

**pytest is not in either image.** It is a dev dependency, so the runtime images do not carry it;
run the test suite on the host or in CI, against the same pinned versions.

## Versions

Pinned to what was verified working on Computerome (`anaconda3/2025.06-1`): Python 3.13.5,
numpy 2.3.2, pandas 2.3.2, biopython 1.85, psutil 7.0.0, six 1.17.0, and in the VEP image
Ensembl VEP release 95.1 with the Ensembl 95 API.

The external tools in use there, for the record, were netMHCpan 4.0a (bash port), the VEP 95 cache,
Ensembl 95 cDNA and peptide references, and the COSMIC census of 2019-02-05. Apart from VEP in the
`mupexi2-vep` image, those are configuration, not image contents.
