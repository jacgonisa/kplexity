"""k-mer counting engine for `kplex run`.

Counts distinct vs total k-mers across a range of k using FASTK/Kplex (preferred),
Tuna or KMC, then computes the k-plexity curve (fraction_unique = distinct / total) and
the theoretical fraction (denominator = number of k-mer positions in the sequence).

Curve CSV schema (matches the original pipeline):
    k, unique_kmers, total_kmers, fraction_unique
Theoretical CSV adds:
    total_kmers_theoretical, fraction_unique_theoretical, truncation_fraction, ...
"""
from __future__ import annotations
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

# NCBI-style descriptions ("... chromosome 3"), UCSC/T2T/TAIR-style names (chr1, Chr1, chrX; not chrM, chrUn or
# chr1_..._random) and linkage groups
DEFAULT_CHROM_REGEX = r"(?i)chromosome|\bchr(?:\d+|[XYZW])?\b|\bLG\d|linkage group"


# ----------------------------------------------------------------------------- helpers
def parse_k_range(k_range: str) -> list[int]:
    """'start:end:step' (or 'start:end', step 1), an explicit comma list ('5,7,11,...') or a single k."""
    bad = SystemExit(f"-k: cannot read {k_range!r}; give start:end:step (5:151:1), start:end, or a comma list of "
                     "positive integers (21,31,51)")
    try:
        if ":" in k_range and "," not in k_range:
            parts = [int(x) for x in k_range.split(":")]
            if len(parts) == 2:
                parts.append(1)
            a, b, c = parts
            ks = list(range(a, b + 1, c)) if c > 0 else []
        else:
            ks = sorted({int(x) for x in k_range.split(",") if x.strip()})
    except ValueError:
        raise bad from None
    if not ks or min(ks) < 1:
        raise bad
    return ks


def normalise_k(k_range: str) -> str:
    """The same k values in a form Kplex reads: start:end:step when they are evenly spaced, else a comma list."""
    ks = parse_k_range(k_range)
    step = ks[1] - ks[0] if len(ks) > 1 else 1
    if all(b - a == step for a, b in zip(ks, ks[1:])):
        return f"{ks[0]}:{ks[-1]}:{step}"
    return ",".join(map(str, ks))


# Where the conda package installs Kplex: outside bin/, because on a case-insensitive file system (macOS) the
# Kplex binary and the kplex command would be the same file.
CONDA_KPLEX = Path(sys.prefix) / "libexec" / "kplexity" / "Kplex"


def _compiled(path) -> bool:
    """True for a compiled executable; False for a script, such as the kplex entry point that a case-insensitive
    file system returns when PATH is searched for Kplex."""
    try:
        with open(path, "rb") as f:
            return f.read(2) != b"#!"
    except OSError:
        return False


def find_counter(tool: str, kplex_bin: str | None, kmc_bin: str | None,
                 tuna_bin: str | None = None) -> tuple[str, str]:
    """Resolve which counter to use. Returns (tool, binary_path). Tuna is used only when asked for (--tool tuna)."""
    def _resolve_kplex():
        for cand in (kplex_bin, os.environ.get("KPLEX_BIN")):
            if cand and Path(cand).exists():
                return str(Path(cand).resolve())
        for cand in (CONDA_KPLEX, shutil.which("Kplex")):
            if cand and Path(cand).exists() and _compiled(cand):
                return str(Path(cand).resolve())
        return None

    def _resolve_kmc():
        for cand in (kmc_bin, os.environ.get("KMC_BIN"), shutil.which("kmc")):
            if cand and (Path(cand).exists() or shutil.which(str(cand))):
                return str(cand)
        return None

    if tool == "tuna":
        for cand in (tuna_bin, os.environ.get("TUNA_BIN"), shutil.which("tuna")):
            if cand and (Path(cand).exists() or shutil.which(str(cand))):
                return "tuna", str(cand)
        raise SystemExit("tuna not found. Build it with every k of the ladder (tools/build_tuna.sh in the kplexity "
                         "repository) and pass --tuna /path/to/tuna or set TUNA_BIN.")
    if tool in ("auto", "fastk"):
        kp = _resolve_kplex()
        if kp:
            return "fastk", kp
        if tool == "fastk":
            raise SystemExit("Kplex not found. Install kplexity with `conda install -c bioconda kplexity`, "
                             "or pass --kplex /path/to/FASTK/Kplex or set KPLEX_BIN.")
    if tool in ("auto", "kmc"):
        km = _resolve_kmc()
        if km:
            return "kmc", km
        if tool == "kmc":
            raise SystemExit("kmc not found. Pass --kmc /path/to/kmc or `conda install -c bioconda kmc`.")
    raise SystemExit(
        "No k-mer counter found. Install kplexity with `conda install -c bioconda kplexity` (brings Kplex and "
        "FastK), or build the bundled FASTK and pass --kplex .../Kplex or set KPLEX_BIN, "
        "or install KMC (`conda install -c bioconda kmc`)."
    )


FASTK_TOOLS = ("FastK", "Histex", "Fastrm")   # what Kplex calls for every k


def missing_fastk_tools(kplex_bin: str) -> list[str]:
    """FastK programs Kplex needs that are neither next to it, in this environment's bin, nor on PATH."""
    dirs = (Path(kplex_bin).resolve().parent, Path(sys.prefix) / "bin")
    return [t for t in FASTK_TOOLS if not any((d / t).exists() for d in dirs) and shutil.which(t) is None]


def prepare_fasta(fasta: Path, workdir: Path) -> Path:
    """Decompress .gz and give FASTK a friendly extension (.fna is sometimes rejected)."""
    if fasta.suffix == ".gz":
        out = workdir / (fasta.stem if Path(fasta.stem).suffix else fasta.stem + ".fasta")
        with gzip.open(fasta, "rt") as fin, open(out, "wt") as fout:
            shutil.copyfileobj(fin, fout)
        fasta = out
    if fasta.suffix in {".fa", ".fasta"}:
        return fasta
    link = workdir / "genome.fasta"
    if link.exists():
        link.unlink()
    try:
        os.symlink(fasta.resolve(), link)
    except OSError:
        shutil.copyfile(fasta, link)
    return link


def filter_chromosomes(fasta: Path, out_fasta: Path, regex: str) -> dict:
    rx = re.compile(regex)
    stats = dict(contigs_all=0, contigs_chr=0, bases_all=0, bases_chr=0)
    with open(fasta, "rt", errors="ignore") as fin, open(out_fasta, "wt") as fout:
        keep = False
        for line in fin:
            if line.startswith(">"):
                stats["contigs_all"] += 1
                keep = bool(rx.search(line))
                if keep:
                    stats["contigs_chr"] += 1
                    fout.write(line)
                continue
            seq = line.strip()
            stats["bases_all"] += len(seq)
            if keep:
                stats["bases_chr"] += len(seq)
                fout.write(line)
    if stats["contigs_chr"] == 0:
        raise SystemExit(f"--chromosomes-only: no sequences matched /{regex}/")
    return stats


_ACGT_RUN = re.compile(rb"[ACGTacgt]+")


def fasta_lengths(fasta: Path) -> list[int]:
    """Lengths of maximal ACGT runs. FastK breaks sequences at every non-ACGT character, so the
    theoretical T(k) is summed over these runs (N gaps contribute no k-mers)."""
    lengths: list[int] = []
    seq: list[bytes] = []
    with open(fasta, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                if seq:
                    lengths.extend(len(m) for m in _ACGT_RUN.findall(b"".join(seq)))
                seq = []
            else:
                seq.append(line.rstrip(b"\r\n"))
    if seq:
        lengths.extend(len(m) for m in _ACGT_RUN.findall(b"".join(seq)))
    return lengths


def theoretical_totals(lengths: list[int], k_values: list[int]) -> dict[int, int]:
    return {k: sum((L - k + 1) for L in lengths if L >= k) for k in k_values}


def add_theoretical(curve_csv: Path, out_csv: Path, t_theory: dict[int, int]) -> None:
    df = pd.read_csv(curve_csv)
    df["k"] = pd.to_numeric(df["k"], errors="coerce").astype("Int64")
    df["total_kmers_theoretical"] = df["k"].map(t_theory)
    # Kplex writes the FastK histogram sum (saturates at count 32767) as total_kmers_observed
    obs_col = "total_kmers_observed" if "total_kmers_observed" in df.columns else "total_kmers"
    df["total_kmers_observed"] = pd.to_numeric(df[obs_col], errors="coerce")
    unique = pd.to_numeric(df["unique_kmers"], errors="coerce")   # ERROR_* rows -> NaN
    df["fraction_unique_theoretical"] = unique / df["total_kmers_theoretical"]
    df["truncation_fraction"] = 1.0 - (df["total_kmers_observed"] / df["total_kmers_theoretical"])
    df["truncation_delta"] = df["total_kmers_theoretical"] - df["total_kmers_observed"]
    df.to_csv(out_csv, index=False)


# ----------------------------------------------------------------------------- counters
def _run_fastk(fasta: Path, kplex_bin: str, k_range: str, h_range: str,
               threads: int, out_csv: Path, workdir: Path, verbose: bool) -> None:
    missing = missing_fastk_tools(kplex_bin)
    if missing:
        raise SystemExit(f"Kplex needs {', '.join(missing)} (from FASTK) next to it or on PATH; "
                         "`conda install -c bioconda kplexity` installs them.")
    env = os.environ.copy()
    env["PATH"] = os.pathsep.join([str(Path(kplex_bin).resolve().parent), str(Path(sys.prefix) / "bin"),
                                   env.get("PATH", "")])
    cmd = [kplex_bin, "-i", str(fasta), "-k", k_range, "-h", h_range,
           "-T", str(threads), "-o", str(workdir / "kplex_tmp"), "-c", str(out_csv)]
    if verbose:
        print("  [fastk]", " ".join(cmd))
    subprocess.check_call(cmd, env=env)
    if not out_csv.exists() or out_csv.stat().st_size == 0:
        raise RuntimeError("Kplex produced no output")


def _run_kmc(fasta: Path, kmc_bin: str, k_range: str, threads: int,
             out_csv: Path, workdir: Path, verbose: bool) -> None:
    rows = []
    for k in parse_k_range(k_range):
        db = workdir / f"kmc_k{k}"
        tmp = workdir / f"kmc_tmp_k{k}"
        tmp.mkdir(parents=True, exist_ok=True)
        # kmc prints its counts at the end of the run ("Stats:"); with -ci1 every distinct canonical k-mer is counted
        run = subprocess.run([kmc_bin, f"-k{k}", f"-t{threads}", "-ci1", "-cs1000000000",
                              "-fm", str(fasta), str(db), str(tmp)], check=True, capture_output=True, text=True)
        total = unique = None
        for line in run.stdout.splitlines():
            if "No. of unique counted k-mers" in line:
                unique = int(line.split(":")[1].strip())
            elif "Total no. of k-mers" in line:
                total = int(line.split(":")[1].strip())
        if unique is None or total is None:
            raise RuntimeError(f"could not read the k-mer counts from the kmc output at k = {k}:\n{run.stdout[-600:]}")
        rows.append(dict(k=k, unique_kmers=unique, total_kmers=total,
                         fraction_unique=(unique / total if total else 0.0)))
        for f in db.parent.glob(f"{db.name}*"):
            f.unlink()
        shutil.rmtree(tmp, ignore_errors=True)
        if verbose:
            print(f"  [kmc k={k}] unique={unique} total={total}")
    pd.DataFrame(rows).to_csv(out_csv, index=False)


TUNA_BUILD_HINT = ("Tuna compiles each k in: the stock build (and the Bioconda package tuna-kmer) counts only odd k "
                   "from 11 to 63 and k = 127. Build one with every k of the ladder with tools/build_tuna.sh "
                   "(kplexity repository), or use --tool fastk.")


def _run_tuna(fasta: Path, tuna_bin: str, k_range: str, threads: int,
              out_csv: Path, workdir: Path, verbose: bool) -> None:
    """Tuna (Levallois et al. 2026), one k at a time with every thread; count-only mode (-co) prints the totals.
    Canonical k-mers; N and other non-ACGT bases end a sequence, so total_kmers is the exact number of positions."""
    rows = []
    for k in parse_k_range(k_range):
        tmp = workdir / f"tuna_k{k}"
        tmp.mkdir(parents=True, exist_ok=True)
        run = subprocess.run([tuna_bin, "-k", str(k), "-t", str(threads), "-co", "-hp", "-w", str(tmp),
                              str(fasta), os.devnull], capture_output=True, text=True)
        log = run.stdout + run.stderr
        if run.returncode != 0:
            if "not in this build" in log or "compiled for" in log or "Recompile" in log:
                raise SystemExit(f"tuna cannot count k = {k}: {TUNA_BUILD_HINT}")
            raise RuntimeError(f"tuna failed at k = {k} (exit {run.returncode}):\n{log[-600:]}")
        got = dict(re.findall(r"^(total_kmers|unique_kmers):\s*(\d+)", log, flags=re.M))
        if len(got) != 2:
            raise RuntimeError(f"could not read the k-mer counts from the tuna output at k = {k}:\n{log[-600:]}")
        total, unique = int(got["total_kmers"]), int(got["unique_kmers"])
        rows.append(dict(k=k, unique_kmers=unique, total_kmers=total,
                         fraction_unique=(unique / total if total else 0.0)))
        shutil.rmtree(tmp, ignore_errors=True)
        if verbose:
            print(f"  [tuna k={k}] unique={unique} total={total}")
    pd.DataFrame(rows).to_csv(out_csv, index=False)


# ----------------------------------------------------------------------------- public API
def compute_curve(fasta: str, out_prefix: str, k_range: str = "5:151:1",
                  tool: str = "auto", kplex_bin: str | None = None, kmc_bin: str | None = None,
                  tuna_bin: str | None = None,
                  threads: int = 4, h_range: str = "1:10000000",
                  chromosomes_only: bool = False, chrom_regex: str = DEFAULT_CHROM_REGEX,
                  theoretical: bool = True, verbose: bool = False, sketch: int | None = None) -> dict:
    """Run k-plexity on one FASTA. Returns paths of the outputs produced.
    sketch: count only this many k values (size-anchored schedule, kplex.sketch) instead of k_range."""
    fasta = Path(fasta)
    if not fasta.exists():
        raise SystemExit(f"FASTA not found: {fasta}")
    k_range = normalise_k(k_range)
    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    tool, binpath = find_counter(tool, kplex_bin, kmc_bin, tuna_bin)

    with tempfile.TemporaryDirectory(prefix="kplex_") as td:
        workdir = Path(td)
        seq = prepare_fasta(fasta, workdir)
        if chromosomes_only:
            filt = workdir / "chromosomes.fasta"
            stats = filter_chromosomes(seq, filt, chrom_regex)
            seq = filt
            if verbose:
                print(f"  [chr] kept {stats['contigs_chr']}/{stats['contigs_all']} sequences, "
                      f"{stats['bases_chr']/1e6:.1f} Mb")
        lengths = None
        if sketch:
            from .sketch import size_anchored
            lengths = fasta_lengths(seq)
            ks = parse_k_range(k_range)
            k_list = size_anchored(sum(lengths), sketch, kmin=min(ks), kmax=max(ks))
            k_range = ",".join(map(str, k_list))
            if verbose:
                print(f"  [sketch] {len(k_list)} k values for {sum(lengths) / 1e6:.1f} Mb: {k_range}")
        curve_csv = Path(f"{out_prefix}.kplex.csv")
        if tool == "fastk":
            _run_fastk(seq, binpath, k_range, h_range, threads, curve_csv, workdir, verbose)
        elif tool == "tuna":
            _run_tuna(seq, binpath, k_range, threads, curve_csv, workdir, verbose)
        else:
            _run_kmc(seq, binpath, k_range, threads, curve_csv, workdir, verbose)

        out = {"tool": tool, "curve": str(curve_csv), "k": k_range}
        if theoretical:
            k_values = parse_k_range(k_range)
            t_theory = theoretical_totals(lengths if lengths is not None else fasta_lengths(seq), k_values)
            theo_csv = Path(f"{out_prefix}.theoretical.csv")
            add_theoretical(curve_csv, theo_csv, t_theory)
            out["theoretical"] = str(theo_csv)
    return out
