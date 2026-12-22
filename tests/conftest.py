"""Pytest configuration for pyLocusZoom tests."""

import os

from hypothesis import Verbosity, settings

# Hypothesis profiles for different environments
# CI: more examples for thorough testing
settings.register_profile("ci", max_examples=100, deadline=None)
# Dev: fewer examples for faster feedback
settings.register_profile("dev", max_examples=20, deadline=None)
# Debug: verbose output for troubleshooting
settings.register_profile(
    "debug", max_examples=10, verbosity=Verbosity.verbose, deadline=None
)

settings.load_profile(os.getenv("HYPOTHESIS_PROFILE", "dev"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pytest  # noqa: E402


def _figure_types() -> dict[str, type]:
    """Map each built-in backend to the figure type its plotters return."""
    import bokeh.models
    import matplotlib.figure
    import plotly.graph_objects

    return {
        "matplotlib": matplotlib.figure.Figure,
        "plotly": plotly.graph_objects.Figure,
        "bokeh": bokeh.models.LayoutDOM,
    }


FIGURE_TYPES = _figure_types()


def write_canine_map_set(path, content: str, *, complete: bool = True) -> None:
    """Write one recombination map per canine autosome, or all but the last."""
    path.mkdir(parents=True, exist_ok=True)
    stop = 39 if complete else 38
    for chrom in range(1, stop):
        (path / f"chr{chrom}_recomb.tsv").write_text(content)


@pytest.fixture(autouse=True)
def clear_cache_dir_override(monkeypatch):
    """Clear host PYLOCUSZOOM_CACHE_DIR so tests control cache resolution explicitly."""
    monkeypatch.delenv("PYLOCUSZOOM_CACHE_DIR", raising=False)


@pytest.fixture
def cache_home(tmp_path, monkeypatch):
    """Point the platform cache at this test's directory and return its root.

    Maps land in ``recombination_maps`` and chains in ``liftover`` under the
    returned directory, as they would under the user's cache.
    """
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    return tmp_path / "cache" / "pylocuszoom"


# chr1 [0, 1000) -> chr1 [100, 1100); chr1 [1000, 2000) -> chr5 [0, 1000).
# 1-based chr1:1000 is 0-based 999, the last base of the first block.
SPLIT_CHAIN = (
    "chain 1000 chr1 5000 + 0 1000 chr1 5000 + 100 1100 1\n1000\n\n"
    "chain 1000 chr1 5000 + 1000 2000 chr5 5000 + 0 1000 2\n1000\n\n"
)


@pytest.fixture
def serve_chain(monkeypatch):
    """Fake the liftover chain download, the one place its patch target is named.

    Call the fixture with one body per expected download: bytes are written
    to the destination, an exception is raised, and a callable is given the
    destination and returns the bytes. A download beyond the bodies given
    fails the test. Returns the list of URLs requested so far.
    """

    def serve(*bodies):
        remaining, urls = list(bodies), []

        def download(url, dest, desc=None, sha256=None):
            urls.append(url)
            body = remaining.pop(0)
            if isinstance(body, BaseException):
                raise body
            dest.write_bytes(body(dest) if callable(body) else body)

        monkeypatch.setattr("pylocuszoom._liftover.stream_file", download)
        return urls

    return serve


@pytest.fixture(autouse=True)
def close_matplotlib_figures():
    """Close every pyplot figure a test leaves open.

    Plotters build figures through ``plt.subplots``, which pyplot retains until
    something closes them. Without this the suite warns past 20 open figures and
    each xdist worker holds every figure it ever drew.
    """
    yield

    import matplotlib.pyplot as plt

    plt.close("all")


@pytest.fixture(autouse=True)
def block_network(request, monkeypatch):
    """Refuse outbound connections in every test not marked ``integration``.

    A test that downloads passes only because the plotter degrades to a
    warning, so it reads whatever the machine's cache holds instead of what
    the test set up. RuntimeError is not an OSError, so no retry loop or
    download wrapper turns the refusal back into a skipped-layer warning.
    Local (AF_UNIX) sockets stay open.
    """
    if request.node.get_closest_marker("integration"):
        return
    import socket

    real_connect, real_connect_ex = socket.socket.connect, socket.socket.connect_ex

    def refuse(connect):
        def guarded(sock, address):
            if sock.family == getattr(socket, "AF_UNIX", None):
                return connect(sock, address)
            raise RuntimeError(
                f"{request.node.nodeid} tried to connect to {address!r}; mock the "
                "transport or mark the test integration"
            )

        return guarded

    real_getaddrinfo = socket.getaddrinfo

    def resolve_local_only(host, *args, **kwargs):
        if host in (None, "localhost", "127.0.0.1", "::1"):
            return real_getaddrinfo(host, *args, **kwargs)
        raise RuntimeError(
            f"{request.node.nodeid} tried to resolve {host!r}; mock the transport "
            "or mark the test integration"
        )

    monkeypatch.setattr(socket.socket, "connect", refuse(real_connect))
    monkeypatch.setattr(socket.socket, "connect_ex", refuse(real_connect_ex))
    monkeypatch.setattr(socket, "getaddrinfo", resolve_local_only)


@pytest.fixture
def plink_assoc_file(tmp_path):
    """Three-SNP PLINK .assoc file on disk."""
    content = """CHR SNP BP A1 TEST NMISS BETA STAT P
1 rs123 1000000 A ADD 1000 0.5 2.5 0.01
1 rs456 1001000 G ADD 1000 0.3 1.5 0.1
1 rs789 1002000 T ADD 1000 -0.2 -1.0 1e-8
"""
    filepath = tmp_path / "test.assoc"
    filepath.write_text(content)
    return filepath


@pytest.fixture
def regenie_file(tmp_path):
    """Three-SNP REGENIE file on disk, p-values as LOG10P."""
    content = """CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ LOG10P EXTRA
1 1000000 rs123 A G 0.3 1000 ADD 0.5 0.2 6.25 2.0 NA
1 1001000 rs456 C T 0.2 1000 ADD 0.3 0.15 4.0 1.5 NA
1 1002000 rs789 G A 0.4 1000 ADD -0.2 0.1 4.0 8.0 NA
"""
    filepath = tmp_path / "test.regenie"
    filepath.write_text(content)
    return filepath


@pytest.fixture
def susie_file(tmp_path):
    """Four-variant SuSiE results file on disk, two credible sets."""
    content = """pos\tpip\tcs\tsnp
1000000\t0.85\t1\trs123
1001000\t0.12\t1\trs456
1002000\t0.02\t0\trs789
1003000\t0.45\t2\trs101
"""
    filepath = tmp_path / "susie.tsv"
    filepath.write_text(content)
    return filepath


@pytest.fixture
def bed_file(tmp_path):
    """Three-gene BED file on disk."""
    content = """chr1\t1000000\t1020000\tGENE1
chr1\t1050000\t1080000\tGENE2
chr1\t1100000\t1150000\tGENE3
"""
    filepath = tmp_path / "genes.bed"
    filepath.write_text(content)
    return filepath


@pytest.fixture
def sample_genes_df():
    """Sample gene annotations DataFrame for testing."""
    return pd.DataFrame(
        {
            "gene_name": ["GENE_A", "GENE_B", "GENE_C"],
            "chr": [1, 1, 1],
            "start": [1100000, 1400000, 1700000],
            "end": [1150000, 1500000, 1800000],
            "strand": ["+", "-", "+"],
        }
    )


@pytest.fixture
def sample_recomb_df():
    """Sample recombination rate DataFrame for testing."""
    return pd.DataFrame(
        {
            "pos": [1000000, 1200000, 1400000, 1600000, 1800000, 2000000],
            "rate": [0.5, 1.2, 2.5, 1.8, 0.8, 0.3],
        }
    )


@pytest.fixture
def regional_gwas_df():
    """100-SNP single-chromosome region in the rs/chr/pos/p_value schema."""
    rng = np.random.default_rng(42)
    n_snps = 100
    positions = np.sort(rng.integers(1000000, 2000000, n_snps))

    return pd.DataFrame(
        {
            "rs": [f"rs{i}" for i in range(n_snps)],
            "chr": [1] * n_snps,
            "pos": positions,
            "p_value": rng.uniform(1e-10, 1, n_snps),
        }
    )


@pytest.fixture
def tiny_regional_gwas_df():
    """Three-SNP region on chromosome 1 in the rs/chr/pos/p_value schema."""
    return pd.DataFrame(
        {
            "rs": ["rs1", "rs2", "rs3"],
            "chr": [1, 1, 1],
            "pos": [1100000, 1500000, 1900000],
            "p_value": [1e-8, 1e-5, 1e-3],
        }
    )


@pytest.fixture
def sample_eqtl_df():
    """eQTL associations on chromosome 1 with signed effects for one gene."""
    return pd.DataFrame(
        {
            "chr": [1, 1, 1, 1],
            "pos": [1200000, 1400000, 1600000, 1800000],
            "p_value": [1e-8, 1e-6, 1e-4, 1e-5],
            "effect_size": [0.5, -0.3, 0.8, -0.2],
            "gene": ["GENE_A", "GENE_A", "GENE_A", "GENE_A"],
        }
    )


@pytest.fixture
def sample_finemapping_df():
    """Chromosome 1 PIPs spanning two credible sets plus non-CS variants."""
    return pd.DataFrame(
        {
            "chr": [1, 1, 1, 1, 1],
            "pos": [1200000, 1300000, 1400000, 1500000, 1600000],
            "pip": [0.85, 0.10, 0.03, 0.45, 0.30],
            "cs": [1, 1, 0, 2, 2],
        }
    )


@pytest.fixture
def small_regional_gwas_df():
    """Five-SNP region on chromosome 1 in the rs/chr/pos/p_value schema."""
    return pd.DataFrame(
        {
            "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
            "chr": [1, 1, 1, 1, 1],
            "pos": [1100000, 1300000, 1500000, 1700000, 1900000],
            "p_value": [1e-8, 1e-6, 1e-5, 1e-4, 0.01],
        }
    )


@pytest.fixture
def manhattan_gwas_df():
    """Multi-chromosome GWAS in the chr/pos/p_value schema."""
    rng = np.random.default_rng(42)
    return pd.DataFrame(
        {
            "chr": np.repeat([1, 2, 3], [40, 30, 30]),
            "pos": np.concatenate(
                [
                    np.sort(rng.integers(int(1e6), int(1e8), 40)),
                    np.sort(rng.integers(int(1e6), int(1e8), 30)),
                    np.sort(rng.integers(int(1e6), int(1e8), 30)),
                ]
            ),
            "p_value": rng.uniform(1e-10, 1, 100),
        }
    )


@pytest.fixture
def regional_plotter():
    """LocusZoomPlotter with logging left at the caller's level."""
    from pylocuszoom import LocusZoomPlotter

    return LocusZoomPlotter(species=None)


@pytest.fixture
def canine_plotter(tmp_path):
    """LocusZoomPlotter on the canine default build, with local recombination maps.

    The maps live in a caller directory, so the overlay never reads the
    machine's cache or downloads the published set.
    """
    from pylocuszoom import LocusZoomPlotter

    maps = tmp_path / "recombination_maps"
    maps.mkdir()
    for chrom in range(1, 39):
        (maps / f"chr{chrom}_recomb.tsv").write_text(
            f"chr\tpos\trate\tcM\n{chrom}\t1\t0.5\t0.0\n"
            f"{chrom}\t1500000\t1.0\t1.0\n{chrom}\t100000000\t0.5\t50.0\n"
        )
    return LocusZoomPlotter(species="canine", recomb_data_dir=str(maps))


@pytest.fixture
def manhattan_plotter():
    """ManhattanPlotter on the human genome build."""
    from pylocuszoom import ManhattanPlotter

    return ManhattanPlotter(species="human")


@pytest.fixture
def labelled_gwas_df():
    """Five SNPs with neglog10p precomputed, the shape labels.py consumes."""
    return pd.DataFrame(
        {
            "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
            "pos": [1100000, 1200000, 1300000, 1400000, 1500000],
            "neglog10p": [8, 5, 3, 6, 9],
        }
    )


@pytest.fixture
def manhattan_rs_gwas_df():
    """Fifty single-chromosome variants in the rs/chr/pos/p_value schema."""
    rng = np.random.default_rng(42)
    n_snps = 50
    positions = np.sort(rng.integers(1_000_000, 2_000_000, n_snps))
    return pd.DataFrame(
        {
            "rs": [f"rs{i}" for i in range(n_snps)],
            "chr": [1] * n_snps,
            "pos": positions,
            "p_value": rng.uniform(1e-10, 1, n_snps),
        }
    )


@pytest.fixture
def phewas_with_effects_df():
    """PheWAS associations carrying signed effect sizes."""
    return pd.DataFrame(
        {
            "phenotype": ["Type 2 Diabetes", "BMI", "Height", "Blood Pressure"],
            "category": ["Metabolic", "Metabolic", "Anthropometric", "Cardiovascular"],
            "p": [1e-8, 1e-4, 0.05, 1e-6],
            "effect": [0.3, -0.2, 0.1, 0.25],
        }
    )


@pytest.fixture
def sample_forest_df():
    """Per-study effects with confidence intervals, plus a meta-analysis row."""
    return pd.DataFrame(
        {
            "study": ["Study A", "Study B", "Study C", "Meta-analysis"],
            "effect": [0.25, 0.30, 0.20, 0.24],
            "ci_lower": [0.10, 0.15, 0.05, 0.18],
            "ci_upper": [0.40, 0.45, 0.35, 0.30],
        }
    )


@pytest.fixture
def stats_plotter():
    """StatsPlotter with default settings."""
    from pylocuszoom import StatsPlotter

    return StatsPlotter()


@pytest.fixture
def coloc_gwas_df():
    """Create sample GWAS data with 5 SNPs."""
    return pd.DataFrame(
        {
            "pos": [1000, 2000, 3000, 4000, 5000],
            "p_gwas": [1e-8, 1e-6, 1e-4, 0.01, 0.1],
            "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
        }
    )


@pytest.fixture
def eqtl_data():
    """Create sample eQTL data with 5 overlapping SNPs."""
    return pd.DataFrame(
        {
            "pos": [1000, 2000, 3000, 4000, 5000],
            "p_eqtl": [1e-7, 1e-5, 1e-3, 0.02, 0.15],
            "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
        }
    )


@pytest.fixture
def fake_plink(tmp_path):
    """Drive LD tests through the real PLINK boundary: subprocess plus its files.

    Returns the bfile prefix and a context-manager factory. Patching
    ``subprocess.run`` rather than ``calculate_ld`` keeps command construction,
    output parsing and the R2 merge inside the test, so a change to any of them
    fails here instead of passing against a mock.
    """
    import pathlib
    import subprocess
    from unittest.mock import patch

    bfile = tmp_path / "genotypes"
    for suffix in (".bed", ".bim", ".fam"):
        bfile.with_suffix(suffix).write_bytes(b"")

    def plink_writes(ld_body, returncode=0, stderr="", *, snplist=None):
        """Allow an LD response per lead and a snplist derived from the extract."""

        def fake_run(cmd, **kwargs):
            out_prefix = cmd[cmd.index("--out") + 1]
            if ld_body is not None:
                body = ld_body
                if isinstance(body, dict):
                    body = body[cmd[cmd.index("--ld-snp") + 1]]
                pathlib.Path(f"{out_prefix}.ld").write_text(body)
            if snplist is not None:
                ids = snplist
                if callable(snplist):
                    ids = snplist(pathlib.Path(cmd[cmd.index("--extract") + 1]))
                pathlib.Path(f"{out_prefix}.snplist").write_text(ids)
            return subprocess.CompletedProcess(cmd, returncode, "", stderr)

        return patch("subprocess.run", side_effect=fake_run)

    return str(bfile), plink_writes


@pytest.fixture
def warning_records():
    """Collect pylocuszoom WARNING log records; loguru does not feed caplog.

    pyLocusZoom's records are disabled until enable_logging(), so the fixture
    enables them for the test and disables them again, which is the default.
    """
    from loguru import logger

    records: list[str] = []
    handler_id = logger.add(
        records.append, level="WARNING", format="{message}", filter="pylocuszoom"
    )
    logger.enable("pylocuszoom")
    try:
        yield records
    finally:
        logger.disable("pylocuszoom")
        logger.remove(handler_id)
