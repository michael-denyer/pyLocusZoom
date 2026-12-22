"""Registered liftover chains: download, checksum, parsing and cache."""

import gzip
import hashlib

import pytest

from pylocuszoom._liftover import chain_lifter
from pylocuszoom.exceptions import (
    DataDownloadError,
    OptionalDependencyMissing,
    ValidationError,
)
from pylocuszoom.genome_build import GENOME_BUILDS, GenomeBuild
from tests.conftest import SPLIT_CHAIN

SPLIT_CHAIN_GZ = gzip.compress(SPLIT_CHAIN.encode())


class TestChainLifter:
    """Registered chains download once into the cache, and only if they parse."""

    CANFAM3, CANFAM4 = GENOME_BUILDS["canfam3"], GENOME_BUILDS["canfam4"]

    def test_downloads_a_missing_chain_into_the_cache(self, cache_home, serve_chain):
        downloads = serve_chain(SPLIT_CHAIN_GZ)

        lifter = chain_lifter(self.CANFAM3, self.CANFAM4)

        assert downloads == [self.CANFAM3.chain_url(self.CANFAM4)]
        assert (cache_home / "liftover" / "canFam3ToCanFam4.over.chain.gz").exists()
        assert lifter.convert_coordinate("chr1", 999)[0][:2] == ("chr1", 1099)

    def test_reuses_a_cached_chain(self, cache_home, serve_chain):
        downloads = serve_chain()
        url = "https://example.org/chains/pinToTarget.over.chain.gz"
        source = GenomeBuild(
            key="pin",
            species="x",
            assembly_name="Pin",
            liftover_chains=(("tgt", url),),
            liftover_chain_sha256=(
                ("tgt", hashlib.sha256(SPLIT_CHAIN_GZ).hexdigest()),
            ),
        )
        target = GenomeBuild(key="tgt", species="x", assembly_name="Tgt")
        (cache_home / "liftover").mkdir(parents=True)
        (cache_home / "liftover" / "pinToTarget.over.chain.gz").write_bytes(
            SPLIT_CHAIN_GZ
        )

        lifter = chain_lifter(source, target)

        assert downloads == []
        assert lifter.convert_coordinate("chr1", 999)[0][:2] == ("chr1", 1099)

    def test_cached_chain_with_mismatched_sha256_is_refetched_and_replaced(
        self, cache_home, serve_chain
    ):
        """A parseable stale cached chain with wrong SHA-256 is not trusted."""
        stale_chain = gzip.compress(
            b"chain 1000 chr1 5000 + 0 1000 chr1 5000 + 500 1500 1\n1000\n\n"
        )
        url = "https://example.org/chains/staleToTarget.over.chain.gz"
        source = GenomeBuild(
            key="stale",
            species="x",
            assembly_name="Stale",
            liftover_chains=(("tgt", url),),
            liftover_chain_sha256=(
                ("tgt", hashlib.sha256(SPLIT_CHAIN_GZ).hexdigest()),
            ),
        )
        target = GenomeBuild(key="tgt", species="x", assembly_name="Tgt")
        cached_path = cache_home / "liftover" / "staleToTarget.over.chain.gz"
        cached_path.parent.mkdir(parents=True)
        cached_path.write_bytes(stale_chain)
        downloads = serve_chain(SPLIT_CHAIN_GZ)

        lifter = chain_lifter(source, target)

        assert downloads == [url]
        assert lifter.convert_coordinate("chr1", 999)[0][:2] == ("chr1", 1099)
        assert cached_path.read_bytes() == SPLIT_CHAIN_GZ

    def test_cached_chain_sha256_is_checked_before_parsing(
        self, cache_home, monkeypatch
    ):
        """Stale cached bytes fail SHA-256 before pyliftover parses them."""
        from unittest.mock import MagicMock

        import pyliftover

        url = "https://example.org/chains/badHash.over.chain.gz"
        source = GenomeBuild(
            key="badhash",
            species="x",
            assembly_name="BadHash",
            liftover_chains=(("tgt", url),),
            liftover_chain_sha256=(("tgt", "0" * 64),),
        )
        target = GenomeBuild(key="tgt", species="x", assembly_name="Tgt")
        cached_path = cache_home / "liftover" / "badHash.over.chain.gz"
        cached_path.parent.mkdir(parents=True)
        cached_path.write_bytes(SPLIT_CHAIN_GZ)

        parsed = []
        real_liftover = pyliftover.LiftOver

        def spy_liftover(stream):
            parsed.append(stream)
            return real_liftover(stream)

        monkeypatch.setattr(pyliftover, "LiftOver", spy_liftover)
        response = MagicMock()
        response.headers = {"content-length": str(len(SPLIT_CHAIN_GZ))}
        response.iter_content.return_value = iter([SPLIT_CHAIN_GZ])
        monkeypatch.setattr("pylocuszoom._http.requests.get", lambda *a, **k: response)

        with pytest.raises(DataDownloadError, match="SHA-256 mismatch"):
            chain_lifter(source, target)

        assert parsed == []

    def test_each_registered_chain_downloads_its_own_url(self, cache_home, serve_chain):
        downloads = serve_chain(SPLIT_CHAIN.encode())
        url = "https://example.org/chains/fooToBar.over.chain"
        source = GenomeBuild(
            key="foo", species="x", assembly_name="Foo", liftover_chains=(("bar", url),)
        )
        target = GenomeBuild(key="bar", species="x", assembly_name="Bar")

        lifter = chain_lifter(source, target)

        assert downloads == [url]
        assert lifter.convert_coordinate("chr1", 999)[0][:2] == ("chr1", 1099)

    def test_an_unregistered_pair_is_a_validation_error(self, cache_home, serve_chain):
        downloads = serve_chain()

        with pytest.raises(ValidationError, match="No liftover chain"):
            chain_lifter(self.CANFAM4, self.CANFAM3)
        assert downloads == []

    def test_an_unreadable_download_is_reported_and_not_cached(
        self, cache_home, serve_chain
    ):
        serve_chain(b"<html>502</html>")

        with pytest.raises(DataDownloadError, match="unreadable") as raised:
            chain_lifter(self.CANFAM3, self.CANFAM4)
        assert not (cache_home / "liftover" / "canFam3ToCanFam4.over.chain.gz").exists()
        # The staged file is gone by now, so the message names the URL once.
        message = str(raised.value)
        assert self.CANFAM3.chain_url(self.CANFAM4) in message
        assert ".part" not in message
        assert message.count("is unreadable") == 1

    def test_a_chain_download_is_staged_once(self, cache_home, serve_chain):
        """The download is written straight into the sibling that gets parsed."""
        written = []

        def stream(partial):
            written.append(sorted(p.name for p in partial.parent.iterdir()))
            return SPLIT_CHAIN_GZ

        serve_chain(stream)

        chain_lifter(self.CANFAM3, self.CANFAM4)

        assert len(written) == 1 and len(written[0]) == 1
        assert [p.name for p in (cache_home / "liftover").iterdir()] == [
            "canFam3ToCanFam4.over.chain.gz"
        ]

    CORRUPT = b"<html>captive portal</html>"

    @pytest.fixture
    def chain_path(self, cache_home):
        return cache_home / "liftover" / "canFam3ToCanFam4.over.chain.gz"

    def test_a_corrupt_download_leaves_another_process_chain_in_place(
        self, chain_path, serve_chain, monkeypatch
    ):
        """Another process publishes a good chain when this one fails to load."""
        from pylocuszoom import _liftover

        good = SPLIT_CHAIN_GZ
        chain_path.parent.mkdir(parents=True)
        chain_path.write_bytes(self.CORRUPT)
        serve_chain(self.CORRUPT)
        real_load = _liftover.load_chain

        def load(path, *, sha256=None):
            try:
                return real_load(path, sha256=sha256)
            except ValidationError:
                chain_path.write_bytes(good)
                raise

        monkeypatch.setattr(_liftover, "load_chain", load)

        with pytest.raises(DataDownloadError, match="unreadable"):
            chain_lifter(self.CANFAM3, self.CANFAM4)
        assert chain_path.read_bytes() == good

    def test_a_corrupt_download_is_never_cached_while_downloads_keep_failing(
        self, chain_path, serve_chain
    ):
        serve_chain(self.CORRUPT, DataDownloadError("network down"))

        for _ in range(2):
            with pytest.raises(DataDownloadError):
                chain_lifter(self.CANFAM3, self.CANFAM4)
            assert list(chain_path.parent.iterdir()) == []

    def test_a_held_lifter_is_served_after_the_cached_chain_is_removed(
        self, chain_path, serve_chain
    ):
        serve_chain(SPLIT_CHAIN_GZ, DataDownloadError("network down"))
        first = chain_lifter(self.CANFAM3, self.CANFAM4)
        chain_path.unlink()

        assert chain_lifter(self.CANFAM3, self.CANFAM4) is first

    def test_a_corrupt_cached_chain_is_replaced_by_a_good_download(
        self, chain_path, serve_chain
    ):
        good = SPLIT_CHAIN_GZ
        chain_path.parent.mkdir(parents=True)
        chain_path.write_bytes(self.CORRUPT)
        serve_chain(good)

        lifter = chain_lifter(self.CANFAM3, self.CANFAM4)

        assert lifter.convert_coordinate("chr1", 999)[0][:2] == ("chr1", 1099)
        assert chain_path.read_bytes() == good

    def test_a_corrupt_cached_chain_is_kept_when_the_download_is_corrupt(
        self, chain_path, serve_chain
    ):
        """Removing it could remove a good chain another process just published."""
        chain_path.parent.mkdir(parents=True)
        chain_path.write_bytes(self.CORRUPT)
        serve_chain(self.CORRUPT)

        with pytest.raises(DataDownloadError, match="unreadable"):
            chain_lifter(self.CANFAM3, self.CANFAM4)
        assert [p.name for p in chain_path.parent.iterdir()] == [chain_path.name]

    def test_missing_pyliftover_is_a_typed_error(self, tmp_path, monkeypatch):
        from pylocuszoom._liftover import load_chain

        monkeypatch.setitem(__import__("sys").modules, "pyliftover", None)
        path = tmp_path / "split.chain"
        path.write_text(SPLIT_CHAIN)

        with pytest.raises(OptionalDependencyMissing, match="pip install pyliftover"):
            load_chain(path)

    def test_builtin_chain_passes_pinned_sha256_to_stream_file(
        self, cache_home, monkeypatch
    ):
        received: list[str | None] = []

        def fake_stream(url, dest, desc=None, sha256=None):
            received.append(sha256)
            dest.write_bytes(SPLIT_CHAIN_GZ)

        monkeypatch.setattr("pylocuszoom._liftover.stream_file", fake_stream)
        chain_lifter(self.CANFAM3, self.CANFAM4)

        assert received == [self.CANFAM3.chain_sha256(self.CANFAM4)]
        assert received[0] == (
            "c79c9e7c2a3d546f7a9d7efe27cc8815da611d79adb0da4e4ff1556810f28f48"
        )

    def test_mismatched_chain_sha256_is_rejected_and_not_cached(
        self, cache_home, monkeypatch
    ):
        from unittest.mock import MagicMock

        response = MagicMock()
        response.headers = {"content-length": str(len(SPLIT_CHAIN_GZ))}
        response.iter_content.return_value = iter([SPLIT_CHAIN_GZ])
        monkeypatch.setattr("pylocuszoom._http.requests.get", lambda *a, **k: response)

        with pytest.raises(DataDownloadError, match="SHA-256 mismatch"):
            chain_lifter(self.CANFAM3, self.CANFAM4)

        assert not (cache_home / "liftover" / "canFam3ToCanFam4.over.chain.gz").exists()

    @pytest.mark.parametrize(
        "bad_url",
        [
            "https://example.org/chains/..",
            "https://example.org/chains/.",
            "https://example.org/chains/",
            "https://example.org/chains/..\\evil.chain.gz",
        ],
    )
    def test_chain_url_with_unsafe_filename_is_rejected(self, cache_home, bad_url):
        source = GenomeBuild(
            key="bad",
            species="x",
            assembly_name="Bad",
            liftover_chains=(("tgt", bad_url),),
        )
        target = GenomeBuild(key="tgt", species="x", assembly_name="Tgt")

        with pytest.raises(ValidationError, match="Invalid liftover chain filename"):
            chain_lifter(source, target)

    @pytest.mark.parametrize(
        "error",
        [
            RuntimeError("Symlink loop from Python 3.11/3.12"),
            OSError("Too many levels of symbolic links"),
        ],
    )
    def test_resolve_failure_in_chain_cache_is_a_download_error(
        self, cache_home, monkeypatch, error
    ):
        from pathlib import Path

        def fail_resolve(self, *args, **kwargs):
            raise error

        monkeypatch.setattr(Path, "resolve", fail_resolve)

        with pytest.raises(DataDownloadError, match="Could not write liftover chain"):
            chain_lifter(self.CANFAM3, self.CANFAM4)


def test_unwritable_chain_cache_is_a_download_error(cache_home):
    cache_home.mkdir(parents=True, exist_ok=True)
    (cache_home / "liftover").write_text("a file blocks creating the cache directory")

    with pytest.raises(DataDownloadError, match="liftover"):
        chain_lifter(GENOME_BUILDS["canfam3"], GENOME_BUILDS["canfam4"])
