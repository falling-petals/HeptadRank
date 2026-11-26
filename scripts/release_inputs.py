"""Byte checksums for the published scorer and reconstructed assay inputs."""

from hashlib import sha256
from time import sleep
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen


ASSET_SHA256 = {
    "libscore.wasm": "496eeb0b9a728dcd87d8f8a1a9589b17907c792ddfa3b55ddfc9ffabac70af48",
    "scores.dat": "ea571b94db64401269362f4409f4bcb85e78d3eff9ba4231d8de609e2983b179",
}
INPUT_SHA256 = {
    "ccng1_pairs.csv": "df749f0cf97afa1393bb51a713fe710765ed16859ec18738966e2e74234da02d",
    "ccmax_pairs.csv": "b38009fa9aa7cecea9cfe896117ae583b6afa84d819724ef5c54793af8d49442",
    "ccng1_scores.csv": "dffa5b94b028f0f5f8d1bac098133916823f28980312ee24bcaf80a4e098139b",
    "ccmax_scores.csv": "993b1d61ab7146803466f2559638419d8ffd988fe9f2db306431a81917251456",
    "ccmax_archived_icipa.csv": "120ee343598472e8614394b1efd89ac7417bbc2f9948791f9abf9e697ddd17d1",
}


def verify_bytes(data: bytes, expected: str, label: str) -> None:
    actual = sha256(data).hexdigest()
    if actual != expected:
        raise ValueError(f"SHA-256 mismatch for {label}: expected {expected}, got {actual}")


def fetch(url: str, *, accept: str = "*/*") -> bytes:
    """Retry temporary network failures before the caller checks the bytes."""
    request = Request(url, headers={"Accept": accept, "User-Agent": "HeptadRank-replay"})
    for attempt in range(3):
        try:
            with urlopen(request, timeout=25) as response:
                return response.read()
        except (URLError, TimeoutError) as exc:
            if isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504):
                raise
            if attempt == 2:
                raise RuntimeError(f"Could not download {url}") from exc
            sleep(attempt + 1)
