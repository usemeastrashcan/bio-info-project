"""Step 0: check the machine and download the two raw DeepLoc 2.0 files.

- Prints CPU cores, RAM and free disk (warns if disk is below the configured minimum).
- Downloads each file (up to 3 attempts), verifies its exact byte size,
  and writes SHA256 checksums to data/raw/CHECKSUMS.txt.
- Raw files are never modified. If a file already exists with the right size, it is kept.
"""
import time
import urllib.request

from common import detect_resources, load_config, path, sha256


def download(url: str, dest, expected_size: int, attempts: int) -> None:
    """Download url to dest, retrying until the byte size matches."""
    for attempt in range(1, attempts + 1):
        try:
            tmp = dest.with_suffix(dest.suffix + ".part")
            urllib.request.urlretrieve(url, tmp)
            size = tmp.stat().st_size
            if size == expected_size:
                tmp.rename(dest)  # only a complete, verified file gets the final name
                print(f"  downloaded {dest.name}: {size} bytes (attempt {attempt})")
                return
            print(f"  attempt {attempt}: size {size} != expected {expected_size}")
        except Exception as err:  # network errors are retried
            print(f"  attempt {attempt} failed: {err}")
        time.sleep(2 * attempt)  # small back-off between attempts
    raise RuntimeError(f"BLOCKED: could not download {url} after {attempts} attempts. "
                       "Check https://services.healthtech.dtu.dk/services/DeepLoc-2.0/ for the current link.")


def main() -> None:
    cfg = load_config()
    res = detect_resources()
    print("Machine:", res)
    if res["disk_free_gb"] < cfg["data"]["min_free_disk_gb"]:
        print(f"WARNING: only {res['disk_free_gb']} GB free, about {cfg['data']['min_free_disk_gb']} GB recommended")

    raw = path(cfg, "raw_dir")
    lines = []
    for name, info in cfg["data"]["files"].items():
        dest = raw / info["filename"]
        if dest.exists() and dest.stat().st_size == info["size_bytes"]:
            print(f"  {dest.name} already present with the correct size, keeping it")
        else:
            download(info["url"], dest, info["size_bytes"], cfg["data"]["download_attempts"])
        lines.append(f"{sha256(dest)}  {info['filename']}")

    checksum_file = raw / "CHECKSUMS.txt"
    if checksum_file.exists():
        # If checksums were recorded earlier, the raw files must be unchanged.
        assert checksum_file.read_text().split("\n")[:2] == lines, "Raw files changed since CHECKSUMS.txt was written!"
        print("  checksums match CHECKSUMS.txt")
    else:
        checksum_file.write_text("\n".join(lines) + "\n")
        print(f"  wrote {checksum_file}")
    print("\n".join("  " + l for l in lines))


if __name__ == "__main__":
    main()
