import hashlib
import os
import time

import requests

"""
This script downloads the files of a dataset in the Allen Ancient DNA Database hosted on Dataverse.
It uses the Dataverse API to look up the latest version of the dataset and downloads each matching file.

Files that are already complete are skipped, interrupted downloads are resumed, and every file is checked against the
MD5 checksum published by Dataverse. The script stops with an error if a file can't be downloaded correctly.
"""

DATAVERSE_BASE = "https://dataverse.harvard.edu"
DATASET_PERSISTENT_ID = "doi:10.7910/DVN/FFIDCW"
OUTPUT_FOLDER = "ancestrymap"
# Only download files with this text in their name (the dataset also has the "HO" and "2M" panels). "" downloads all.
NAME_FILTER = "1240K"
MAX_ATTEMPTS = 5
HEADERS = {"User-Agent": "dataset-downloader/1.0 (python-requests)"}


def md5_of_file(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "md5").hexdigest()


def download_file(url, dest_path, size, md5):
    """Download url to dest_path, resuming a partial download, and verify size and checksum."""
    part_path = dest_path + ".part"
    for attempt in range(1, MAX_ATTEMPTS + 1):
        try:
            offset = os.path.getsize(part_path) if os.path.exists(part_path) else 0
            if offset < size:
                headers = dict(HEADERS)
                if offset:
                    headers["Range"] = f"bytes={offset}-"
                with requests.get(url, stream=True, headers=headers, timeout=60) as r:
                    r.raise_for_status()
                    # 206 means the server continues where we stopped, otherwise it sends the whole file again
                    with open(part_path, "ab" if r.status_code == 206 else "wb") as f:
                        for chunk in r.iter_content(chunk_size=1024 * 1024):
                            f.write(chunk)
            if os.path.getsize(part_path) < size:
                raise IOError("download is incomplete")
            if md5_of_file(part_path) != md5:
                os.remove(part_path)
                raise IOError("checksum mismatch")
            os.replace(part_path, dest_path)
            return
        except (requests.RequestException, IOError) as e:
            if attempt == MAX_ATTEMPTS:
                raise
            wait = 30 * attempt
            print(f"  Attempt {attempt} failed ({e}), retrying in {wait} s")
            time.sleep(wait)


def main():
    os.makedirs(OUTPUT_FOLDER, exist_ok=True)

    # Get dataset metadata using the persistentId
    metadata_url = f"{DATAVERSE_BASE}/api/datasets/:persistentId/?persistentId={DATASET_PERSISTENT_ID}"
    response = requests.get(metadata_url, headers=HEADERS, timeout=60)
    response.raise_for_status()
    version = response.json()["data"]["latestVersion"]

    files_list = [f for f in version["files"] if NAME_FILTER in f["label"]]
    print(f"Dataset version {version.get('versionNumber')}.{version.get('versionMinorNumber')}: "
          f"{len(files_list)} of {len(version['files'])} file(s) to download.")

    for file_info in files_list:
        data_file = file_info["dataFile"]
        label = file_info["label"]
        dest_path = os.path.join(OUTPUT_FOLDER, label)
        # Dataverse converts some tables on ingest, size and checksum are those of the original upload
        converted = "originalFileFormat" in data_file
        size = data_file["originalFileSize"] if converted else data_file["filesize"]
        url = f"{DATAVERSE_BASE}/api/access/datafile/{data_file['id']}" + ("?format=original" if converted else "")

        if os.path.exists(dest_path) and md5_of_file(dest_path) == data_file["md5"]:
            print(f"Already downloaded: {label}")
            continue
        print(f"Downloading: {label} (ID: {data_file['id']}, {size / 1e6:.0f} MB)")
        download_file(url, dest_path, size, data_file["md5"])
        print(f"Downloaded: {dest_path}")


if __name__ == "__main__":
    main()
