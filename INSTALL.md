# Install

CPU only, Linux/macOS, Python >= 3.10 (tested: Python 3.12.16, Linux x86_64, 8 vCPU, 15 GB RAM). No GPU, no CUDA, no account.

```bash
python3 -m venv venv && source venv/bin/activate
pip install -r requirements.txt           # or: pip install -r requirements-tested.txt (exact tested versions)
# with uv:  uv venv venv && uv pip install --python venv/bin/python -r requirements-tested.txt
```

`zarr` must be 2.x (the scripts use the zarr-2 API with `fsspec.get_mapper`).

## Data access

All inputs are read anonymously over HTTPS from the public Vesuvius Challenge open-data bucket
`https://vesuvius-challenge-open-data.s3.amazonaws.com/` (licence: CC BY-NC 4.0; see DEPENDENCIES_LICENSES.md).
Nothing is downloaded in bulk: the tracer reads only the m7 surface-prediction zarr chunks of the requested window
(about 120 MB decompressed for the VAL window, about 1.1 GB for the MAIN window).
`scripts/00_get_inputs.sh` downloads the small published umbilicus JSON and one reference segment (about 0.2 MB).

Make sure you have read and accept the data terms of the Vesuvius Challenge yourself before downloading.

## Resources

| run | wall time | peak RAM |
|---|---|---|
| VAL, R03 | ~21 s | 0.35 GB |
| VAL, R02 baseline | ~25 s | 1.6 GB |
| MAIN, R03 | ~160 s | 1.7 GB |
| MAIN, R02 baseline | ~182 s | 11.2 GB |
| EXT, R03 | ~306 s | 3.0 GB |
| optional render (EXT window, 1000x1000 grid cells) | ~1 min plus download of ~1,600 CT chunks (~3.3 GB) | ~11 GB (dense subvolume) |

Times include network reads from S3 and vary with your connection.
