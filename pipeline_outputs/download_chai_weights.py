#!/usr/bin/env python3
"""
Pre-download all Chai-1 model weights to CHAI_DOWNLOADS_DIR using requests directly.
Run this on the LOGIN NODE (which has internet access) before submitting the SLURM job.

NOTE: This script does NOT import torch, so it works on the login node.

Usage:
    export CHAI_DOWNLOADS_DIR=/global/home/hpc4763/RFdiffusion2/chai_weights
    /global/home/hpc4763/miniconda3/envs/chai1_env/bin/python \
        pipeline_outputs/download_chai_weights.py
"""
import os, sys
from pathlib import Path

downloads_dir = Path(os.environ.get(
    "CHAI_DOWNLOADS_DIR",
    "/global/home/hpc4763/RFdiffusion2/chai_weights"
))
downloads_dir.mkdir(parents=True, exist_ok=True)
print(f"Downloading to: {downloads_dir}\n")

try:
    import requests
except ImportError:
    sys.exit("ERROR: 'requests' not available. Activate chai1_env first.")


def download(url: str, dest: Path):
    if dest.exists():
        print(f"  SKIP (already exists): {dest.name}")
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"  Downloading {url.split('/')[-1]} ...", end="", flush=True)
    tmp = dest.with_suffix(".download_tmp")
    with requests.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        with open(tmp, "wb") as f:
            for chunk in r.iter_content(chunk_size=65536):
                f.write(chunk)
    tmp.rename(dest)
    size_mb = dest.stat().st_size / 1e6
    print(f" done ({size_mb:.0f} MB)")


BASE = "https://chaiassets.com/chai1-inference-depencencies"

# Conformer database
print("=== Conformers ===")
download(f"{BASE}/conformers_v1.apkl",
         downloads_dir / "conformers_v1.apkl")

# ESM2 weights
print("\n=== ESM2 weights ===")
download(f"{BASE}/esm2/traced_sdpa_esm2_t36_3B_UR50D_fp16.pt",
         downloads_dir / "esm" / "traced_sdpa_esm2_t36_3B_UR50D_fp16.pt")

# Chai-1 model components (models_v2 for chai-lab >= 0.6.x)
print("\n=== Chai-1 model components ===")
components = [
    "feature_embedding.pt",
    "bond_loss_input_proj.pt",
    "token_embedder.pt",
    "trunk.pt",
    "diffusion_module.pt",
    "confidence_head.pt",
]
for comp in components:
    download(f"{BASE}/models_v2/{comp}",
             downloads_dir / "models_v2" / comp)

print("\nAll weights downloaded successfully.")
print(f"Set CHAI_DOWNLOADS_DIR={downloads_dir} in your SLURM script.")
