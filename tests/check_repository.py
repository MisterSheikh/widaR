#!/usr/bin/env python3
"""Static checks for the widaR release."""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def fail(message: str) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(1)


required = [
    ".github/workflows/ci.yml",
    ".gitignore",
    ".zenodo.json",
    "CHANGELOG.md",
    "CITATION.cff",
    "LICENSE",
    "README.md",
    "VALIDATION.md",
    "environment.yml",
    "example_samples.tsv",
    "tests/check_repository.py",
    "widaR.R",
]
missing = [path for path in required if not (ROOT / path).is_file()]
if missing:
    fail("missing required files: " + ", ".join(missing))


def release_files() -> list[Path]:
    """List tracked and untracked files that Git would include in the release."""
    if (ROOT / ".git").exists():
        listing = subprocess.run(
            ["git", "ls-files", "--cached", "--others", "--exclude-standard", "-z"],
            cwd=ROOT,
            check=True,
            capture_output=True,
            text=True,
        ).stdout
        return [
            ROOT / name
            for name in listing.split("\0")
            if name and (ROOT / name).is_file()
        ]
    return [path for path in ROOT.rglob("*") if path.is_file()]


for path in release_files():
    if path.stat().st_size > 25 * 1024 * 1024:
        fail(f"release file exceeds 25 MiB: {path.relative_to(ROOT)}")

text_extensions = {
    ".R",
    ".Rmd",
    ".cff",
    ".html",
    ".json",
    ".md",
    ".py",
    ".tsv",
    ".txt",
    ".yaml",
    ".yml",
}
for path in release_files():
    if path.suffix not in text_extensions:
        continue
    text = path.read_text(encoding="utf-8", errors="ignore")
    if re.search(r"/home/[A-Za-z0-9._-]+/", text):
        fail(f"personal absolute path in {path.relative_to(ROOT)}")
    if "GSE" + "XXXXX" in text:
        fail(f"unresolved GEO placeholder in {path.relative_to(ROOT)}")
    if re.search(r"secure[ _-]?token", text, flags=re.IGNORECASE):
        fail(f"possible private-token text in {path.relative_to(ROOT)}")

readme = (ROOT / "README.md").read_text(encoding="utf-8")
for phrase in [
    "conda env create -f environment.yml",
    "Rscript my_analysis.R",
    "normalization_strategy",
    "unwanted_variation_method",
    "merge_tolerance",
    "residual degrees of freedom",
]:
    if phrase not in readme:
        fail(f"README is missing required guidance: {phrase}")
if readme.index("git clone") > readme.index("conda env create"):
    fail("README attempts environment creation before repository cloning")

script = (ROOT / "widaR.R").read_text(encoding="utf-8")
for phrase in [
    'normalization_strategy <- "efficiency"',
    'unwanted_variation_method <- "RUVs"',
    "ruv_k <- 2L",
    'c("none", "ruvs", "ruvr")',
    "requested_k",
    "returned_k",
    "residual_degrees_of_freedom",
    "final_design_rank < ncol(design)",
    "tol = merge_tolerance",
    '"KernSmooth"',
]:
    if phrase not in script:
        fail(f"widaR.R is missing required analysis logic: {phrase}")

# Check the notebook analysis code and setting names against widaR.R.
vignette = ROOT / "vignette" / "widaR_C2C12_vignette.Rmd"
if vignette.is_file():
    chunks = re.findall(
        r"^```\{r (widaR-[a-z-]+)[^}]*\}\n(.*?)^```$",
        vignette.read_text(encoding="utf-8"),
        flags=re.MULTILINE | re.DOTALL,
    )
    if not chunks or chunks[0][0] != "widaR-settings":
        fail("vignette must start its widaR-* chunks with widaR-settings")

    def code_lines(text: str) -> list[str]:
        return [
            line.rstrip()
            for line in text.splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        ]

    script_lines = script.splitlines()
    settings_start = next(
        i for i, line in enumerate(script_lines) if line.startswith("##### USER SETTINGS")
    )
    settings_end = next(
        i for i, line in enumerate(script_lines) if line.startswith("##### END USER SETTINGS")
    )
    if code_lines("\n".join(code for _, code in chunks[1:])) != code_lines(
            "\n".join(script_lines[settings_end + 1:])):
        fail("vignette widaR-* chunks differ from widaR.R after USER SETTINGS")

    def settings_shape(text: str) -> list[str]:
        return [
            line.split("<-")[0].strip()
            for line in code_lines(text)
        ]

    if settings_shape(chunks[0][1]) != settings_shape(
            "\n".join(script_lines[settings_start:settings_end + 1])):
        fail("vignette settings chunk does not match the widaR.R settings block")

environment = (ROOT / "environment.yml").read_text(encoding="utf-8")
if "r-kernsmooth" not in environment:
    fail("environment.yml is missing KernSmooth for MA-plot generation")

header = (ROOT / "example_samples.tsv").read_text(encoding="utf-8").splitlines()[0]
if header != "sample_id\tcondition\treplicate\tbam":
    fail("example sample-sheet header is incorrect")

license_text = (ROOT / "LICENSE").read_text(encoding="utf-8")
if "MIT License" not in license_text:
    fail("LICENSE does not contain the expected MIT licence text")
if "Ahmed Ali Sheikh and Alexandre Blais" not in license_text:
    fail("LICENSE is missing the expected joint copyright line")

with (ROOT / ".zenodo.json").open(encoding="utf-8") as handle:
    zenodo = json.load(handle)
if zenodo.get("license") != "mit":
    fail(".zenodo.json does not use the Zenodo MIT licence identifier")
creators = zenodo.get("creators", [])
if [creator.get("name") for creator in creators] != [
    "Sheikh, Ahmed Ali",
    "Blais, Alexandre",
]:
    fail(".zenodo.json does not use the expected creator order")
if creators[1].get("orcid") != "0000-0003-2446-1883":
    fail(".zenodo.json is missing Alexandre Blais's ORCID")

print(f"Repository checks passed ({len(required)} release files verified).")
