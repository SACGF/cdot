---
name: add-annotation-source
description: Use when adding a new Ensembl, RefSeq, GENCODE or other annotation source to cdot_transcripts.yaml: the checklist of every file to update.
---

Adding a source touches more than the yaml. Checklist:

1. `generate_transcript_data/cdot_transcripts.yaml` (and `ensembl_gencode.csv` for a new Ensembl release).
2. The per-source release assets need no edit: `generate_transcript_data/release_assets.py` lists what a release ships from the yaml (the merged files, and the newest 2 annotation releases of each consortium and build as files of their own), for `.github/workflows/data_release.yml` and `github_release_upload.sh`. A source added at the end of its build is shipped, and the one that was second newest is no longer.
3. The tables in `docs/release_files.md`: every asset a data release ships, and the annotation releases merged for each build.
4. The example release number in `docs/create_data_from_scratch.md`.
5. `CHANGELOG-data.md`.

`docs/checking_for_new_sources.md` has the detail for each step (the GENCODE mapping, the parse check).
