# Publishing the data on Zenodo

`python scripts/12_make_zenodo_package.py` writes
`zenodo/mutant-structure-benchmark-data-v1.zip` (dataset tables, cleaned
structures, all predictions, all scores) and its SHA-256 checksum.

Two ways to publish (both free, with a citable DOI):

**A. Direct upload (simplest)**
1. Log in at <https://zenodo.org> (GitHub or ORCID login works).
2. New upload -> drag in the zip file.
3. Fill in: Resource type *Dataset*; title, author, description and keywords
   from `.zenodo.json` in this repository; licence *CC BY 4.0*.
4. Under "Related works" add the GitHub repository URL.
5. Publish. Copy the DOI into `README.md` and the report (section "Code and data availability").

**B. GitHub integration (archives the code too)**
1. On Zenodo: Account -> GitHub -> switch on `mutant-structure-benchmark`.
2. On GitHub: create a Release (e.g. `v1.0`). Zenodo archives it and gives a DOI,
   using the metadata in `.zenodo.json`.
3. Attach the data zip to the same Zenodo record (new version -> add file), or
   upload it separately as in A.

Recommended: do both - B for the code snapshot, A for the data.
